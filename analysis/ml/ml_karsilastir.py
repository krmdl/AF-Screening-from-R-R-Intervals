import os, urllib.request, numpy as np, pandas as pd
from scipy.signal import butter, sosfiltfilt, find_peaks
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import GridSearchCV, StratifiedKFold

BASE = 'https://physionet-open.s3.amazonaws.com/challenge-2017/1.0.0/training/'
import os
CACHE = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'ortak', 'cache.npz')
FS = 300
SOS = butter(2, [5, 15], btype='bandpass', fs=FS, output='sos')
MIN_ARA = int(0.25 * FS); HEIGHT_CARPANI = 0.4; MIN_RR = 5

def get(url):
    for _ in range(4):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.read()
        except Exception as e:
            err = e
    raise err

def liste(dosya):
    return [s.strip() for s in get(BASE + dosya).decode().splitlines() if s.strip()][:200]

def r_tepeleri(x):
    f = np.abs(sosfiltfilt(SOS, x))
    h = HEIGHT_CARPANI * np.percentile(f, 99)
    tepe, _ = find_peaks(f, height=h, distance=MIN_ARA)
    return tepe

def ozellik(x):
    rr = np.diff(r_tepeleri(x)) / FS
    if len(rr) < MIN_RR:
        return [np.nan] * 5
    med = np.median(rr)
    cv = rr.std(ddof=1) / rr.mean()
    mdr = np.median(np.abs(rr - med)) / med
    d = np.diff(rr)
    rmssd = np.sqrt(np.mean(d ** 2))
    pnn50 = np.mean(np.abs(d) > 0.05)
    hr = 60.0 / rr.mean()
    return [cv, mdr, rmssd, pnn50, hr]

def hata_say(p, y):
    p = p.copy(); b = p == -1; p[b] = 1 - y[b]; return p

def f1(y, p):
    tp = ((y == 1) & (p == 1)).sum(); fp = ((y == 0) & (p == 1)).sum(); fn = ((y == 1) & (p == 0)).sum()
    return 2 * tp / (2 * tp + fp + fn) if (2 * tp + fp + fn) > 0 else 0.0

def tahmin(skor, esik):
    return np.where(np.isnan(skor), -1, (skor > esik).astype(int))

def esik_sec(skor, y):
    en = (-1.0, None)
    for e in np.unique(skor[~np.isnan(skor)]):
        f = f1(y, hata_say(tahmin(skor, e), y))
        if f > en[0]: en = (f, e)
    return en[1], en[0]

sinyaller = np.load(CACHE, allow_pickle=True)['s'].item()
rows = []
for dosya, etiket in [('RECORDS-af', 1), ('RECORDS-normal', 0)]:
    for i, s in enumerate(liste(dosya)):
        rows.append((s.split('/')[1], etiket, 'gelistirme' if i < 100 else 'test'))
meta = pd.DataFrame(rows, columns=['kayit', 'etiket', 'kume'])
OZ = ['cv', 'mdr', 'rmssd', 'pnn50', 'hr']
meta[OZ] = [ozellik(sinyaller[k]) for k in meta['kayit']]

gel = meta[meta.kume == 'gelistirme'].reset_index(drop=True)
tst = meta[meta.kume == 'test'].reset_index(drop=True)
y_gel = gel.etiket.values; y = tst.etiket.values
print('Gelistirme karar verilemedi:', int(gel.cv.isna().sum()), '| test:', int(tst.cv.isna().sum()))

# Baseline
esik_cv, fg_cv = esik_sec(gel.cv.values, y_gel)
esik_mdr, fg_mdr = esik_sec(gel.mdr.values, y_gel)
print('Esikler: CV', esik_cv, 'MDR', esik_mdr, '| gelistirme F1', round(fg_cv, 3), round(fg_mdr, 3))
tah = {'CV esik': tahmin(tst.cv.values, esik_cv), 'MDR esik': tahmin(tst.mdr.values, esik_mdr)}

# ML: yalniz gelistirme, 5 kat CV; egitimde ozellik hesaplanamayan kayitlar dislanir
ok = gel[OZ].notna().all(axis=1).values
Xg, yg = gel.loc[ok, OZ].values, y_gel[ok]
cv5 = StratifiedKFold(5, shuffle=True, random_state=0)
modeller = {
    'Lojistik regresyon': (make_pipeline(StandardScaler(), LogisticRegression(max_iter=1000)),
                           {'logisticregression__C': [0.01, 0.1, 1, 10, 100]}),
    'Random Forest': (RandomForestClassifier(n_estimators=300, random_state=0),
                      {'max_depth': [2, 3, 5, None], 'min_samples_leaf': [1, 3, 5]}),
}
for ad, (m, grid) in modeller.items():
    gs = GridSearchCV(m, grid, scoring='f1', cv=cv5).fit(Xg, yg)
    print(ad, '| en iyi:', gs.best_params_, '| gelistirme 5-kat CV F1:', round(gs.best_score_, 3))
    p = np.full(len(tst), -1)
    okt = tst[OZ].notna().all(axis=1).values
    p[okt] = gs.predict(tst.loc[okt, OZ].values)
    tah[ad] = p

def ozet(ad, p):
    q = hata_say(p, y)
    tp = int(((y == 1) & (q == 1)).sum()); fn = int(((y == 1) & (q == 0)).sum())
    fp = int(((y == 0) & (q == 1)).sum()); tn = int(((y == 0) & (q == 0)).sum())
    return {'yontem': ad, 'TP': tp, 'FN': fn, 'FP': fp, 'TN': tn, 'F1': f1(y, q),
            'duyarlilik': tp / (tp + fn), 'ozgullik': tn / (tn + fp), 'karar verilemedi': int((p == -1).sum())}
tab = pd.DataFrame([ozet(a, p) for a, p in tah.items()])
print(tab.round(3).to_string(index=False))

pm = hata_say(tah['MDR esik'], y)
rng = np.random.default_rng(0); n = len(y)
idxs = [rng.integers(0, n, n) for _ in range(2000)]
for ad in ['Lojistik regresyon', 'Random Forest']:
    pa = hata_say(tah[ad], y)
    fark = np.array([f1(y[i], pa[i]) - f1(y[i], pm[i]) for i in idxs])
    ga = np.percentile(fark, [2.5, 97.5])
    print(f'F1({ad})-F1(MDR) = {f1(y, pa) - f1(y, pm):.3f}, %95 GA [{ga[0]:.3f}, {ga[1]:.3f}]')

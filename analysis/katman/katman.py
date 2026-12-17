import os, urllib.request, numpy as np, pandas as pd
from scipy.signal import butter, sosfiltfilt, find_peaks, welch

BASE = 'https://physionet-open.s3.amazonaws.com/challenge-2017/1.0.0/training/'
import os
CACHE = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'ortak', 'cache.npz')
FS = 300

def get(url):
    for _ in range(4):
        try:
            with urllib.request.urlopen(url, timeout=60) as r: return r.read()
        except Exception as e: err = e
    raise err
def liste(d): return [s.strip() for s in get(BASE + d).decode().splitlines() if s.strip()][:200]

rows = []
for dosya, et in [('RECORDS-af', 1), ('RECORDS-normal', 0)]:
    for i, s in enumerate(liste(dosya)): rows.append((s.split('/')[1], et, 'gelistirme' if i < 100 else 'test'))
sig = np.load(CACHE, allow_pickle=True)['s'].item()
meta = pd.DataFrame(rows, columns=['kayit', 'etiket', 'kume'])

# --- pipeline.py'den kopya (degistirilmedi) ---
SOS = butter(2, [5, 15], btype='bandpass', fs=FS, output='sos')
MIN_ARA = int(0.25 * FS); HEIGHT_CARPANI = 0.4; MIN_RR = 5
def r_tepeleri(x):
    f = np.abs(sosfiltfilt(SOS, x)); h = HEIGHT_CARPANI * np.percentile(f, 99)
    return find_peaks(f, height=h, distance=MIN_ARA)[0]
def olc(x):
    t = r_tepeleri(x); rr = np.diff(t) / FS
    if len(rr) < MIN_RR: return np.nan, np.nan, len(t)
    cv = rr.std(ddof=1) / rr.mean(); med = np.median(rr)
    return cv, np.median(np.abs(rr - med)) / med, len(t)
def hata_say(p, y):
    p = p.copy(); b = p == -1; p[b] = 1 - y[b]; return p
def f1(y, p):
    tp = ((y == 1) & (p == 1)).sum(); fp = ((y == 0) & (p == 1)).sum(); fn = ((y == 1) & (p == 0)).sum()
    return 2 * tp / (2 * tp + fp + fn) if (2 * tp + fp + fn) > 0 else 0.0
def tahmin(skor, esik): return np.where(np.isnan(skor), -1, (skor > esik).astype(int))
def esik_sec(skor, y):
    en = (-1.0, None)
    for e in np.unique(skor[~np.isnan(skor)]):
        f = f1(y, hata_say(tahmin(skor, e), y))
        if f > en[0]: en = (f, e)
    return en[1], en[0]
# --- bitti ---

meta['cv'], meta['mdr'], meta['n_tepe'] = zip(*[olc(sig[k]) for k in meta['kayit']])

# Kalite gostergeleri (sureksiz, etiketsiz, suzulmemis sinyal, Welch PSD)
def gostergeler(x):
    f, p = welch(x, fs=FS, nperseg=2048, detrend='constant')
    top = p[(f >= 0.1) & (f <= 100)].sum()
    hf = p[(f >= 40) & (f <= 100)].sum() / top
    bw = p[(f >= 0.1) & (f <= 0.5)].sum() / top
    return hf, bw
meta['hf'], meta['bw'] = zip(*[gostergeler(sig[k]) for k in meta['kayit']])

gel = meta[meta.kume == 'gelistirme'].copy(); tst = meta[meta.kume == 'test'].copy()
# kompozit: her gostergenin GELISTIRME dagilimindaki yuzdelik sirasinin ortalamasi
def yuzdelik(v, ref): return np.searchsorted(np.sort(ref), v, side='right') / len(ref)
for d in (gel, tst):
    d['kalite'] = 0.5 * (yuzdelik(d['hf'].values, gel['hf'].values) + yuzdelik(d['bw'].values, gel['bw'].values))
s1, s2 = np.percentile(gel['kalite'], [100 / 3, 200 / 3])
print(f'Katman sinirlari (gelistirme kompozit, 1/3 ve 2/3): {s1:.4f} {s2:.4f}')
kat = lambda v: np.where(v <= s1, 'temiz', np.where(v <= s2, 'orta', 'gurultulu'))
gel['katman'] = kat(gel['kalite'].values); tst['katman'] = kat(tst['kalite'].values)

y_gel = gel['etiket'].values
esik_cv, _ = esik_sec(gel['cv'].values, y_gel); esik_mdr, _ = esik_sec(gel['mdr'].values, y_gel)
print('Esikler (yalniz gelistirme, tum kayitlar): CV', esik_cv, 'MDR', esik_mdr)
tst['p_cv'] = tahmin(tst['cv'].values, esik_cv); tst['p_mdr'] = tahmin(tst['mdr'].values, esik_mdr)

print('\nGelistirme katman x sinif:\n', pd.crosstab(gel['katman'], gel['etiket']))
print('Test katman x sinif:\n', pd.crosstab(tst['katman'], tst['etiket']))
print('Gostergeler sinif ortalamasi (gelistirme):\n', gel.groupby('etiket')[['hf', 'bw', 'kalite']].median().round(4))
print('Gostergeler katman medyani (test):\n', tst.groupby('katman')[['hf', 'bw']].median().round(4))
print('Test: sinyal kalite medyan, AF vs Normal:', tst.groupby('etiket')['kalite'].median().round(3).to_dict())

def metr(y, p):
    q = hata_say(p, y)
    tp = ((y == 1) & (q == 1)).sum(); fn = ((y == 1) & (q == 0)).sum()
    fp = ((y == 0) & (q == 1)).sum(); tn = ((y == 0) & (q == 0)).sum()
    return (f1(y, q), tp / (tp + fn) if tp + fn else np.nan, tn / (tn + fp) if tn + fp else np.nan)
rng = np.random.default_rng(0); out = []
for ad, d in [('temiz', tst[tst.katman == 'temiz']), ('orta', tst[tst.katman == 'orta']),
              ('gurultulu', tst[tst.katman == 'gurultulu']), ('TUMU', tst)]:
    y = d['etiket'].values; n = len(y)
    idxs = [rng.integers(0, n, n) for _ in range(2000)]   # CV ve MDR ayni orneklemleri kullanir
    for yo, col in [('CV', 'p_cv'), ('MDR', 'p_mdr')]:
        p = d[col].values; f, se, sp = metr(y, p)
        bf = np.array([metr(y[i], p[i])[0] for i in idxs]); bs = np.array([metr(y[i], p[i])[2] for i in idxs])
        gf = np.nanpercentile(bf, [2.5, 97.5]); gs = np.nanpercentile(bs, [2.5, 97.5])
        out.append({'katman': ad, 'yontem': yo, 'n': n, 'AF': int((y == 1).sum()), 'Normal': int((y == 0).sum()),
                    'F1': f, 'F1_GA': f'[{gf[0]:.2f},{gf[1]:.2f}]', 'duyarlilik': se,
                    'ozgullik': sp, 'ozg_GA': f'[{gs[0]:.2f},{gs[1]:.2f}]', 'karar_verilemedi': int((p == -1).sum())})
res = pd.DataFrame(out)
print('\n', res.round(3).to_string(index=False))
res.round(3).to_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'sonuc.csv'), index=False)

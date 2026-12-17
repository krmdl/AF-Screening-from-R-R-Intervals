import os, urllib.request, numpy as np, pandas as pd
from scipy.signal import butter, sosfiltfilt, find_peaks

BASE = 'https://physionet-open.s3.amazonaws.com/challenge-2017/1.0.0/training/'
import os
CACHE = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'ortak', 'cache.npz')
FS = 300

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

rows = []
for dosya, etiket in [('RECORDS-af', 1), ('RECORDS-normal', 0)]:
    for i, s in enumerate(liste(dosya)):
        rows.append((s, etiket, 'gelistirme' if i < 100 else 'test'))
sinyaller = np.load(CACHE, allow_pickle=True)['s'].item()
meta = pd.DataFrame([{'kayit': s.split('/')[1], 'etiket': e, 'kume': k} for s, e, k in rows])

# --- pipeline.py'den kopya (degistirilmedi) ---
SOS = butter(2, [5, 15], btype='bandpass', fs=FS, output='sos')
MIN_ARA = int(0.25 * FS); HEIGHT_CARPANI = 0.4; MIN_RR = 5

def r_tepeleri(x):
    f = np.abs(sosfiltfilt(SOS, x))
    h = HEIGHT_CARPANI * np.percentile(f, 99)
    tepe, _ = find_peaks(f, height=h, distance=MIN_ARA)
    return tepe

def olc(x):
    t = r_tepeleri(x); rr = np.diff(t) / FS
    if len(rr) < MIN_RR:
        return np.nan, np.nan, len(t)
    cv = rr.std(ddof=1) / rr.mean(); med = np.median(rr)
    return cv, np.median(np.abs(rr - med)) / med, len(t)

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
# --- kopya sonu ---

meta['cv'], meta['mdr'], meta['n_tepe'] = zip(*[olc(sinyaller[k]) for k in meta['kayit']])
Y = meta['etiket'].values
SK = {'CV': meta['cv'].values, 'MDR': meta['mdr'].values}

def metrik(y, p):
    q = hata_say(p, y)
    tp = ((y == 1) & (q == 1)).sum(); fn = ((y == 1) & (q == 0)).sum()
    fp = ((y == 0) & (q == 1)).sum(); tn = ((y == 0) & (q == 0)).sum()
    return f1(y, q), tp / (tp + fn), tn / (tn + fp), int((p == -1).sum())

# (a) tekrarli katmanli 50/50 ayrim
TOHUMLAR = list(range(1000, 1200))   # 200 sabit tohum, orijinal ayrimdan bagimsiz
af_idx = np.where(Y == 1)[0]; nm_idx = np.where(Y == 0)[0]
kayit = []
for t in TOHUMLAR:
    rng = np.random.default_rng(t)
    gel = np.concatenate([rng.permutation(af_idx)[:100], rng.permutation(nm_idx)[:100]])
    tst = np.setdiff1d(np.arange(len(Y)), gel)
    r = {'tohum': t}
    for ad, sk in SK.items():
        e, _ = esik_sec(sk[gel], Y[gel])
        f, se, sp, nb = metrik(Y[tst], tahmin(sk[tst], e))
        r.update({f'{ad}_F1': f, f'{ad}_duy': se, f'{ad}_ozg': sp, f'{ad}_bel': nb, f'{ad}_esik': e})
    kayit.append(r)
R = pd.DataFrame(kayit); R['fark'] = R['MDR_F1'] - R['CV_F1']
R.to_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'tekrarli_ayrim.csv'), index=False)
print(f'Tekrarli ayrim sayisi: {len(R)}')
for ad in SK:
    print(ad, ' '.join(f"{k}={R[f'{ad}_{k}'].mean():.3f}±{R[f'{ad}_{k}'].std(ddof=1):.3f}" for k in ['F1', 'duy', 'ozg', 'bel']))
d = R['fark']
print(f'fark MDR-CV F1: ort={d.mean():.3f} std={d.std(ddof=1):.3f} medyan={d.median():.3f} min={d.min():.3f} maks={d.max():.3f} '
      f'%2.5-97.5=[{np.percentile(d,2.5):.3f},{np.percentile(d,97.5):.3f}]')
print(f'MDR ustun: {(d>0).sum()}/{len(d)}, esit: {(d==0).sum()}, CV ustun: {(d<0).sum()}')
print(f"Ozgullukte MDR>CV: {(R['MDR_ozg']>R['CV_ozg']).sum()}/{len(R)}; Duyarlilikta MDR>CV: {(R['MDR_duy']>R['CV_duy']).sum()}/{len(R)}")

# birincil: orijinal sabit ayrim
gm = (meta['kume'] == 'gelistirme').values; tm = ~gm
print('\nOrijinal ayrim (birincil):')
P = {}
for ad, sk in SK.items():
    e, fg = esik_sec(sk[gm], Y[gm]); p = tahmin(sk[tm], e); P[ad] = p
    print(ad, 'esik', e, 'gel F1', round(fg, 3), 'test F1/duy/ozg/bel', [round(v, 3) for v in metrik(Y[tm], p)])

# (b) bootstrap GA, test kumesi, sinif ici (katmanli) yeniden ornekleme, 2000 tekrar, rng(0)
yt = Y[tm]; rng = np.random.default_rng(0)
ia = np.where(yt == 1)[0]; inn = np.where(yt == 0)[0]
B = 2000; acc = {ad: {'duy': np.empty(B), 'ozg': np.empty(B)} for ad in SK}
q = {ad: hata_say(P[ad], yt) for ad in SK}
for b in range(B):
    sa = rng.choice(ia, len(ia)); sn = rng.choice(inn, len(inn))
    for ad in SK:
        acc[ad]['duy'][b] = (q[ad][sa] == 1).mean(); acc[ad]['ozg'][b] = (q[ad][sn] == 0).mean()
print('\nBootstrap %95 GA (test, 2000 tekrar):')
for ad in SK:
    for k in ['duy', 'ozg']:
        lo, hi = np.percentile(acc[ad][k], [2.5, 97.5])
        print(ad, k, f'nokta={metrik(yt, P[ad])[1 if k=="duy" else 2]:.3f} GA=[{lo:.3f},{hi:.3f}]')

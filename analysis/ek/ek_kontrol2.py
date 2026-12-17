"""Ek kontroller 2 (17 Aralik 2026, tutarsizlik listesinin orta/kucuk maddeleri icin).

(a) 400 kaydin etiketi REFERENCE-v3.csv ile uyusuyor mu; v3'te Normal ve AF sayilari (makale 2.1).
(b) Tablo 2 icin F1 guven araliklari: istatistik.py'deki sinif ici bootstrap ile AYNI cekilisler
    (rng(0), her tekrarda once AF sonra Normal indeksleri); duyarlilik/ozgulluk GA'lari da yeniden uretilir.
(c) Esikten bagimsiz karsilastirma: test kumesinde CV ve MDR icin ROC egrisi alti alan (AUC);
    karar verilemeyen kayit en dusuk skoru alir (AF ise hata sayilir, ana kuralla ayni yon).
    Fark icin sinif ici eslestirilmis bootstrap GA (2000, rng(1)).
(d) McNemar uyumsuz kayitlarinin sinifa gore dagilimi (14 ve 43).
Veri: ../ortak/cache.npz. Fonksiyonlar ../ortak/pipeline.py'den aynen kopyalandi.
"""
import os, sys, urllib.request
import numpy as np
from scipy.signal import butter, sosfiltfilt, find_peaks
sys.stdout.reconfigure(encoding='utf-8')

BASE = 'https://physionet-open.s3.amazonaws.com/challenge-2017/1.0.0/training/'
HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, '..', 'ortak', 'cache.npz')
FS = 300

def get(url):
    for _ in range(4):
        try:
            with urllib.request.urlopen(url, timeout=60) as r: return r.read()
        except Exception as e: err = e
    raise err

def tam_liste(d): return [s.strip() for s in get(BASE + d).decode().splitlines() if s.strip()]

# --- pipeline.py'den kopya (degistirilmedi) ---
SOS = butter(2, [5, 15], btype='bandpass', fs=FS, output='sos')
MIN_ARA = int(0.25 * FS); HEIGHT_CARPANI = 0.4; MIN_RR = 5
def r_tepeleri(x):
    f = np.abs(sosfiltfilt(SOS, x)); h = HEIGHT_CARPANI * np.percentile(f, 99)
    tepe, _ = find_peaks(f, height=h, distance=MIN_ARA); return tepe
def olc(x):
    t = r_tepeleri(x); rr = np.diff(t) / FS
    if len(rr) < MIN_RR: return np.nan, np.nan
    cv = rr.std(ddof=1) / rr.mean(); med = np.median(rr)
    return cv, np.median(np.abs(rr - med)) / med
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
# --- kopya sonu ---

# (a) v3 etiketleri
ref = {}
for line in get(BASE + 'REFERENCE-v3.csv').decode().splitlines():
    if line.strip():
        k, l = line.strip().split(','); ref[k.split('/')[-1]] = l
from collections import Counter
print('(a) REFERENCE-v3 kayit sayisi:', len(ref), dict(Counter(ref.values())))
listeler = {}
for d, want in [('RECORDS-af', 'A'), ('RECORDS-normal', 'N')]:
    lst = tam_liste(d); listeler[d] = lst[:200]
    bad = [k for k in lst[:200] if ref.get(k.split('/')[-1]) != want]
    print(f'    {d}: liste uzunlugu {len(lst)}, secilen 200 kayitta v3 etiketi farkli: {len(bad)}')

# veri
sig = np.load(CACHE, allow_pickle=True)['s'].item()
rows = [(s.split('/')[-1], e, i < 100) for d, e in [('RECORDS-af', 1), ('RECORDS-normal', 0)] for i, s in enumerate(listeler[d])]
ad = [r[0] for r in rows]; Y = np.array([r[1] for r in rows]); gm = np.array([r[2] for r in rows]); tm = ~gm
S = np.array([olc(sig[k]) for k in ad]); SK = {'CV': S[:, 0], 'MDR': S[:, 1]}
yt = Y[tm]; P = {}; Q = {}
for m, sk in SK.items():
    e, _ = esik_sec(sk[gm], Y[gm]); P[m] = tahmin(sk[tm], e); Q[m] = hata_say(P[m], yt)
    print(f'    {m}: esik {e:.4f}, test F1 {f1(yt, Q[m]):.3f}')

# (b) Tablo 2 GA'lari, istatistik.py ile ayni cekilisler
rng = np.random.default_rng(0)
ia = np.where(yt == 1)[0]; inn = np.where(yt == 0)[0]; B = 2000
acc = {m: {'f1': np.empty(B), 'duy': np.empty(B), 'ozg': np.empty(B)} for m in SK}
for b in range(B):
    sa = rng.choice(ia, len(ia)); sn = rng.choice(inn, len(inn)); idx = np.concatenate([sa, sn])
    for m in SK:
        acc[m]['duy'][b] = (Q[m][sa] == 1).mean(); acc[m]['ozg'][b] = (Q[m][sn] == 0).mean()
        acc[m]['f1'][b] = f1(yt[idx], Q[m][idx])
print('\n(b) Tablo 2, sinif ici bootstrap %95 GA (2000, rng(0); istatistik.py ile ayni cekilisler):')
for m in SK:
    print('   ', m, '  '.join(f'{k} [{np.percentile(v, 2.5):.3f}, {np.percentile(v, 97.5):.3f}]' for k, v in acc[m].items()))

# (c) AUC
def auc(y, s):
    pos = s[y == 1]; neg = s[y == 0]
    gt = (pos[:, None] > neg[None, :]).sum(); eq = (pos[:, None] == neg[None, :]).sum()
    return (gt + 0.5 * eq) / (len(pos) * len(neg))
A = {m: np.where(np.isnan(SK[m][tm]), -np.inf, SK[m][tm]) for m in SK}
print('\n(c) Test AUC (karar verilemeyen kayit en dusuk skor):')
for m in SK: print(f'    {m}: {auc(yt, A[m]):.3f}')
rng = np.random.default_rng(1); d = np.empty(B); am = {m: np.empty(B) for m in SK}
for b in range(B):
    idx = np.concatenate([rng.choice(ia, len(ia)), rng.choice(inn, len(inn))])
    for m in SK: am[m][b] = auc(yt[idx], A[m][idx])
    d[b] = am['MDR'][b] - am['CV'][b]
for m in SK: print(f'    {m} GA [{np.percentile(am[m], 2.5):.3f}, {np.percentile(am[m], 97.5):.3f}]')
print(f'    AUC(MDR)-AUC(CV) = {auc(yt, A["MDR"]) - auc(yt, A["CV"]):.3f}, GA [{np.percentile(d, 2.5):.3f}, {np.percentile(d, 97.5):.3f}]')

# (d) McNemar uyumsuzlari sinifa gore
dc = (Q['CV'] == yt) & (Q['MDR'] != yt); dm = (Q['MDR'] == yt) & (Q['CV'] != yt)
print('\n(d) Yalniz CV dogru:', dc.sum(), '(Normal', (dc & (yt == 0)).sum(), ', AF', (dc & (yt == 1)).sum(), ')')
print('    Yalniz MDR dogru:', dm.sum(), '(Normal', (dm & (yt == 0)).sum(), ', AF', (dm & (yt == 1)).sum(), ')')

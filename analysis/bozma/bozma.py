# Kontrollu bozma SIMULASYONU: test kumesinin R-R serilerine yapay fazla/eksik tepe hatasi eklenir.
import os, sys, urllib.request, numpy as np, pandas as pd
from scipy.signal import butter, sosfiltfilt, find_peaks
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

DIR = os.path.dirname(os.path.abspath(__file__))
import os
ORTAK = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'ortak', 'cache.npz')
BASE = 'https://physionet-open.s3.amazonaws.com/challenge-2017/1.0.0/training/'
FS = 300
SOS = butter(2, [5, 15], btype='bandpass', fs=FS, output='sos')
MIN_ARA = int(0.25 * FS); HEIGHT_CARPANI = 0.4; MIN_RR = 5

def get(url):
    for _ in range(4):
        try:
            with urllib.request.urlopen(url, timeout=60) as r: return r.read()
        except Exception as e: err = e
    raise err
def liste(dosya):
    return [s.strip() for s in get(BASE + dosya).decode().splitlines() if s.strip()][:200]

# pipeline.py'den (degistirilmeden)
def r_tepeleri(x):
    f = np.abs(sosfiltfilt(SOS, x)); h = HEIGHT_CARPANI * np.percentile(f, 99)
    tepe, _ = find_peaks(f, height=h, distance=MIN_ARA); return tepe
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
def olcu(rr):  # olc() ile ayni formuller, R-R dizisinden
    if len(rr) < MIN_RR: return np.nan, np.nan
    med = np.median(rr)
    return rr.std(ddof=1) / rr.mean(), np.median(np.abs(rr - med)) / med

# veri
sig = np.load(ORTAK, allow_pickle=True)['s'].item()
rows = []
for dosya, et in [('RECORDS-af', 1), ('RECORDS-normal', 0)]:
    for i, s in enumerate(liste(dosya)):
        rows.append((s.split('/')[1], et, 'gel' if i < 100 else 'test'))
RR = {k: np.diff(r_tepeleri(sig[k])) / FS for k, _, _ in rows}
gel = [(RR[k], e) for k, e, c in rows if c == 'gel']; tst = [(RR[k], e) for k, e, c in rows if c == 'test']
yg = np.array([e for _, e in gel]); yt = np.array([e for _, e in tst])

def boz(rr, tur, oran, rng):
    rr = list(rr); k = int(round(oran * len(rr)))
    for _ in range(k):
        t = tur if tur != 'karisik' else rng.choice(['fazla', 'eksik'])
        if t == 'fazla':
            i = rng.integers(len(rr)); u = rng.uniform(0.1, 0.9); a = rr[i]
            rr[i:i + 1] = [a * u, a * (1 - u)]
        elif len(rr) >= 2:
            i = rng.integers(len(rr) - 1); rr[i:i + 2] = [rr[i] + rr[i + 1]]
    return np.array(rr)

def skorlar(veri, tur, oran, seed):
    rng = np.random.default_rng(seed)
    s = np.array([olcu(boz(rr, tur, oran, rng) if oran > 0 else rr) for rr, _ in veri])
    return s[:, 0], s[:, 1]

def metrik(skor, esik, y):
    p = tahmin(skor, esik); q = hata_say(p, y)
    tp = ((y == 1) & (q == 1)).sum(); fn = ((y == 1) & (q == 0)).sum()
    fp = ((y == 0) & (q == 1)).sum(); tn = ((y == 0) & (q == 0)).sum()
    return f1(y, q), tp / (tp + fn), tn / (tn + fp), int((p == -1).sum())

# esikler: temiz gelistirme, bir kez
gcv, gmdr = skorlar(gel, 'fazla', 0, 0)
ES = {'CV': esik_sec(gcv, yg)[0], 'MDR': esik_sec(gmdr, yg)[0]}
print('Temiz gelistirme esikleri:', ES)

TURLER = ['fazla', 'eksik', 'karisik']; ORANLAR = [0, 0.02, 0.05, 0.10, 0.20]; NS = 20
sonuc = []
for varyant in ['A_temiz_esik', 'B_bozuk_esik']:
    for tur in TURLER:
        for oran in ORANLAR:
            kayit = {'CV': [], 'MDR': []}
            for sd in range(NS):
                tcv, tmdr = skorlar(tst, tur, oran, sd)
                if varyant == 'A_temiz_esik': es = ES
                else:
                    a, b = skorlar(gel, tur, oran, 1000 + sd)
                    es = {'CV': esik_sec(a, yg)[0], 'MDR': esik_sec(b, yg)[0]}
                kayit['CV'].append(metrik(tcv, es['CV'], yt)); kayit['MDR'].append(metrik(tmdr, es['MDR'], yt))
            for yon, v in kayit.items():
                v = np.array(v); m, s = v.mean(0), v.std(0, ddof=1)
                sonuc.append(dict(varyant=varyant, tur=tur, oran=int(oran * 100), yontem=yon,
                    F1_ort=m[0], F1_std=s[0], duy_ort=m[1], duy_std=s[1], ozg_ort=m[2], ozg_std=s[2], kv_ort=m[3], kv_std=s[3]))
    print(varyant, 'bitti')
df = pd.DataFrame(sonuc); df.to_csv(os.path.join(DIR, 'sonuc.csv'), index=False, encoding='utf-8')

def pm(a, b, d=3): return f'{a:.{d}f} ± {b:.{d}f}'
with open(os.path.join(DIR, 'tablolar.md'), 'w', encoding='utf-8') as f:
    for varyant in ['A_temiz_esik', 'B_bozuk_esik']:
        f.write(f'\n### {varyant}\n')
        for tur in TURLER:
            f.write(f'\n**{tur}**\n\n| Oran % | Yöntem | F1 | Duyarlılık | Özgüllük | Karar verilemedi |\n|---|---|---|---|---|---|\n')
            for _, r in df[(df.varyant == varyant) & (df.tur == tur)].iterrows():
                f.write(f"| {r.oran} | {r.yontem} | {pm(r.F1_ort, r.F1_std)} | {pm(r.duy_ort, r.duy_std)} | {pm(r.ozg_ort, r.ozg_std)} | {pm(r.kv_ort, r.kv_std, 2)} |\n")

for varyant in ['A_temiz_esik', 'B_bozuk_esik']:
    fig, axs = plt.subplots(2, 3, figsize=(12, 7), sharex=True)
    for j, tur in enumerate(TURLER):
        for i, (kol, ad) in enumerate([('F1', 'F1 (AF positive)'), ('ozg', 'Specificity')]):
            ax = axs[i, j]
            for yon, c in [('CV', 'tab:red'), ('MDR', 'tab:blue')]:
                d = df[(df.varyant == varyant) & (df.tur == tur) & (df.yontem == yon)]
                ax.errorbar(d.oran, d[kol + '_ort'], d[kol + '_std'], label=yon, color=c, marker='o', capsize=3)
            ax.set_title(f'{tur} (SIMULATION)'); ax.set_ylabel(ad); ax.set_xlabel('Error rate (%)'); ax.grid(alpha=.3)
            if i == 0 and j == 0: ax.legend()
    fig.suptitle(f'Simulated R-peak errors, test set, {varyant}'); plt.tight_layout()
    fig.savefig(os.path.join(DIR, f'hata_orani_egri_{varyant}.png'), dpi=150); plt.close(fig)
print('tamam')

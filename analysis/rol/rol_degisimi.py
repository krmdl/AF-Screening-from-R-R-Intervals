"""Rol degisimi ve dusuk kalp hizi sayimi.

Kullanim: python -X utf8 rol_degisimi.py
Veri: ../ortak/cache.npz (daha once indirilmis 400 kayit; yeniden indirmez, diske veri yazmaz).
r_tepeleri / olc / hata_say / f1 / tahmin / esik_sec ../ortak/pipeline.py'den aynen kopyalandi (degistirilmedi).
"""
import numpy as np, pandas as pd, urllib.request
from scipy.signal import butter, sosfiltfilt, find_peaks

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

# ---------- Kontrol: orijinal yonde sonuc yeniden uretildi mi? ----------
gel = meta[meta.kume == 'gelistirme']; tst = meta[meta.kume == 'test']
for ad, kol in (('CV', 'cv'), ('MDR', 'mdr')):
    e, fg = esik_sec(gel[kol].values, gel.etiket.values)
    p = tahmin(tst[kol].values, e)
    print(f'[Kontrol, orijinal yon] {ad}: esik={e:.4f}, gelistirme F1={fg:.3f}, test F1={f1(tst.etiket.values, hata_say(p, tst.etiket.values)):.3f}')

# ---------- Rol degisimi: esik TEST yarisinda secilir, GELISTIRME yarisinda olculur ----------
y_a = tst.etiket.values          # esik secilen yari
y_b = gel.etiket.values          # olculen yari
sonuc = {}
for ad, kol in (('CV', 'cv'), ('MDR', 'mdr')):
    e, f_sec = esik_sec(tst[kol].values, y_a)
    p = tahmin(gel[kol].values, e)
    q = hata_say(p, y_b)
    tp = int(((y_b == 1) & (q == 1)).sum()); fn = int(((y_b == 1) & (q == 0)).sum())
    fp = int(((y_b == 0) & (q == 1)).sum()); tn = int(((y_b == 0) & (q == 0)).sum())
    sonuc[ad] = q
    print(f'[Rol degisimi] {ad}: esik (test yarisinda secildi)={e:.4f}, o yarida F1={f_sec:.3f} | '
          f'olculen (gelistirme) yarida TP={tp} FN={fn} FP={fp} TN={tn} F1={f1(y_b, q):.3f} '
          f'duyarlilik={tp/(tp+fn):.3f} ozgullik={tn/(tn+fp):.3f} karar verilemedi={int((p==-1).sum())}')
rng = np.random.default_rng(0); n = len(y_b); fark = np.empty(2000)
for i in range(2000):
    idx = rng.integers(0, n, n)
    fark[i] = f1(y_b[idx], sonuc['MDR'][idx]) - f1(y_b[idx], sonuc['CV'][idx])
ga = np.percentile(fark, [2.5, 97.5])
print(f'[Rol degisimi] F1(MDR)-F1(CV) = {f1(y_b, sonuc["MDR"]) - f1(y_b, sonuc["CV"]):.3f}, %95 GA [{ga[0]:.3f}, {ga[1]:.3f}] (2000 tekrar, tohum 0)')

# ---------- 40 atim/dk alti kayitlar (kayit basina medyan R-R'den) ----------
def medyan_hiz(x):
    t = r_tepeleri(x); rr = np.diff(t) / FS
    return 60.0 / np.median(rr) if len(rr) >= MIN_RR else np.nan
meta['hiz_medyan'] = [medyan_hiz(sig[k]) for k in meta['kayit']]
gecerli = meta['hiz_medyan'].notna()
dusuk = gecerli & (meta['hiz_medyan'] < 40)
print(f'[Hiz] Hiz hesaplanabilen kayit: {int(gecerli.sum())} / {len(meta)}')
print(f'[Hiz] Medyan R-R\'ye gore kalp hizi < 40 atim/dk olan kayit sayisi: {int(dusuk.sum())}')
print(pd.crosstab(meta.loc[gecerli, 'kume'], [meta.loc[gecerli, 'etiket'], dusuk[gecerli]]).to_string())
print('[Hiz] medyan hiz min/medyan/maks:', round(meta.hiz_medyan.min(), 1), round(meta.hiz_medyan.median(), 1), round(meta.hiz_medyan.max(), 1))
print('[Hiz] < 40 olan kayitlar:', ', '.join(f'{r.kayit}({r.hiz_medyan:.1f})' for r in meta[dusuk].itertuples()))

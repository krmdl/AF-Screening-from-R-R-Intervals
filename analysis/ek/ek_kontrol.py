"""Ek kontroller (17 Aralik 2026, tutarsizlik listesi yuksek oncelikli maddeler 2 ve 3).

Kullanim (bu klasorde): python -X utf8 ek_kontrol.py > cikti.txt
Veri: ../ortak/cache.npz (yeniden indirmez). Kayit listeleri PhysioNet'ten okunur.
r_tepeleri / olc / esik_sec ve kalite gostergeleri ../ortak/pipeline.py ve ../katman/katman.py'den
aynen kopyalandi (parametreler degismedi). Yeni sinyal isleme yok; yalniz betimleyici sayimlar.

(a) Kalite katmanlari: kompozit puanin iki gostergeden hangisini izledigi, gostergelerin sinifla iliskisi,
    CV-yalniz-FP grubunun (43 kayit) katmanlara dagilimi.
(b) Kalp hizi kontrolu, proje planindaki 40-200 atim/dk araligiyla (ust sinir dahil).
(c) A00229 (Normal test, CV-yalniz-FP): medyan RR, hiz, tepe sayisi ve gozle inceleme icin sekil.
"""
import os, urllib.request, numpy as np, pandas as pd
from scipy.signal import butter, sosfiltfilt, find_peaks, welch
from scipy.stats import spearmanr
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = 'https://physionet-open.s3.amazonaws.com/challenge-2017/1.0.0/training/'
CACHE = os.path.join(HERE, '..', 'ortak', 'cache.npz')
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

# --- katman.py'den kopya (degistirilmedi) ---
def gostergeler(x):
    f, p = welch(x, fs=FS, nperseg=2048, detrend='constant')
    top = p[(f >= 0.1) & (f <= 100)].sum()
    hf = p[(f >= 40) & (f <= 100)].sum() / top
    bw = p[(f >= 0.1) & (f <= 0.5)].sum() / top
    return hf, bw
meta['hf'], meta['bw'] = zip(*[gostergeler(sig[k]) for k in meta['kayit']])
gel = meta[meta.kume == 'gelistirme'].copy(); tst = meta[meta.kume == 'test'].copy()
def yuzdelik(v, ref): return np.searchsorted(np.sort(ref), v, side='right') / len(ref)
for d in (gel, tst):
    d['r_hf'] = yuzdelik(d['hf'].values, gel['hf'].values)
    d['r_bw'] = yuzdelik(d['bw'].values, gel['bw'].values)
    d['kalite'] = 0.5 * (d['r_hf'] + d['r_bw'])
s1, s2 = np.percentile(gel['kalite'], [100 / 3, 200 / 3])
kat = lambda v: np.where(v <= s1, 'temiz', np.where(v <= s2, 'orta', 'gurultulu'))
gel['katman'] = kat(gel['kalite'].values); tst['katman'] = kat(tst['kalite'].values)
# --- bitti ---

print('=== (a) Kalite katmanlari ===')
print(f'Katman sinirlari: {s1:.4f} {s2:.4f} (katman/RAPOR.md: 0.4508 0.5725)')
print('Test katman sayilari:', tst['katman'].value_counts().to_dict())
for ad, d in (('gelistirme', gel), ('test', tst)):
    rh = spearmanr(d['kalite'], d['r_hf'])[0]; rb = spearmanr(d['kalite'], d['r_bw'])[0]
    rhb = spearmanr(d['hf'], d['bw'])[0]
    print(f'{ad}: Spearman(kompozit, hf sirasi) = {rh:.3f}; Spearman(kompozit, bw sirasi) = {rb:.3f}; '
          f'Spearman(hf, bw) = {rhb:.3f}')
# yalniz bir gostergeyle (ayni 1/3-2/3 kuraliyla) kurulsaydi test katmanlari ne kadar ortusurdu?
for g in ('r_hf', 'r_bw'):
    a1, a2 = np.percentile(gel[g], [100 / 3, 200 / 3])
    k1 = np.where(tst[g] <= a1, 'temiz', np.where(tst[g] <= a2, 'orta', 'gurultulu'))
    print(f'Test: yalniz {g[2:]} ile kurulan katmanin kompozit katmanla ayni oldugu kayit: '
          f'{int((k1 == tst["katman"].values).sum())}/{len(tst)}')
print('Gosterge medyanlari, sinif (0=Normal, 1=AF):')
print(meta.groupby(['kume', 'etiket'])[['hf', 'bw']].median().round(4).to_string())
print('Test, katman x sinif gosterge medyanlari:')
print(tst.groupby(['katman', 'etiket'])[['hf', 'bw']].median().round(4).to_string())
print('Test, katman x sinif sayisi:\n', pd.crosstab(tst['katman'], tst['etiket']).to_string())
from scipy.stats import mannwhitneyu
for ad, d in (('gelistirme', gel), ('test', tst)):
    for g in ('hf', 'bw'):
        p = mannwhitneyu(d.loc[d.etiket == 0, g], d.loc[d.etiket == 1, g]).pvalue
        print(f'{ad} {g}: Normal vs AF Mann-Whitney p = {p:.2g}')

y_gel = gel['etiket'].values
e_cv, _ = esik_sec(gel['cv'].values, y_gel); e_mdr, _ = esik_sec(gel['mdr'].values, y_gel)
print('Esikler: CV', round(e_cv, 4), 'MDR', round(e_mdr, 4))
nt = tst[tst.etiket == 0].copy()
nt['fp_cv'] = tahmin(nt['cv'].values, e_cv) == 1; nt['fp_mdr'] = tahmin(nt['mdr'].values, e_mdr) == 1
grp = np.select([nt.fp_cv & ~nt.fp_mdr, nt.fp_cv & nt.fp_mdr, ~nt.fp_cv & nt.fp_mdr],
                ['A: yalniz CV FP', 'B: ikisi de FP', 'C: yalniz MDR FP'], 'D: ikisi de dogru')
nt['grup'] = grp
print('Normal test kayitlari, grup x katman:\n', pd.crosstab(nt['grup'], nt['katman']).to_string())

print('\n=== (b) Kalp hizi, 40-200 atim/dk ===')
def hiz(x):
    rr = np.diff(r_tepeleri(x)) / FS
    return 60.0 / np.median(rr) if len(rr) >= MIN_RR else np.nan
meta['hiz'] = [hiz(sig[k]) for k in meta['kayit']]
print('Hiz hesaplanan kayit:', int(meta['hiz'].notna().sum()), '/', len(meta))
for ad, m in (('< 40', meta['hiz'] < 40), ('> 200', meta['hiz'] > 200)):
    d = meta[m]
    print(f'{ad} atim/dk: {len(d)} kayit:',
          [(r.kayit, 'AF' if r.etiket else 'Normal', r.kume, round(r.hiz, 1)) for r in d.itertuples()])
print('Normal kayitlarda hiz > 150:',
      [(r.kayit, r.kume, round(r.hiz, 1)) for r in meta[(meta.etiket == 0) & (meta.hiz > 150)].itertuples()])

print('\n=== (c) A00229 ===')
x = sig['A00229']; t = r_tepeleri(x); rr = np.diff(t) / FS
print(f'sure {len(x)/FS:.2f} s, tepe {len(t)}, RR {len(rr)}, medyan RR {np.median(rr):.4f} s, '
      f'hiz {60/np.median(rr):.1f} atim/dk, min/maks RR {rr.min():.3f}/{rr.max():.3f} s')
print('ilk 20 RR (s):', np.round(rr[:20], 3).tolist())
fig, ax = plt.subplots(3, 1, figsize=(10, 7))
tt = np.arange(len(x)) / FS; f = np.abs(sosfiltfilt(SOS, x))
for a, (b0, b1) in zip(ax[:2], [(0, 6), (len(x) / FS - 6, len(x) / FS)]):
    a.plot(tt, x, lw=0.7); a.plot(t / FS, x[t], 'rv', ms=5); a.set_xlim(b0, b1)
    a.set_ylabel('ECG (mV)'); a.set_title(f'A00229, {b0:.0f}-{b1:.0f} s, red = detected peaks')
ax[2].plot(tt, f, lw=0.7); ax[2].plot(t / FS, f[t], 'rv', ms=5)
ax[2].axhline(HEIGHT_CARPANI * np.percentile(f, 99), color='k', ls='--'); ax[2].set_xlim(0, 6)
ax[2].set_title('|5-15 Hz band-pass|, dashed = height threshold'); ax[2].set_xlabel('Time (s)')
plt.tight_layout(); fig.savefig(os.path.join(HERE, 'sekil_A00229.png'), dpi=120)
print('Sekil: sekil_A00229.png')

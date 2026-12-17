import io, os, sys, urllib.request, numpy as np, pandas as pd
from scipy.signal import butter, sosfiltfilt, find_peaks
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
    for i, s in enumerate(liste(dosya)):
        rows.append((s.split('/')[1], et, 'gelistirme' if i < 100 else 'test'))
sig = np.load(CACHE, allow_pickle=True)['s'].item()

# --- pipeline.py'den birebir kopya ---
SOS = butter(2, [5, 15], btype='bandpass', fs=FS, output='sos')
MIN_ARA = int(0.25 * FS); HEIGHT_CARPANI = 0.4; MIN_RR = 5
def r_tepeleri(x):
    f = np.abs(sosfiltfilt(SOS, x))
    h = HEIGHT_CARPANI * np.percentile(f, 99)
    tepe, _ = find_peaks(f, height=h, distance=MIN_ARA)
    return tepe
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
# --- kopya sonu ---

meta = pd.DataFrame(rows, columns=['kayit', 'etiket', 'kume'])
meta['cv'], meta['mdr'], meta['n_tepe'] = zip(*[olc(sig[k]) for k in meta['kayit']])
gel = meta[meta.kume == 'gelistirme']; tst = meta[meta.kume == 'test'].copy()
e_cv, _ = esik_sec(gel.cv.values, gel.etiket.values); e_mdr, _ = esik_sec(gel.mdr.values, gel.etiket.values)
y = tst.etiket.values
tst['p_cv'] = hata_say(tahmin(tst.cv.values, e_cv), y); tst['p_mdr'] = hata_say(tahmin(tst.mdr.values, e_mdr), y)
print('Esikler: CV', e_cv, 'MDR', e_mdr)
print('Test F1: CV', round(f1(y, tst.p_cv.values), 3), 'MDR', round(f1(y, tst.p_mdr.values), 3))
nrm = tst[tst.etiket == 0]
print('Normal test: n=', len(nrm), 'CV FP=', int((nrm.p_cv == 1).sum()), 'MDR FP=', int((nrm.p_mdr == 1).sum()),
      'CV nan=', int(nrm.cv.isna().sum()))

def ozellik(k):
    x = sig[k]; t = r_tepeleri(x); rr = np.diff(t) / FS
    d = dict(sure_s=len(x) / FS, n_tepe=len(t))
    if len(rr) < 2: return d
    med = np.median(rr)
    d.update(med_rr=med, ort_rr=rr.mean(), std_rr=rr.std(ddof=1), min_rr=rr.min(), max_rr=rr.max(),
             min_oran=rr.min() / med, max_oran=rr.max() / med,
             n_kisa=int((rr < 0.6 * med).sum()), n_uzun=int((rr > 1.6 * med).sum()),
             n_iki_kati=int((np.abs(rr / med - 2) < 0.2).sum()),
             p5=np.percentile(rr, 5), p95=np.percentile(rr, 95), n_rr=len(rr))
    # tanisal (yeni siniflandirici DEGIL): 0.6-1.6 x medyan disi araliklar atilinca CV
    ic = rr[(rr >= 0.6 * med) & (rr <= 1.6 * med)]
    d['cv_temiz'] = ic.std(ddof=1) / ic.mean() if len(ic) >= 2 else np.nan
    d['mdr_temiz'] = np.median(np.abs(ic - np.median(ic))) / np.median(ic) if len(ic) >= 2 else np.nan
    return d
F = pd.DataFrame([ozellik(k) for k in nrm.kayit], index=nrm.index)
nrm = nrm.join(F, rsuffix='_o')
nrm['grup'] = np.where((nrm.p_cv == 1) & (nrm.p_mdr == 0), 'A: CV FP, MDR dogru',
              np.where((nrm.p_cv == 1) & (nrm.p_mdr == 1), 'B: ikisi de FP',
              np.where((nrm.p_cv == 0) & (nrm.p_mdr == 1), 'C: yalniz MDR FP', 'D: ikisi de dogru')))
print(nrm.grup.value_counts().sort_index())
kol = ['n_tepe', 'med_rr', 'cv', 'mdr', 'min_oran', 'max_oran', 'n_kisa', 'n_uzun', 'n_iki_kati', 'cv_temiz', 'mdr_temiz']
agg = nrm.groupby('grup')[kol].median().round(3)
print(agg.to_string())
print('\nKayit basina (A: CV FP, MDR dogru):')
print(nrm[nrm.grup.str.startswith('A')][['kayit'] + kol].round(3).sort_values('cv', ascending=False).to_string(index=False))
print('\nKayit basina (B, C):')
print(nrm[nrm.grup.str[0].isin(['B', 'C'])][['kayit', 'grup'] + kol].round(3).to_string(index=False))
# belirti orani
nrm['belirti'] = (nrm.n_kisa + nrm.n_uzun) > 0
print('\nKisa/uzun arali (>=1) kayit orani:'); print(nrm.groupby('grup').belirti.agg(['sum', 'count']))
fa = nrm[nrm.p_cv == 1]
print('CV FP sayisi', len(fa), '| cv_temiz<=esik olan:', int((fa.cv_temiz <= e_cv).sum()),
      '| mdr_temiz<=MDR esik:', int((fa.mdr_temiz <= e_mdr).sum()))
nrm.to_csv(os.path.join(HERE, 'normal_test_kayitlari.csv'), index=False)

# Sekiller
def ciz(k, ad, nsn=20):
    x = sig[k]; t = r_tepeleri(x); rr = np.diff(t) / FS
    fig, ax = plt.subplots(2, 1, figsize=(12, 6), gridspec_kw={'height_ratios': [3, 1.3]})
    tt = np.arange(len(x)) / FS
    ax[0].plot(tt, x, lw=0.6); ax[0].plot(t / FS, x[t], 'rv', ms=5, label=f'R tepeleri (n={len(t)})')
    b0 = max(0, min(t[1:][np.argmin(rr)] / FS - nsn / 2, tt[-1] - nsn)); ax[0].set_xlim(b0, b0 + nsn); ax[0].set_xlabel('s'); ax[0].set_ylabel('mV'); ax[0].legend(loc='upper right')
    r = nrm[nrm.kayit == k].iloc[0]
    ax[0].set_title(f'{k} ({ad}) CV={r.cv:.3f} (esik {e_cv:.3f}), MDR={r.mdr:.3f} (esik {e_mdr:.3f}), {nsn} s pencere (en kisa RR cevresi)')
    ax[1].plot(t[1:] / FS, rr, 'o-', ms=3); ax[1].axhline(np.median(rr), color='g', ls='--', label='medyan RR')
    ax[1].set_xlabel('s'); ax[1].set_ylabel('RR (s)'); ax[1].legend(loc='upper right')
    plt.tight_layout(); fig.savefig(os.path.join(HERE, f'sekil_{k}.png'), dpi=120); plt.close(fig)
A = nrm[nrm.grup.str.startswith('A')].sort_values('cv', ascending=False)
sec = list(A.kayit.iloc[:2]) + list(A.kayit.iloc[len(A) // 2:len(A) // 2 + 1])
for k in sec: ciz(k, 'A: CV FP, MDR dogru')
D = nrm[nrm.grup.str.startswith('D')].sort_values('cv', ascending=False)
ciz(D.kayit.iloc[len(D) // 2], 'D: ikisi de dogru, kontrol')
B = nrm[nrm.grup.str.startswith('B')]
if len(B): ciz(B.sort_values('cv', ascending=False).kayit.iloc[0], 'B: ikisi de FP')
print('Sekiller:', sec, D.kayit.iloc[len(D) // 2])

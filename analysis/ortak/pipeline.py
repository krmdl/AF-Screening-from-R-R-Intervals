import io, os, sys, urllib.request, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from scipy.io import loadmat
from scipy.signal import butter, sosfiltfilt, find_peaks
from scipy.stats import binomtest
try:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
except Exception as e:
    plt = None
    print('matplotlib yuklenemedi, sekil atlanacak:', e)

BASE = 'https://physionet-open.s3.amazonaws.com/challenge-2017/1.0.0/training/'
OUT_FIG = sys.argv[1]
CACHE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cache.npz')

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

def oku(satir):
    klasor, kayit = satir.split('/')
    val = loadmat(io.BytesIO(get(f'{BASE}{klasor}/{kayit}.mat')))['val'][0].astype(float)
    return kayit, val / 1000.0   # .hea: gain 1000/mV, baseline 0 -> mV

rows = []
for dosya, etiket in [('RECORDS-af', 1), ('RECORDS-normal', 0)]:
    for i, s in enumerate(liste(dosya)):
        rows.append((s, etiket, 'gelistirme' if i < 100 else 'test'))

if os.path.exists(CACHE):
    z = np.load(CACHE, allow_pickle=True); sinyaller = z['s'].item()
else:
    with ThreadPoolExecutor(8) as ex:
        sinyaller = dict(ex.map(oku, [r[0] for r in rows]))
    np.savez(CACHE, s=np.array(sinyaller, dtype=object))

FS = 300
meta = pd.DataFrame([{'kayit': s.split('/')[1], 'etiket': e, 'kume': k,
                      'sure_s': len(sinyaller[s.split('/')[1]]) / FS} for s, e, k in rows])
print('Kayit sayisi:', len(sinyaller), '| fs:', FS)
print('En kisa/en uzun sure (s):', meta['sure_s'].min(), meta['sure_s'].max())
print(pd.crosstab(meta['kume'], meta['etiket']))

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

meta['cv'], meta['mdr'], meta['n_tepe'] = zip(*[olc(sinyaller[k]) for k in meta['kayit']])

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

gel = meta[meta['kume'] == 'gelistirme']; tst = meta[meta['kume'] == 'test']
print('Kume kesisimi:', len(set(gel['kayit']) & set(tst['kayit'])))
print('R tepesi sayisi (min/medyan/maks):', meta['n_tepe'].min(), meta['n_tepe'].median(), meta['n_tepe'].max())
y_gel = gel['etiket'].values; y = tst['etiket'].values
esik_cv, fg_cv = esik_sec(gel['cv'].values, y_gel)
esik_mdr, fg_mdr = esik_sec(gel['mdr'].values, y_gel)
tahmin_cv = tahmin(tst['cv'].values, esik_cv); tahmin_mdr = tahmin(tst['mdr'].values, esik_mdr)
print('Gelistirme karar verilemedi: CV', int(np.isnan(gel['cv']).sum()), 'MDR', int(np.isnan(gel['mdr']).sum()))

def ozet(ad, p, n_bel):
    q = hata_say(p, y)
    tp = int(((y == 1) & (q == 1)).sum()); fn = int(((y == 1) & (q == 0)).sum())
    fp = int(((y == 0) & (q == 1)).sum()); tn = int(((y == 0) & (q == 0)).sum())
    return {'yontem': ad, 'TP': tp, 'FN': fn, 'FP': fp, 'TN': tn, 'F1': f1(y, q),
            'duyarlilik': tp / (tp + fn), 'ozgullik': tn / (tn + fp), 'karar verilemedi': n_bel}
print('Esikler: CV', esik_cv, 'MDR', esik_mdr, '| gelistirme F1: CV', round(fg_cv, 3), 'MDR', round(fg_mdr, 3))
print(pd.DataFrame([ozet('CV', tahmin_cv, int((tahmin_cv == -1).sum())),
                    ozet('MDR', tahmin_mdr, int((tahmin_mdr == -1).sum()))]).round(3).to_string(index=False))

pc, pm = hata_say(tahmin_cv, y), hata_say(tahmin_mdr, y)
rng = np.random.default_rng(0); n = len(y); fark = np.empty(2000)
for i in range(2000):
    idx = rng.integers(0, n, n); fark[i] = f1(y[idx], pm[idx]) - f1(y[idx], pc[idx])
ga = np.percentile(fark, [2.5, 97.5])
print(f'F1(MDR)-F1(CV) = {f1(y, pm) - f1(y, pc):.3f}, %95 GA [{ga[0]:.3f}, {ga[1]:.3f}]')
dc, dm = pc == y, pm == y
b = int((dc & ~dm).sum()); c = int((~dc & dm).sum())
p = 1.0 if b + c == 0 else binomtest(min(b, c), b + c, 0.5).pvalue
print(f'McNemar (exact): yalniz CV dogru={b}, yalniz MDR dogru={c}, p={p:.4f}')

if plt is None:
    sys.exit(0)
rng = np.random.default_rng(0)
fig, axs = plt.subplots(1, 2, figsize=(9, 4))
for ax, kol, esik, ad in [(axs[0], 'cv', esik_cv, 'CV'), (axs[1], 'mdr', esik_mdr, 'MDR')]:
    veri = [tst.loc[tst['etiket'] == k, kol].dropna().values for k in (0, 1)]
    ax.boxplot(veri, showfliers=False)
    for i, v in enumerate(veri, 1):
        ax.scatter(i + rng.uniform(-0.15, 0.15, len(v)), v, s=8, alpha=0.5)
    ax.axhline(esik, ls='--', color='k', label=f'Threshold (dev set): {esik:.4f}')
    ax.set_xticks([1, 2]); ax.set_xticklabels(['Normal', 'AF'])
    ax.set_ylabel(ad); ax.set_title(f'{ad} on test set'); ax.legend(fontsize=8)
plt.tight_layout(); fig.savefig(OUT_FIG, dpi=200)
print('Sekil kaydedildi:', OUT_FIG)

# Makale icin Ingilizce etiketli sekiller.
# Yalniz etiketler degisti; veriler ve cizim mantigi ozgun betiklerle aynidir:
#  - benzetim sekilleri: bozma/bozma.py'nin yazdigi bozma/sonuc.csv (benzetim yeniden kosulmaz)
#  - ornek kayit sekilleri: hata/hata_analizi.py'deki ciz() ile ayni cizim, ortak/cache.npz,
#    ayni R tepesi bulucu; CV/MDR degerleri hata/normal_test_kayitlari.csv'den
# Cikti: ../../figures/ (main.tex'in yanindaki klasor)
# Calistirma (bu klasorde): python -X utf8 sekil_en.py
# Sekil 2 (fig_scores.pdf) ortak/pipeline.py ile, bu klasordeki matplotlibrc (font.size: 13) okunarak uretilir;
# pipeline.py degistirilmedi. Bu klasorde calistirin:
#   python -X utf8 ../ortak/pipeline.py ../../figures/fig_scores.pdf
import os, numpy as np, pandas as pd
from scipy.signal import butter, sosfiltfilt, find_peaks
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.size'] = 11  # makalede okunur yazi boyutu icin (yalniz gorunum)

HERE = os.path.dirname(os.path.abspath(__file__))
ANALIZ = os.path.join(HERE, '..')
OUT = os.path.join(HERE, '..', '..', 'figures')
os.makedirs(OUT, exist_ok=True)

# ---- R tepesi bulucu: ortak/pipeline.py ile ayni ----
FS = 300
SOS = butter(2, [5, 15], btype='bandpass', fs=FS, output='sos')
MIN_ARA = int(0.25 * FS); HEIGHT_CARPANI = 0.4

def r_tepeleri(x):
    f = np.abs(sosfiltfilt(SOS, x))
    h = HEIGHT_CARPANI * np.percentile(f, 99)
    tepe, _ = find_peaks(f, height=h, distance=MIN_ARA)
    return tepe

# ---- Benzetim sekilleri (bozma/sonuc.csv) ----
df = pd.read_csv(os.path.join(ANALIZ, 'bozma', 'sonuc.csv'))
TUR_AD = {'fazla': 'Extra peaks', 'eksik': 'Missed peaks', 'karisik': 'Mixed'}
for varyant, dosya in [('A_temiz_esik', 'fig_sim_clean_thresholds.pdf'),
                       ('B_bozuk_esik', 'fig_sim_reselected_thresholds.pdf')]:
    fig, axs = plt.subplots(2, 3, figsize=(7.5, 5.4), sharex=True)
    for j, tur in enumerate(TUR_AD):
        for i, (kol, ad) in enumerate([('F1', 'F1 (AF positive)'), ('ozg', 'Specificity')]):
            ax = axs[i, j]
            for yon, c in [('CV', 'tab:red'), ('MDR', 'tab:blue')]:
                d = df[(df.varyant == varyant) & (df.tur == tur) & (df.yontem == yon)]
                ax.errorbar(d.oran, d[kol + '_ort'], d[kol + '_std'], label=yon, color=c, marker='o', capsize=3)
            ax.set_title(f'{TUR_AD[tur]} (simulation)'); ax.set_ylabel(ad); ax.set_xlabel('Simulated error rate (%)'); ax.grid(alpha=.3)
            if i == 0 and j == 0: ax.legend()
    plt.tight_layout(); fig.savefig(os.path.join(OUT, dosya)); plt.close(fig)

# ---- Ornek kayit sekilleri (hata_analizi.py ciz() ile ayni pencere ve cizim) ----
sig = np.load(os.path.join(ANALIZ, 'ortak', 'cache.npz'), allow_pickle=True)['s'].item()
nrm = pd.read_csv(os.path.join(ANALIZ, 'hata', 'normal_test_kayitlari.csv'))

def ciz(k, nsn=20):
    x = sig[k]; t = r_tepeleri(x); rr = np.diff(t) / FS
    fig, ax = plt.subplots(2, 1, figsize=(7, 3.4), gridspec_kw={'height_ratios': [3, 1.3]})
    tt = np.arange(len(x)) / FS
    ax[0].plot(tt, x, lw=0.6); ax[0].plot(t / FS, x[t], 'rv', ms=4, label=f'Detected R peaks (n={len(t)})')
    b0 = max(0, min(t[1:][np.argmin(rr)] / FS - nsn / 2, tt[-1] - nsn)); ax[0].set_xlim(b0, b0 + nsn)
    ax[0].set_xlabel('Time (s)'); ax[0].set_ylabel('ECG (mV)'); ax[0].legend(loc='upper right', fontsize=9)
    r = nrm[nrm.kayit == k].iloc[0]
    ax[0].set_title(f'{k} (Normal): CV = {r.cv:.3f}, MDR = {r.mdr:.3f}')
    ax[1].plot(t[1:] / FS, rr, 'o-', ms=3); ax[1].axhline(np.median(rr), color='g', ls='--', label='Median RR')
    ax[1].set_xlabel('Time (s)'); ax[1].set_ylabel('RR (s)'); ax[1].legend(loc='upper right', fontsize=9)
    plt.tight_layout(); fig.savefig(os.path.join(OUT, f'fig_record_{k}.pdf')); plt.close(fig)
    print(k, 'tepe', len(t), 'cv', round(r.cv, 3), 'mdr', round(r.mdr, 3), 'grup', r.grup)

for k in ['A00303', 'A00223', 'A00261']:
    ciz(k)
print('tamam')

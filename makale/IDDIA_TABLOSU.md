# İddia tablosu (Hafta 1 taslağı)

**Katkı cümlesi (geçici):** On the same 400 PhysioNet/CinC 2017 records and with the same R-peak detector and threshold rule (threshold chosen on development records only), a median-based R–R irregularity measure (MDR) reached a higher AF F1 than the standard-deviation-based CV (0.826 vs 0.747 on 200 test records), mainly through higher specificity; whether MDR is less sensitive to R-peak errors is not yet shown.

| # | İddia | Kanıt | Şekil / tablo | Durum |
|---|---|---|---|---|
| 1 | MDR, geliştirmede seçilen eşikle test kümesinde CV'den yüksek AF F1 verir (0,826 ve 0,747). | `analysis/ortak/pipeline.py` ve `cikti.txt`; notebook hücre 1; test 100 AF + 100 normal, TP/FN/FP/TN verildi. Eşikten bağımsız AUC: MDR 0,844, CV 0,727, fark 0,116 [0,055; 0,177] (`analysis/ek/cikti2.txt`). | Makale Tablo 2, Şekil 2 | Kanıtlı. Fark 0,079, bootstrap GA ve McNemar p = 0,0002 yerel çalıştırmadan (`pipeline.py`): [KONTROL] notebook'un son hücresi Colab'da hâlâ çalıştırılmadı. |
| 2 | Fark, eşiğin hangi yarıda seçildiğine bağlı değil (rol değişimi: CV 0,752; MDR 0,833; fark 0,081). | `analysis/rol/rol_degisimi.py` ve `cikti.txt`. | Makale Bölüm 3.2 (metin) | Kanıtlı. Betik depoya hazırlandı, henüz push edilmedi: [KONTROL] |
| 3 | Üstünlük tek bir ayrıma bağlı değil: 200 rastgele 100+100 ayrımda MDR'nin test F1'i 200/200 yüksek, ortalama fark 0,073. | `analysis/istatistik/istatistik.py`, `cikti.txt`, `tekrarli_ayrim.csv`. | Makale Bölüm 3.2 (metin) | Kanıtlı. Betik depoya hazırlandı, henüz push edilmedi: [KONTROL] |
| 4 | Üstünlüğün kaynağı özgüllük (0,340 → 0,720); duyarlılık düşer (0,990 → 0,900). CV'nin 66 yanlış pozitifinden 43'ü MDR'de doğru. | Karışıklık matrisi; `analysis/hata/hata_analizi.py` ve `cikti.txt`. | Makale Tablo 2–3, Şekil 3 (örnek kayıtlar: A00303, A00223, A00261) | Kanıtlı. Kısa aralıkların fazladan tepe mi ektopik atım mı olduğu doğrulanmadı. |
| — | **Ertelenen / yazılmayacak:** "MDR R tepesi hatalarına daha dayanıklıdır." | Gürültü katmanında fark artmadı (temiz 0,093; orta 0,103; gürültülü 0,041); kalite göstergeleri dedektörün 5–15 Hz bandı dışında ölçüyor ve taban kayması göstergesi sınıfla ilişkili; benzetimde CV'nin çöküşü büyük ölçüde donmuş eşikten. | Makale Tablo 4, Şekil 4–5 | **Kanıtsız**: 3. haftanın deney planına (bağımsız veri, gerçek hata) ya da silinecek. |

Yazmayın: "novel", "robust", "diagnoses". Yazın: "screening", "research-oriented".
Sınırlılık: kişi kimliği yok, tek veri kümesi (400 kayıt), test dengeli (100/100).

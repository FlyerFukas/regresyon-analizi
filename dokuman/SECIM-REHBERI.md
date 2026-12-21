# Seçim rehberi: hangi durumda hangi yöntem

Regresyon çalışması dört adımdır: **kur** (model), **yorumla** (katsayılar, aralıklar), **denetle**
(varsayımlar, tek gözlemler, çoklu bağlantı), **düzelt** (gerekirse). `regresyon_coz` ilk üçünü tek
çağrıda yapar ve bozulan varsayıma göre düzeltme önerisini ekler; aşağıdaki ağaç tek tek seçim içindir.

## Karar ağacı

```
y nasıl bir değişken?
├─ 0 / 1 (oldu / olmadı) ─────────────────────────────────────── lojistik_regresyon
├─ Sayım (0, 1, 2, ...) ──────────────────────────────────────── poisson_regresyon
│  └─ Aşırı yayılım uyarısı çıktıysa: se'ler √φ ile büyütüldü; çok büyükse negatif binom (bu pakette yok)
└─ Nicel
   ├─ İlişki parametrelerde doğrusal değil (y = a·e^(bx), doyma eğrisi) ─── dogrusal_olmayan
   ├─ Tek açıklayıcı ──────────────────────────────────────────── basit_regresyon
   │  ├─ Kuramsal olarak x = 0'da y = 0 ve veri sıfıra yakın ──── orijinden_regresyon
   │  ├─ Yalnız Sxx, Sxy, Syy biliniyor ──────────────────────── ozetten_basit
   │  └─ y gözlendi, x'i bulmak isteniyor (kalibrasyon) ───────── ters_kestirim
   └─ Birden çok açıklayıcı ────────────────────────────────────── coklu_regresyon / regresyon_coz
      ├─ Tek katsayı belirli bir değerde mi ─────────────────────── katsayi_testi
      ├─ Bir değişken grubu birlikte gerekli mi ──────────────────── kismi_f_testi
      ├─ Katsayılar arasında ilişki (β1 = β2, β1 + β2 = 1) ──────── genel_dogrusal_hipotez
      ├─ Nitel açıklayıcı ──────────────────────────────────────── kukla_kodla (a düzey → a - 1 kukla)
      └─ Hangi değişkenler kalmalı ────────────────────────────── degisken_sec, sonra dogrulama
```

## Denetimden düzeltmeye

| Belirti (çıktıda) | Denetim | İlk çare | Sonra |
|---|---|---|---|
| RESET bozuk, artık-uyum grafiğinde eğri | doğrusallık | `polinom_sec`, `donusum_oner` | `spline_regresyon`; tekrar varsa `uyum_eksikligi_testi` |
| Breusch-Pagan bozuk, artıklar huni biçimli | sabit varyans | `donusum_oner` (Box-Cox) | `agirlik_kestir` (ağırlıklı EKK), V biliniyorsa `genel_ekk` |
| Shapiro-Wilk bozuk | normallik | dönüşüm | `saglam_regresyon`, `bootstrap_regresyon`; büyük n'de testler yaklaşık geçerli |
| Durbin-Watson bozuk (zaman sıralı veri) | bağımsızlık | eksik değişken ara (zaman, mevsim) | `cochrane_orcutt` |
| VIF > 10, koşul indisi > 30 | çoklu bağlantı | değişken ele, birleştir | `ridge_regresyon`, `tbr_regresyon` |
| Cook D > 1, büyük |t_i| | tek gözlem baskın | `etki_tanilari`, `aykiri_testi`; veriyi kontrol et | `saglam_regresyon`; gözlem silinecekse gerekçe yaz |
| n - p < 10 | yeterli gözlem | değişken sayısını azalt | daha fazla veri |

## Hangi aralık?

| Soru | Aralık |
|---|---|
| Katsayının kendisi | `katsayilar$alt / ust` (t) |
| Birkaç katsayı birlikte doğru olsun | `es_zamanli_araliklar` (Bonferroni; çok katsayıda Scheffé) |
| x0'daki **ortalama** y | `aralik_kestirimi(m, yeni, "ortalama")` |
| x0'daki **tek yeni** gözlem | `aralik_kestirimi(m, yeni, "onkestirim")` (her zaman daha geniş) |
| Hata varyansı σ² | `sigma2_araligi` (χ², normallik şart) |
| Dağılım varsayımı şüpheli | `bootstrap_regresyon` |

## Yaygın yanlışlar

1. **R² yüksek, model iyi.** R² değişken ekledikçe artar; düzeltilmiş R², PRESS ve doğrulama hatasına bakın.
2. **Tümel F anlamsızken tek tek t'lere güvenmek.** Çoklu karşılaştırma şişer; paket bu durumda uyarır.
3. **Anlamsız katsayı = etkisiz değişken.** Çoklu bağlantıda se büyür; VIF'e bakın.
4. **Gözlem aralığının dışında öngörü.** `aralik_kestirimi` gizli dışdeğerlemeyi (h00 > en büyük h_ii) bildirir.
5. **Aykırı gözlemi sessizce silmek.** Önce veri hatası mı diye bakın; silinecekse iki sonucu birlikte raporlayın.
6. **Dönüştürülmüş y'nin katsayısını ham birimde okumak.** log y'de β, yüzde değişim olarak okunur.
7. **Lojistikte katsayıyı olasılık farkı sanmak.** e^β odds oranıdır; olasılıktaki değişim x'in düzeyine bağlıdır.
8. **Değişken seçimini aynı veride doğrulamak.** Seçimden sonra `dogrulama` ayrı kümeyle yapılmalı.
9. **Zaman sıralı veride bağımsızlığı varsaymak.** `zaman_sirali = TRUE` verilmezse Durbin-Watson karar vermez.
10. **"%95 olasılıkla β aralıkta".** Doğrusu: bu yöntemle kurulan aralıkların %95'i β'yı kapsar.

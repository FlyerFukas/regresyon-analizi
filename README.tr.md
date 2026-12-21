# regresyon: regresyon analizi, tanı ve düzeltme (R)

<p align="center">
  <img src=".github/kapak.gif" alt="On bir nokta ve bir doğru; işaretlenen tek nokta çıkınca eğim 0,50'den 0,35'e iniyor" width="100%">
</p>

[English](README.md)

Test edilmiş, Türkçe yorum veren bir regresyon R paketi. Bir sorunun çevresinde döner: y'yi açıklayıcılarla ilişkilendiren doğruyu (düzlemi) kur, katsayıları yorumla, sonra modelin
varsayımlarını ve tek tek gözlemleri denetle; bozulma varsa dönüşüm, ağırlık, ridge ya da değişken
seçimiyle düzelt. Paket bu yolu baştan sona verir ve her sonucu Türkçe yorum, etki büyüklüğü ve
denetlenmiş varsayımlarla döndürür. Yöntemlerin bir bölümü Montgomery, Peck, Vining
(*Introduction to Linear Regression Analysis*, 5. bs.) kitabına dayanır.

| Soru | İşlev |
|---|---|
| Hepsini bir kerede: model, katsayılar, tanılar, çoklu bağlantı, gerekirse düzeltme | `regresyon_coz(y ~ x1 + x2, veri)` |
| Tek açıklayıcı: eğim, aralıklar, ANOVA, R² | `basit_regresyon(x, y)`, `basit_aralik`, `basit_parametre_testi` |
| Yalnız özet toplamlar elde (Sxx, Sxy, Syy) | `ozetten_basit`, `tumel_f_ozetten`, `kismi_f_ozetten`, `matris_ekk` |
| Çoklu regresyon: tümel F, katsayı t, kısmi F, aralıklar | `coklu_regresyon`, `katsayi_testi`, `kismi_f_testi`, `aralik_kestirimi` |
| Herhangi bir doğrusal kısıt Tβ = c | `genel_dogrusal_hipotez` |
| Aykırı / etkin gözlem | `etki_tanilari` (h, Cook D, DFFITS, DFBETAS, COVRATIO, PRESS), `aykiri_testi` |
| Çoklu bağlantı | `cok_baglanti` (VIF, koşul indisleri, varyans oranları), `ridge_regresyon`, `tbr_regresyon` |
| Varsayım bozuk | `donusum_oner` (Box-Cox), `agirlik_kestir`, `genel_ekk`, `saglam_regresyon`, `cochrane_orcutt` |
| Model biçimi | `polinom_sec`, `spline_regresyon`, `uyum_eksikligi_testi`, `kukla_kodla` |
| Değişken seçimi ve doğrulama | `degisken_sec` (Cp, PRESS, AIC, BIC, adımsal), `dogrulama` |
| y 0 / 1 ya da sayım; doğrusal olmayan model | `lojistik_regresyon`, `poisson_regresyon`, `dogrusal_olmayan` |

## Kurulum

R 4.1 ya da üstü. Bağımlılık yalnız `stats`, `utils`, `jsonlite`.

```r
# install.packages("remotes")
remotes::install_github("FlyerFukas/regression-analysis")
```

## Kullanım

```r
library(regresyon)
gubre <- c(100, 200, 300, 400, 500); verim <- c(40, 50, 50, 70, 75)
s <- basit_regresyon(gubre, verim)   # ŷ = 30 + 0.09·x, t = 5.892, p = 0.0098, R² = 0.920
print(s)                             # Türkçe özet + yedi varsayım denetimi
basit_aralik(s, 350, "onkestirim")   # yeni bir tarla için öngörü aralığı

m <- regresyon_coz(mpg ~ wt + hp, mtcars)   # model, katsayılar, tanılar, çoklu bağlantı tek listede
```

Python'dan (JSON köprüsü, örnek `ornekler/python_kopru.py`):

```bash
echo '{"islem":"coklu_regresyon","argumanlar":{"model":"verim ~ gubre","veri":{"gubre":[100,200,300,400,500],"verim":[40,50,50,70,75]}}}' | Rscript inst/cli.R -
```

## Sonuç nesnesi

S3 `sonuc`, alanlar `dogrusal-modeller` ve `cikarimsal-istatistik` depolarıyla aynı: `yontem, deger, se,
guven_araligi, guven_duzeyi, p, istatistik_adi, etki, varsayimlar, yorum, ek`. `varsayimlar` her biri
`ad, saglandi (TRUE / FALSE / NA), aciklama, oneri`. Birden çok sonuç döndüren işlevler (`regresyon_coz`)
`sonuc_listesi` verir. `sonuc_json(s)` JSON'a çevirir. Eksik değer: her işlevde `eksik = "hata"`
(varsayılan) ya da `"dusur"`; düşürülen satır sayısı yorumda yazılır.

Klasik kural ile literatürün ayrıştığı yerde varsayılan literatürdür; klasik yol parametreyle seçilir
(ör. `etki_tanilari(m, kural = "klasik")` |d| > 2 eşiği;).

## Testler

```bash
Rscript -e "testthat::test_local()"
Rscript -e "testthat::test_local(filter = 'ornek')"
```

- `test-ornek-1.R`, `test-ornek-2.R`: çözümlü örnekler yeniden hesaplanır.
- `test-kiyas.R`: `lm`, `anova`, `influence.measures`, `car`, `lmtest`, `MASS`, `leaps` ile birebir.
- `test-kitap.R`: kitaptan eklenenler; `glm`, `nls`, `MASS::rlm`, `car::outlierTest`, `splines::bs` ile.
- `test-simulasyon.R`: yansızlık, aralık kapsamaları, Gauss-Markov.
- `test-girdi.R`, `test-cli.R`: hatalı girdi, eksik değer, JSON köprüsü.


## Belgeler

- `dokuman/SECIM-REHBERI.md`: hangi durumda hangi yöntem, yaygın yanlışlar.

## Lisans

PolyForm Noncommercial 1.0.0 + ticari lisans (COMMERCIAL.md). Kitap metni depoda yoktur.

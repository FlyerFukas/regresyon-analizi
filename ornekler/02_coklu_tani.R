# Mağaza satışı: çoklu regresyon, tanılar, çoklu bağlantı, düzeltme önerisi tek çağrıda. (uydurma veri)
# Çalıştır: Rscript ornekler/02_coklu_tani.R
library(regresyon)
set.seed(202)
n <- 40
d <- data.frame(alan = runif(n, 80, 400), reklam = runif(n, 1, 20))
d$personel <- round(d$alan / 40 + rnorm(n, sd = 0.8))     # alanla ilişkili: çoklu bağlantı
d$satis <- 50 + 0.6 * d$alan + 4 * d$reklam + 3 * d$personel + rnorm(n, sd = 15)
d$satis[7] <- d$satis[7] + 120                             # tek aykırı mağaza
r <- regresyon_coz(satis ~ alan + reklam + personel, d)
print(r)
print(aykiri_testi(satis ~ alan + reklam + personel, d))

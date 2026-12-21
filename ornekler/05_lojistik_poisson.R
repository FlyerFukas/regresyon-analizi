# 0 / 1 ve sayım yanıtı: lojistik (müşteri kaybı) ve Poisson (şikâyet sayısı). (uydurma veri)
# Çalıştır: Rscript ornekler/05_lojistik_poisson.R
library(regresyon)
set.seed(205)
n <- 300
d <- data.frame(kidem_ay = round(runif(n, 1, 48)), destek_talebi = rpois(n, 2))
d$kayip <- rbinom(n, 1, plogis(0.5 - 0.06 * d$kidem_ay + 0.35 * d$destek_talebi))
print(lojistik_regresyon(kayip ~ kidem_ay + destek_talebi, d))
s <- data.frame(vardiya_saat = runif(120, 4, 12))
s$sikayet <- rpois(120, exp(-0.5 + 0.2 * s$vardiya_saat))
print(poisson_regresyon(sikayet ~ vardiya_saat, s))

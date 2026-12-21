# Altı aday açıklayıcıdan hangileri kalmalı; seçilen model yeni veride ne kadar iyi? (uydurma veri)
# Çalıştır: Rscript ornekler/03_degisken_secimi.R
library(regresyon)
set.seed(203)
n <- 80
d <- as.data.frame(matrix(rnorm(n * 6), n, dimnames = list(NULL, paste0("x", 1:6))))
d$y <- 2 + 1.5 * d$x1 - 1 * d$x3 + 0.8 * d$x5 + rnorm(n)
s <- degisken_sec(y ~ x1 + x2 + x3 + x4 + x5 + x6, d, yontem = "adimsal")
print(s)
# Gerçek modelde yalnız x1, x3, x5 var; bu tohumda adımsal seçim gürültü değişkeni x6'yı da alıyor.
# Bu yüzden seçimden sonra ayrı kümeyle doğrulama yapılır (SECIM-REHBERI yanlış 8).
secilen <- reformulate(s$deger, "y")
print(dogrulama(secilen, d, oran = 0.7, k = 5))

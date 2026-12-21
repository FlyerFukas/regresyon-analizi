# Final kaynaktaki (F) örnekler ve formüller. Ayrıntı: dokuman/kaynak.

ta <- dv$tani

test_that("student türü artıklar ve Cook D tablosu", {
  s <- tani_ozetten(e = ta$e, h = ta$h, ms_res = ta$ms_res, n = ta$n, p = ta$p)
  tb <- s$ek$tablo
  yakin(tb$r, c(1, 1.732, 5.196, 5.196), 0.001)
  yakin(tb$cook, c(1.5, 1.5, 1.5, 0.0848), 0.001)
  yakin(s$ek$esik_kaldirac, 12 / 54, 1e-12)
})

test_that("r'den geri hesaplanan artıklar: e1 = 0,6325 (0,6375 değil), e4 = 10,296", {
  s <- tani_ozetten(r = ta$r, h = ta$h, ms_res = ta$ms_res, n = ta$n, p = ta$p)
  yakin(s$ek$tablo$e[c(1, 4)], c(0.6325, 10.296), 0.001)
})

test_that("gözlem 3 için Cook D ara hesabı duzeltilen (1,80 değil 1,50)", {
  D3 <- 5.196^2 / 6 * 0.25 / 0.75
  yakin(D3, 1.5, 0.001)
  expect_gt(abs(D3 - 1.80), 0.25)
})

test_that("sınıflandırma: kaldıraç 1-3, aykırı 3-4, Cook > 1 1-3", {
  tb <- tani_ozetten(e = ta$e, h = ta$h, ms_res = ta$ms_res, n = ta$n, p = ta$p)$ek$tablo
  expect_equal(which(tb$kaldirac), 1:3)
  expect_equal(which(abs(tb$r) > 3), 3:4)
  expect_equal(which(tb$cook > 1), 1:3)
})

test_that("d eşiği: klasik 2, literatür 3 (Montgomery 4.2.2)", {
  e <- c(0, 0, 2.5 * 2, 0); h <- rep(0.1, 4)
  lit <- tani_ozetten(e = e, h = h, ms_res = 4, n = 40, p = 3)$ek$tablo
  klasik <- tani_ozetten(e = e, h = h, ms_res = 4, n = 40, p = 3, kural = "klasik")$ek$tablo
  expect_false(lit$aykiri[3] && abs(lit$r[3]) <= 3)
  expect_true(klasik$aykiri[3])
})

test_that("DFBETAS paydasında karekök gerekir duzeltilen", {
  set.seed(4)
  d <- data.frame(x1 = rnorm(15), x2 = rnorm(15)); d$y <- 1 + d$x1 - d$x2 + rnorm(15)
  m <- lm(y ~ x1 + x2, d)
  s <- etki_tanilari(m)
  expect_equal(unname(s$ek$dfbetas), unname(dfbetas(m)), tolerance = 1e-10)
  C <- solve(crossprod(model.matrix(m)))
  fark <- coef(m)[2] - sapply(1:15, function(i) coef(lm(y ~ x1 + x2, d[-i, ]))[2])
  kaynağın <- fark / (s$ek$tablo$S2_i * C[2, 2])
  expect_false(isTRUE(all.equal(unname(kaynağın), unname(dfbetas(m)[, 2]))))
})

test_that("PRESS artığı = y_i - ŷ_(i) ve R-student = gözlem silinerek", {
  m <- lm(verim ~ gubre, dv$bugday)
  s <- etki_tanilari(m)
  silinmis <- sapply(1:5, function(i) { mi <- lm(verim ~ gubre, dv$bugday[-i, ]); dv$bugday$verim[i] - predict(mi, dv$bugday[i, ]) })
  expect_equal(unname(s$ek$tablo$press), unname(silinmis), tolerance = 1e-10)
  S2i <- sapply(1:5, function(i) summary(lm(verim ~ gubre, dv$bugday[-i, ]))$sigma^2)
  expect_equal(s$ek$tablo$S2_i, S2i, tolerance = 1e-10)
})

test_that("AEKK normal denklemleri duzeltilen (Σw ve β1 terimi eksik)", {
  x <- c(1, 2, 3, 4, 5, 6); y <- c(2.1, 3.9, 6.2, 7.8, 10.5, 11.6); w <- c(1, 2, 1, 3, 1, 2)
  m <- lm(y ~ x, weights = w)
  b0 <- coef(m)[[1]]; b1 <- coef(m)[[2]]
  expect_equal(sum(w * y), b0 * sum(w) + b1 * sum(w * x))
  expect_equal(sum(w * x * y), b0 * sum(w * x) + b1 * sum(w * x^2))
  expect_false(isTRUE(all.equal(sum(w * y), b0 * sum(w * x))))
  X <- cbind(1, x); W <- diag(w)
  expect_equal(unname(drop(solve(t(X) %*% W %*% X, t(X) %*% W %*% y))), unname(coef(m)))
  s <- coklu_regresyon(y ~ x, data.frame(x, y), agirlik = w)
  expect_equal(s$ek$katsayilar$tahmin, unname(coef(m)))
})

test_that("doğrusallaştırma: y = b0·x^b1 ve y = b0·e^(b1 x) tam geri bulunur", {
  x <- 1:8
  expect_equal(unname(dogrusallastir(x, 3 * x^1.5, "us")$deger), c(3, 1.5), tolerance = 1e-10)
  expect_equal(unname(dogrusallastir(x, 2 * exp(0.3 * x), "ustel")$deger), c(2, 0.3), tolerance = 1e-10)
  expect_equal(unname(dogrusallastir(x, x / (2 * x - 0.5), "ters")$deger), c(2, 0.5), tolerance = 1e-10)
})

test_that("Box-Cox: σ ∝ E(y) (σ² ∝ E(y)²) verisinde ln y önerilir", {
  set.seed(6)
  x <- rep(1:20, 3)
  y <- exp(1 + 0.1 * x + rnorm(60, sd = 0.2))
  s <- donusum_oner(y ~ x, data.frame(x, y))
  expect_equal(s$ek$oneri_lambda, 0)
  expect_true(0 >= s$guven_araligi[1] && 0 <= s$guven_araligi[2])
})

test_that("kukla değişken modeli: dört alt doğru (kesen / eğim farkı)", {
  set.seed(9)
  d <- expand.grid(x1 = 1:6, alet = c("A", "B"), yag = c("dusuk", "orta"))
  d$x2 <- as.integer(d$alet == "B"); d$x3 <- as.integer(d$yag == "orta")
  d$y <- 10 + 2 * d$x1 + 3 * d$x2 - 1 * d$x3 + 0.5 * d$x1 * d$x2 + 0.2 * d$x1 * d$x3 + rnorm(nrow(d), sd = 0.01)
  b <- coef(lm(y ~ x1 + x2 + x3 + x1:x2 + x1:x3, d))
  BO <- d$alet == "B" & d$yag == "orta"
  alt <- coef(lm(y ~ x1, d[BO, ]))
  expect_equal(unname(alt), unname(c(b[1] + b[3] + b[4], b[2] + b[5] + b[6])), tolerance = 1e-3)
})

test_that("kukla kodlama: a düzey → a - 1 sütun, kılavuz kategori 0", {
  K <- kukla_kodla(dv$maas$egitim, kilavuz = "LM")
  expect_equal(ncol(K), 2)
  expect_equal(unname(K[, "UM"]), c(0, 1, 1, 0, 1, 0))
  expect_equal(unname(K[, "YM"]), c(0, 0, 0, 1, 0, 1))
  expect_equal(attr(K, "kilavuz"), "LM")
  s <- coklu_regresyon(maas ~ yonetim + egitim, dv$maas)
  expect_equal(s$ek$katsayilar$terim, c("(Intercept)", "yonetim", "egitimUM", "egitimYM"))
})

test_that("tek sütunda 0-1-2-3 kodlama eşit aralık dayatır (mantıksız)", {
  set.seed(12)
  tur <- factor(rep(c("yok", "pencere", "pompa", "merkezi"), each = 5), levels = c("yok", "pencere", "pompa", "merkezi"))
  y <- c(10, 30, 32, 60)[tur] + rnorm(20, sd = 0.5)
  kod <- as.integer(tur) - 1
  tek <- lm(y ~ kod); kukla <- lm(y ~ tur)
  expect_gt(sum(residuals(tek)^2), 50 * sum(residuals(kukla)^2))
})

test_that("iki değişkenli korelasyon biçimi: β̂1 = (r1y - r12 r2y)/(1 - r12²)", {
  set.seed(14)
  x1 <- rnorm(30); x2 <- 0.7 * x1 + rnorm(30); y <- 1 + x1 + 2 * x2 + rnorm(30)
  r <- cor(cbind(x1, x2, y))
  b1 <- (r[1, 3] - r[1, 2] * r[2, 3]) / (1 - r[1, 2]^2)
  b2 <- (r[2, 3] - r[1, 2] * r[1, 3]) / (1 - r[1, 2]^2)
  s <- standart_katsayilar(y ~ x1 + x2, data.frame(x1, x2, y))
  expect_equal(unname(s$deger), c(b1, b2), tolerance = 1e-10)
  C <- solve(r[1:2, 1:2])
  expect_equal(C[1, 1], 1 / (1 - r[1, 2]^2))
})

test_that("VIF = 1/(1 - Rj²) = korelasyon matrisinin tersinin köşegeni", {
  set.seed(15)
  d <- data.frame(x1 = rnorm(25), x3 = rnorm(25)); d$x2 <- d$x1 + rnorm(25, sd = 0.1); d$y <- rnorm(25)
  v <- cok_baglanti(y ~ x1 + x2 + x3, d)$ek$vif
  R2_1 <- summary(lm(x1 ~ x2 + x3, d))$r.squared
  expect_equal(unname(v["x1"]), 1 / (1 - R2_1), tolerance = 1e-10)
  expect_gt(max(v), 10)
})

test_that("koşul sayısı tek sayı λmax/λmin duzeltilen (kaynakta λmax/λj)", {
  set.seed(16)
  d <- data.frame(x1 = rnorm(30), x3 = rnorm(30)); d$x2 <- d$x1 + rnorm(30, sd = 0.05); d$y <- rnorm(30)
  s <- cok_baglanti(y ~ x1 + x2 + x3, d)
  oz <- eigen(cor(d[, c("x1", "x2", "x3")]))$values
  expect_equal(s$ek$kosul_sayisi, max(oz) / min(oz))
  expect_equal(max(s$ek$kosul_endeksleri), s$ek$kosul_sayisi)
  expect_equal(length(s$ek$kosul_endeksleri), 3)
})

test_that("ridge: k = 0'da EKK, k büyüdükçe katsayı normu küçülür", {
  set.seed(17)
  d <- data.frame(x1 = rnorm(30)); d$x2 <- d$x1 + rnorm(30, sd = 0.05); d$y <- 1 + d$x1 + d$x2 + rnorm(30)
  r0 <- ridge_regresyon(y ~ x1 + x2, d, k = 0)
  expect_equal(unname(r0$deger), unname(coef(lm(y ~ x1 + x2, d))), tolerance = 1e-8)
  iz <- ridge_regresyon(y ~ x1 + x2, d, k = c(0, 0.01, 0.1, 1))$ek$iz
  normlar <- colSums(iz^2)
  expect_true(all(diff(normlar) < 0))
})

test_that("polinom: ikinci dereceden veride ileri ve geri seçim 2'yi bulur", {
  set.seed(8)
  x <- seq(-3, 3, length.out = 40); y <- 1 + 2 * x - 1.5 * x^2 + rnorm(40, sd = 0.5)
  expect_equal(polinom_sec(x, y, 4, "ileri")$deger, 2)
  expect_equal(polinom_sec(x, y, 4, "geri")$deger, 2)
})

test_that("kötü koşulluluk: ham kuvvetlerde koşul sayısı merkezlemeyle düşer", {
  x <- seq(10, 20, length.out = 30); y <- x^2 / 10 + sin(x)
  ham <- polinom_sec(x, y, 3, "geri", alfa = 1)$ek$kosul_sayisi
  mer <- polinom_sec(x, y, 3, "geri", alfa = 1, merkezle = TRUE)$ek$kosul_sayisi
  expect_gt(ham, 100 * mer)
})

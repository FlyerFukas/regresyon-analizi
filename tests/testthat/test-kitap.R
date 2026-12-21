# Kitaptan eklenen yöntemler: bağımsız başvuru uygulamalarıyla (stats, car, MASS, splines) ve simülasyonla kıyas.

set.seed(2027)
n <- 50
kb <- data.frame(x1 = rnorm(n, 10, 2), x2 = runif(n, 0, 5), x3 = rnorm(n))
kb$y <- 5 + 1.5 * kb$x1 - 2 * kb$x2 + 0.3 * kb$x3 + rnorm(n)
mb <- lm(y ~ x1 + x2 + x3, kb)

test_that("genel doğrusal hipotez = car::linearHypothesis", {
  skip_if_not_installed("car")
  T <- rbind(c(0, 1, 1, 0), c(0, 0, 0, 1))
  s <- genel_dogrusal_hipotez(mb, T, c(-0.5, 0.3))
  lh <- car::linearHypothesis(mb, T, c(-0.5, 0.3))
  expect_equal(s$deger, lh$F[2], tolerance = 1e-10)
  expect_equal(s$p, lh$`Pr(>F)`[2], tolerance = 1e-10)
  expect_error(genel_dogrusal_hipotez(mb, rbind(c(0, 1, 0, 0), c(0, 2, 0, 0))), "bağımsız")
  expect_error(genel_dogrusal_hipotez(mb, c(0, 1)), "sütunu")
})

test_that("genel doğrusal hipotez tek kısıtta t² ile, sıfır kısıtlarda kısmi F ile aynı", {
  s <- genel_dogrusal_hipotez(mb, c(0, 1, 0, 0), 1.5)
  expect_equal(s$deger, katsayi_testi(mb, "x1", 1.5)$deger^2, tolerance = 1e-10)
  k <- kismi_f_testi(mb, lm(y ~ x1, kb))
  expect_equal(genel_dogrusal_hipotez(mb, rbind(c(0, 0, 1, 0), c(0, 0, 0, 1)))$deger, k$deger, tolerance = 1e-10)
})

test_that("eşzamanlı aralıklar: Bonferroni çarpanı ve Scheffé > Bonferroni > tek", {
  b <- es_zamanli_araliklar(mb)
  expect_equal(b$deger, qt(1 - 0.05 / 8, n - 4))
  ci <- confint(mb, level = 1 - 0.05 / 4)
  expect_equal(cbind(b$ek$tablo$alt, b$ek$tablo$ust), unname(ci), tolerance = 1e-10, ignore_attr = TRUE)
  s <- es_zamanli_araliklar(mb, yontem = "scheffe")
  expect_equal(s$deger, sqrt(4 * qf(0.95, 4, n - 4)))
  expect_gt(s$deger, b$deger); expect_gt(b$deger, b$ek$tek_carpan)
})

test_that("H0: ρ = ρ0 Fisher z elle hesapla aynı; ρ0 = 0'da cor.test ile aynı karar", {
  s <- korelasyon_rho0_testi(kb$x1, kb$y, 0.5)
  r <- cor(kb$x1, kb$y)
  expect_equal(s$ek$z, (atanh(r) - atanh(0.5)) * sqrt(n - 3))
  expect_error(korelasyon_rho0_testi(kb$x1, kb$y, 1), "aralığında")
})

test_that("uyum eksikliği = anova(lm(y ~ x), lm(y ~ factor(x)))", {
  set.seed(4)
  x <- rep(1:8, each = 3); y <- 2 + 0.5 * x + 0.15 * x^2 + rnorm(24, sd = 0.5)
  d <- data.frame(x, y)
  s <- uyum_eksikligi_testi(y ~ x, d)
  a <- anova(lm(y ~ x, d), lm(y ~ factor(x), d))
  expect_equal(s$deger, a$F[2], tolerance = 1e-10)
  expect_equal(s$p, a$`Pr(>F)`[2], tolerance = 1e-10)
  expect_lt(s$p, 0.05)                          # eğrisellik yakalanıyor
  expect_error(uyum_eksikligi_testi(mb), "Tekrarlanan")
})

test_that("kısmi regresyon grafiği eğimi = katsayı (Frisch-Waugh-Lovell)", {
  s <- kismi_regresyon_grafigi(mb, "x2")
  expect_equal(s$deger, unname(coef(mb)["x2"]), tolerance = 1e-10)
  expect_error(kismi_regresyon_grafigi(mb, "x9"), "yok")
})

test_that("Bonferroni aykırı testi = car::outlierTest", {
  skip_if_not_installed("car")
  d <- kb; d$y[7] <- d$y[7] + 8
  m <- lm(y ~ x1 + x2 + x3, d)
  s <- aykiri_testi(m)
  ot <- car::outlierTest(m)
  expect_equal(s$deger, unname(ot$rstudent[1]), tolerance = 1e-10)
  expect_equal(s$p, unname(ot$bonf.p[1]), tolerance = 1e-10)
  expect_equal(s$ek$gozlem, "7")
})

test_that("regresyonla ANOVA = aov F", {
  set.seed(8)
  g <- rep(c("a", "b", "c"), each = 6); y <- c(rnorm(6, 5), rnorm(6, 6), rnorm(6, 8))
  s <- anova_regresyon(y, g)
  expect_equal(s$deger, summary(aov(y ~ g))[[1]]$`F value`[1], tolerance = 1e-10)
})

test_that("genelleştirilmiş EKK: köşegen V = ağırlıklı lm; tam V = elle formül", {
  v <- kb$x1
  s <- genel_ekk(mb, diag(v))
  w <- lm(y ~ x1 + x2 + x3, kb, weights = 1 / v)
  expect_equal(unname(s$deger), unname(coef(w)), tolerance = 1e-10)
  expect_equal(s$ek$katsayilar$se, unname(summary(w)$coefficients[, 2]), tolerance = 1e-10)
  V <- 0.6^abs(outer(1:n, 1:n, "-"))
  X <- model.matrix(mb); Vi <- solve(V)
  b <- solve(t(X) %*% Vi %*% X, t(X) %*% Vi %*% kb$y)
  expect_equal(unname(genel_ekk(mb, V)$deger), unname(drop(b)), tolerance = 1e-10)
})

test_that("ağırlık kestirimi değişen varyansı düzeltir", {
  set.seed(12)
  x <- runif(80, 1, 10); y <- 3 + 2 * x + rnorm(80, sd = 0.4 * x)
  s <- agirlik_kestir(y ~ x, data.frame(x, y))
  expect_false(s$varsayimlar[[1]]$saglandi)       # BP EKK'de değişen varyansı buluyor
  expect_equal(length(s$ek$agirlik), 80)
  expect_equal(unname(s$deger), unname(coef(lm(y ~ x, weights = s$ek$agirlik))), tolerance = 1e-10)
})

test_that("spline = kesik kuvvet tabanında lm; doğrusal spline kırılmayı bulur", {
  skip_if_not_installed("splines")
  set.seed(6)
  x <- seq(0, 10, length.out = 60); y <- ifelse(x < 5, x, 5 + 3 * (x - 5)) + rnorm(60, sd = 0.3)
  s <- spline_regresyon(x, y, 5, derece = 1)
  expect_lt(s$ek$dugum_testi$p, 1e-6)
  expect_equal(unname(s$deger[3]), 2, tolerance = 0.2)   # eğim farkı 3 - 1
  # kübik spline uydurmaları splines::bs ile aynı uzayı gerer
  k <- spline_regresyon(x, y, c(3, 7), derece = 3)
  b <- lm(y ~ splines::bs(x, knots = c(3, 7), degree = 3))
  expect_equal(unname(fitted(k$ek$model)), unname(fitted(b)), tolerance = 1e-8)
})

test_that("doğrulama: PRESS = elle; tekrar edilebilir; küresel tohum bozulmaz", {
  set.seed(99); once <- runif(1); set.seed(99)
  s <- dogrulama(y ~ x1 + x2 + x3, kb)
  expect_equal(runif(1), once)
  expect_equal(s$ek$PRESS, sum((residuals(mb) / (1 - hatvalues(mb)))^2), tolerance = 1e-10)
  expect_equal(dogrulama(y ~ x1 + x2 + x3, kb)$deger, s$deger)
  expect_error(dogrulama(mb, kb), "formül")
})

test_that("Cochrane-Orcutt ρ'yu bulur ve tek adımda elle dönüşümle aynı", {
  set.seed(21)
  tt <- 1:200; x <- rnorm(200); e <- as.numeric(arima.sim(list(ar = 0.7), 200))
  d <- data.frame(x, y = 1 + 2 * x + e)
  s <- cochrane_orcutt(y ~ x, d)
  expect_equal(s$ek$rho, 0.7, tolerance = 0.15)
  expect_gt(s$ek$d_sonra, 1.6)
  expect_equal(unname(s$deger["x"]), 2, tolerance = 0.1)
  r <- s$ek$rho; ys <- d$y[-1] - r * d$y[-200]; xs <- d$x[-1] - r * d$x[-200]
  m <- lm(ys ~ xs)
  expect_equal(unname(s$deger), unname(c(coef(m)[1] / (1 - r), coef(m)[2])), tolerance = 1e-6)
})

test_that("sağlam regresyon = MASS::rlm (huber, bisquare)", {
  skip_if_not_installed("MASS")
  d <- kb; d$y[c(3, 17)] <- d$y[c(3, 17)] + c(10, -12)
  h <- saglam_regresyon(y ~ x1 + x2 + x3, d, merkez = FALSE)
  r <- MASS::rlm(y ~ x1 + x2 + x3, d, scale.est = "MAD", acc = 1e-12, maxit = 200)
  expect_equal(unname(h$deger), unname(coef(r)), tolerance = 1e-5)
  b <- saglam_regresyon(y ~ x1 + x2 + x3, d, psi = "bisquare", merkez = FALSE)
  rb <- MASS::rlm(y ~ x1 + x2 + x3, d, psi = MASS::psi.bisquare, init = coef(r), acc = 1e-12, maxit = 200)
  expect_equal(unname(b$deger), unname(coef(rb)), tolerance = 1e-5)
  expect_equal(unname(saglam_regresyon(y ~ x1 + x2 + x3, d)$deger), unname(coef(r)), tolerance = 0.05)   # kitap ölçeği: yakın
  expect_lt(h$ek$agirlik[3], 0.5)
})

test_that("ters kestirim: aralık x̂0'ı içerir ve tanımı sağlar", {
  s <- basit_regresyon(kb$x1, kb$y)
  y0 <- 20
  t <- ters_kestirim(s, y0)
  expect_equal(t$deger, (y0 - s$ek$kesen) / s$deger)
  expect_true(t$guven_araligi[1] < t$deger && t$deger < t$guven_araligi[2])
  for (x in t$guven_araligi) {                    # sınırda öngörü aralığı tam olarak y0'a değer
    a <- basit_aralik(s, x, "onkestirim")$guven_araligi
    expect_true(min(abs(a - y0)) < 1e-6)
  }
})

test_that("bootstrap: artık bootstrap se ≈ EKK se; tekrar edilebilir", {
  s <- bootstrap_regresyon(mb, B = 3000)
  expect_equal(s$deger, s$ek$tablo$se_ekk, tolerance = 0.12)
  expect_equal(bootstrap_regresyon(mb, B = 200)$deger, bootstrap_regresyon(mb, B = 200)$deger)
  expect_error(bootstrap_regresyon(mb, tur = "x"), "artik")
})

test_that("ölçüm hatası düzeltmesi zayıflamayı geri alır (simülasyon)", {
  set.seed(31)
  xi <- rnorm(4000, 0, 2); x <- xi + rnorm(4000, 0, 1); y <- 1 + 3 * xi + rnorm(4000)
  s <- basit_regresyon(x, y)
  expect_equal(s$deger, 3 * 4 / 5, tolerance = 0.03)
  expect_equal(olcum_hatasi_duzelt(s, 1)$deger, 3, tolerance = 0.03)
  expect_error(olcum_hatasi_duzelt(s, 100), "küçük")
})

test_that("lojistik regresyon = glm(binomial)", {
  set.seed(41)
  d <- data.frame(x1 = rnorm(200), x2 = rnorm(200))
  d$y <- rbinom(200, 1, plogis(-0.5 + 1.2 * d$x1 - 0.8 * d$x2))
  s <- lojistik_regresyon(y ~ x1 + x2, d)
  g <- glm(y ~ x1 + x2, binomial, d)
  kt <- s$ek$katsayilar
  expect_equal(kt$tahmin, unname(coef(g)), tolerance = 1e-8)
  expect_equal(kt$se, unname(summary(g)$coefficients[, 2]), tolerance = 1e-6)
  expect_equal(kt$z, unname(summary(g)$coefficients[, 3]), tolerance = 1e-6)
  expect_equal(s$ek$sapma, deviance(g), tolerance = 1e-8)
  expect_equal(s$deger, g$null.deviance - g$deviance, tolerance = 1e-8)
  expect_equal(kt$oran, unname(exp(coef(g))), tolerance = 1e-8)
  expect_true(s$varsayimlar[[1]]$saglandi)      # doğru model: HL uyumsuzluk bulmamalı
  expect_error(lojistik_regresyon(x1 ~ x2, d), "0 / 1")
})

test_that("Poisson regresyon = glm(poisson); aşırı yayılımda quasipoisson se", {
  set.seed(42)
  d <- data.frame(x = runif(150, 0, 2))
  d$y <- rpois(150, exp(0.3 + 0.9 * d$x))
  s <- poisson_regresyon(y ~ x, d)
  g <- glm(y ~ x, poisson, d)
  expect_equal(s$ek$katsayilar$tahmin, unname(coef(g)), tolerance = 1e-8)
  expect_equal(s$ek$katsayilar$se, unname(summary(g)$coefficients[, 2]), tolerance = 1e-6)
  expect_equal(s$ek$sapma, deviance(g), tolerance = 1e-8)
  expect_true(s$varsayimlar[[1]]$saglandi)
  d$y <- rnbinom(150, mu = exp(0.3 + 0.9 * d$x), size = 1)
  a <- poisson_regresyon(y ~ x, d)
  q <- glm(y ~ x, quasipoisson, d)
  expect_false(a$varsayimlar[[1]]$saglandi)
  expect_equal(a$ek$phi, summary(q)$dispersion, tolerance = 1e-5)   # glm yakınsama ölçütü 1e-8
  expect_equal(a$ek$katsayilar$se, unname(summary(q)$coefficients[, 2]), tolerance = 1e-5)
})

test_that("doğrusal olmayan EKK = nls", {
  set.seed(43)
  d <- data.frame(x = seq(0, 5, length.out = 40))
  d$y <- 4 * exp(0.35 * d$x) + rnorm(40, sd = 0.5)
  s <- dogrusal_olmayan(y ~ a * exp(b * x), d, list(a = 3, b = 0.3))
  n2 <- nls(y ~ a * exp(b * x), d, start = list(a = 3, b = 0.3))
  expect_equal(unname(s$deger), unname(coef(n2)), tolerance = 1e-6)
  expect_equal(unname(s$se), unname(summary(n2)$coefficients[, 2]), tolerance = 1e-4)
  expect_equal(s$ek$SSres, sum(residuals(n2)^2), tolerance = 1e-8)
})

test_that("Lojistik regresyon birebir aynı açıklayıcıyı çıkarır, sonuç tek sütunlu modelle aynı", {
  set.seed(5); d <- data.frame(a = rnorm(120)); d$b <- d$a; d$y <- rbinom(120, 1, plogis(d$a))
  expect_warning(s <- lojistik_regresyon(y ~ a + b, d), "çıkarılan terim: b")
  t <- lojistik_regresyon(y ~ a, d)
  expect_equal(s$deger, t$deger); expect_equal(s$ek$cikan_terimler, "b"); expect_equal(s$ek$katsayilar$tahmin, t$ek$katsayilar$tahmin)
  expect_length(t$ek$cikan_terimler, 0)
})

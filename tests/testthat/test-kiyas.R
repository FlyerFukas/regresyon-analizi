# Bağımsız başvuru uygulamalarıyla kıyas: stats (lm, anova, confint, predict, influence.measures),
# car, lmtest, MASS, leaps.

set.seed(2026)
n <- 40
kd <- data.frame(x1 = rnorm(n, 10, 2), x2 = runif(n, 0, 5), x3 = rnorm(n))
kd$y <- 5 + 1.5 * kd$x1 - 2 * kd$x2 + 0.3 * kd$x3 + rnorm(n)
km <- lm(y ~ x1 + x2 + x3, kd)

test_that("basit regresyon = lm / confint / predict", {
  m <- lm(y ~ x1, kd)
  s <- basit_regresyon(kd$x1, kd$y)
  sm <- summary(m)
  expect_equal(c(s$ek$kesen, s$deger), unname(coef(m)), tolerance = 1e-10)
  expect_equal(c(s$ek$se_kesen, s$se), unname(sm$coefficients[, 2]), tolerance = 1e-10)
  expect_equal(s$p, sm$coefficients[2, 4], tolerance = 1e-8)
  expect_equal(s$ek$R2, sm$r.squared, tolerance = 1e-12)
  expect_equal(s$ek$R2_duzeltilmis, sm$adj.r.squared, tolerance = 1e-12)
  expect_equal(s$guven_araligi, unname(confint(m)[2, ]), tolerance = 1e-10)
  for (tur in c("ortalama", "onkestirim")) {
    a <- basit_aralik(s, 11, tur)
    p <- predict(m, data.frame(x1 = 11), interval = if (tur == "ortalama") "confidence" else "prediction")
    expect_equal(a$guven_araligi, unname(p[1, 2:3]), tolerance = 1e-10)
  }
})

test_that("ozetten_basit = basit_regresyon", {
  x <- kd$x1; y <- kd$y
  a <- basit_regresyon(x, y)
  b <- ozetten_basit(n, mean(x), mean(y), sum((x - mean(x))^2), sum((x - mean(x)) * (y - mean(y))), sum((y - mean(y))^2))
  expect_equal(b$guven_araligi, a$guven_araligi, tolerance = 1e-10)
  expect_true(is.na(b$varsayimlar[[1]]$saglandi))
})

test_that("çoklu regresyon = summary.lm (katsayı, se, t, p, F, R²)", {
  s <- coklu_regresyon(km)
  sm <- summary(km)
  kt <- s$ek$katsayilar
  expect_equal(as.matrix(kt[, c("tahmin", "se", "t", "p")]), unname(sm$coefficients), tolerance = 1e-8, ignore_attr = TRUE)
  expect_equal(s$deger, unname(sm$fstatistic[1]), tolerance = 1e-10)
  expect_equal(s$ek$R2_duzeltilmis, sm$adj.r.squared, tolerance = 1e-12)
  expect_equal(as.matrix(kt[, c("alt", "ust")]), unname(confint(km)), tolerance = 1e-10, ignore_attr = TRUE)
})

test_that("standartlaştırılmış katsayılar = ölçeklenmiş veride lm", {
  z <- as.data.frame(scale(kd))
  expect_equal(unname(standart_katsayilar(km)$deger), unname(coef(lm(y ~ x1 + x2 + x3, z))[-1]), tolerance = 1e-10)
})

test_that("kısmi F = anova(indirgenmiş, tam); iç içe olmayan model reddedilir", {
  s <- kismi_f_testi(y ~ x1 + x2 + x3, y ~ x1, veri = kd)
  a <- anova(lm(y ~ x1, kd), km)
  expect_equal(s$deger, a$F[2], tolerance = 1e-10)
  expect_equal(s$p, a$`Pr(>F)`[2], tolerance = 1e-10)
  expect_equal(s$ek$kisit_sayisi, 2)
  expect_error(kismi_f_testi(lm(y ~ x1 + x2, kd), lm(y ~ x3, kd)), "içinde değil")
})

test_that("tek katsayı testi H0: β = b ve linearHypothesis", {
  skip_if_not_installed("car")
  s <- katsayi_testi(km, "x1", 1.5)
  lh <- car::linearHypothesis(km, "x1 = 1.5")
  expect_equal(s$deger^2, lh$F[2], tolerance = 1e-10)
  expect_equal(s$p, lh$`Pr(>F)`[2], tolerance = 1e-10)
})

test_that("aralik_kestirimi = predict(interval =)", {
  yeni <- data.frame(x1 = c(9, 12), x2 = c(1, 4), x3 = c(0, 1))
  for (tur in c("ortalama", "onkestirim")) {
    a <- aralik_kestirimi(km, yeni, tur)
    p <- predict(km, yeni, interval = if (tur == "ortalama") "confidence" else "prediction")
    expect_equal(cbind(a$ek$alt, a$ek$ust), unname(p[, 2:3]), tolerance = 1e-10, ignore_attr = TRUE)
  }
  uzak <- aralik_kestirimi(km, data.frame(x1 = 30, x2 = 2, x3 = 0))
  expect_true(uzak$ek$disdegerleme)
})

test_that("matris_ekk = lm", {
  X <- model.matrix(km); y <- kd$y
  s <- matris_ekk(solve(crossprod(X)), crossprod(X, y), sum(y^2), n)
  expect_equal(unname(s$deger), unname(coef(km)), tolerance = 1e-8)
  expect_equal(s$ek$MSres, summary(km)$sigma^2, tolerance = 1e-8)
})

test_that("σ² aralığı ki-kare formülü", {
  s <- sigma2_araligi(km)
  ss <- sum(residuals(km)^2)
  expect_equal(s$guven_araligi, ss / qchisq(c(0.975, 0.025), 36))
})

test_that("orijinden regresyon = lm(y ~ 0 + x)", {
  m <- lm(y ~ 0 + x1, kd)
  s <- orijinden_regresyon(kd$x1, kd$y)
  expect_equal(s$deger, unname(coef(m)))
  expect_equal(s$se, summary(m)$coefficients[1, 2], tolerance = 1e-10)
  expect_equal(s$ek$R0_kare, summary(m)$r.squared, tolerance = 1e-12)
  a <- orijinden_aralik(s, 11, "onkestirim")
  expect_equal(a$guven_araligi, unname(predict(m, data.frame(x1 = 11), interval = "prediction")[1, 2:3]), tolerance = 1e-10)
})

test_that("korelasyon testi = cor.test", {
  s <- korelasyon_testi(kd$x1, kd$y)
  ct <- cor.test(kd$x1, kd$y)
  expect_equal(s$deger, unname(ct$estimate)); expect_equal(s$p, ct$p.value, tolerance = 1e-10)
  expect_equal(s$guven_araligi, as.numeric(ct$conf.int), tolerance = 1e-10)
})

test_that("etki tanıları = influence.measures / rstandard / rstudent", {
  s <- etki_tanilari(km)
  tb <- s$ek$tablo
  im <- influence.measures(km)$infmat
  expect_equal(tb$h, unname(hatvalues(km)), tolerance = 1e-10)
  expect_equal(tb$r, unname(rstandard(km)), tolerance = 1e-10)
  expect_equal(tb$t, unname(rstudent(km)), tolerance = 1e-10)
  expect_equal(tb$cook, unname(cooks.distance(km)), tolerance = 1e-10)
  expect_equal(tb$dffits, unname(dffits(km)), tolerance = 1e-10)
  expect_equal(tb$covratio, unname(covratio(km)), tolerance = 1e-10)
  expect_equal(unname(s$ek$dfbetas), unname(im[, 1:4]), tolerance = 1e-10)
  expect_equal(tb$press, unname(residuals(km) / (1 - hatvalues(km))), tolerance = 1e-10)
  expect_equal(tb$d, unname(residuals(km) / summary(km)$sigma), tolerance = 1e-10)
})

test_that("VIF = car::vif", {
  skip_if_not_installed("car")
  expect_equal(unname(cok_baglanti(km)$ek$vif), unname(car::vif(km)), tolerance = 1e-10)
})

test_that("Breusch-Pagan, RESET, Durbin-Watson = lmtest", {
  skip_if_not_installed("lmtest")
  bp <- breusch_pagan(km); lb <- lmtest::bptest(km)
  expect_equal(attr(bp, "istatistik"), unname(lb$statistic), tolerance = 1e-10)
  expect_equal(attr(bp, "p"), unname(lb$p.value), tolerance = 1e-10)
  rs <- reset_testi(km); lr <- lmtest::resettest(km)
  expect_equal(attr(rs, "istatistik"), unname(lr$statistic), tolerance = 1e-8)
  expect_equal(attr(rs, "p"), lr$p.value, tolerance = 1e-8)
  dw <- durbin_watson(km, TRUE); ld <- lmtest::dwtest(km, alternative = "two.sided")
  expect_equal(attr(dw, "istatistik"), unname(ld$statistic), tolerance = 1e-10)
})

test_that("Durbin-Watson pozitif otokorelasyonu yakalar", {
  set.seed(3)
  e <- as.numeric(arima.sim(list(ar = 0.8), 80)); x <- 1:80; y <- 2 + 0.1 * x + e
  expect_false(durbin_watson(lm(y ~ x), TRUE)$saglandi)
  expect_true(is.na(durbin_watson(lm(y ~ x), FALSE)$saglandi))
})

test_that("Box-Cox λ = MASS::boxcox en büyük olabilirlik noktası", {
  skip_if_not_installed("MASS")
  set.seed(5)
  x <- runif(50, 1, 10); y <- (2 + 0.5 * x + rnorm(50, sd = 0.3))^2
  s <- donusum_oner(y ~ x, data.frame(x, y))
  bc <- MASS::boxcox(y ~ x, data = data.frame(x, y), lambda = seq(-2, 2, 0.01), plotit = FALSE)
  expect_equal(s$deger, bc$x[which.max(bc$y)], tolerance = 0.011)
  expect_equal(s$ek$oneri_lambda, 0.5)
})

test_that("ridge = MASS::lm.ridge (λ = n·k)", {
  skip_if_not_installed("MASS")
  for (k in c(0.01, 0.1)) {
    r <- ridge_regresyon(km, k = k)
    lr <- MASS::lm.ridge(y ~ x1 + x2 + x3, kd, lambda = n * k)
    expect_equal(unname(r$deger), unname(coef(lr)), tolerance = 1e-8)
  }
})

test_that("temel bileşenler: tüm bileşenlerle EKK", {
  t <- tbr_regresyon(km, bilesen = 3)
  expect_equal(unname(t$deger), unname(coef(km)), tolerance = 1e-8)
})

test_that("tüm alt kümeler: Cp ve düzeltilmiş R² = leaps", {
  skip_if_not_installed("leaps")
  s <- degisken_sec(km, yontem = "tum")
  tb <- s$ek$tablo
  rs <- summary(leaps::regsubsets(y ~ x1 + x2 + x3, kd, nbest = 1))
  for (k in 1:3) {
    alt <- tb[tb$p == k + 1, ]
    expect_equal(max(alt$R2_duz), rs$adjr2[k], tolerance = 1e-10)
    expect_equal(min(alt$Cp), rs$cp[k], tolerance = 1e-8)
  }
})

test_that("adımsal seçim ilgisiz değişkeni atar", {
  set.seed(10)
  d <- data.frame(a = rnorm(60), b = rnorm(60), c = rnorm(60), g = rnorm(60))
  d$y <- 1 + 2 * d$a - 1.5 * d$b + rnorm(60)
  for (y in c("ileri", "geri", "adimsal")) expect_setequal(degisken_sec(y ~ a + b + c + g, d, yontem = y)$deger, c("a", "b"))
})

test_that("AEKK = lm(weights =)", {
  w <- 1 / kd$x1
  s <- coklu_regresyon(y ~ x1 + x2, kd, agirlik = w)
  m <- lm(y ~ x1 + x2, kd, weights = w)
  expect_equal(s$ek$katsayilar$se, unname(summary(m)$coefficients[, 2]), tolerance = 1e-10)
  expect_equal(s$deger, unname(summary(m)$fstatistic[1]), tolerance = 1e-10)
  expect_equal(s$ek$R2, summary(m)$r.squared, tolerance = 1e-10)
})

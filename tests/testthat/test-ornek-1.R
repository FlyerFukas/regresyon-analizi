# Kaynaktaki çözümlü örneklerin yeniden hesabı. Tutanlar kaynağın yuvarlamasıyla karşılaştırılır;
# tutmayanların adında "duzeltilen" var ve doğru değeri kanıtlar. Ayrıntı: dokuman/kaynak.

# ------------------------------------------------------------- buğday - gübre
b <- basit_regresyon(dv$bugday$gubre, dv$bugday$verim)

test_that("tablo toplamları ve kestirilmiş denklem", {
  e <- b$ek
  expect_equal(c(e$Sxx, e$Sxy, e$Syy, e$xbar, e$ybar), c(100000, 9000, 880, 300, 57))
  expect_equal(c(e$kesen, b$deger), c(30, 0.09))
  expect_equal(c(e$SSR, e$SSres), c(810, 70))
  yakin(e$MSres, 70 / 3, 1e-12)
  yakin(e$t_kritik, 3.182, 5e-4)
})

test_that("eğim t değeri duzeltilen (kaynakta 6, doğrusu 5,892; se 0,015'e yuvarlanmış)", {
  yakin(b$se, 0.015275, 1e-6)
  yakin(b$ek$t_kritik, 3.182, 5e-4)
  t <- b$deger / b$se
  yakin(t, 5.892, 5e-4)
  expect_gt(abs(t - 6), 0.1)
  expect_equal(t^2, b$ek$F, tolerance = 1e-12)   # t² = F ()
  expect_lt(b$p, 0.05)                            # karar notla aynı: H0 red
})

test_that("ANOVA tablosu ve F", {
  yakin(b$ek$F, 34.71, 0.005)
  yakin(b$ek$F_kritik, 10.13, 0.005)
  a <- b$ek$anova
  expect_equal(a$SS, c(810, 70, 880))
  expect_equal(a$sd, c(1, 3, 4))
})

test_that("β0 güven aralığı (13,9; 46,1)", {
  yakin(b$ek$kesen_ga, c(13.9, 46.1), 0.05)
  yakin(b$ek$se_kesen, sqrt(70 / 3 * 1.1), 1e-12)
})

test_that("β1 aralığı duzeltilen (kaynakta 0,042-0,138; kesin 0,0414-0,1386)", {
  yakin(b$guven_araligi, c(0.04139, 0.13861), 5e-5)
  expect_gt(abs(b$guven_araligi[1] - 0.042), 5e-4)
})

test_that("d: x = 200 için ortalama verim 48", {
  expect_equal(basit_aralik(b, 200)$deger, 48)
})

test_that("e: önkestirim aralığı duzeltilen (kaynakta 44,51-78,49; kesin 44,49-78,51)", {
  a <- basit_aralik(b, 350, "onkestirim")
  expect_equal(a$deger, 61.5)
  yakin(a$se^2, 70 / 3 * 1.225, 1e-10)
  yakin(a$guven_araligi, c(44.4856, 78.5144), 1e-3)
  expect_gt(abs(a$guven_araligi[1] - 44.51), 0.02)
})

test_that("R² = 810/880 = 0,92", {
  yakin(b$ek$R2, 0.92, 0.001)
})

test_that("normal denklemler duzeltilen (ikinci denklemin orta adımında x_i yerine x_i²)", {
  x <- dv$bugday$gubre; y <- dv$bugday$verim
  b0 <- b$ek$kesen; b1 <- b$deger
  expect_equal(sum(x * y), b0 * sum(x) + b1 * sum(x^2))     # doğru biçim
  expect_false(isTRUE(all.equal(sum(x * y), b0 * sum(x) + b1 * sum(x))))  # kaynağın orta adımı
  expect_equal(sum(y), length(y) * b0 + b1 * sum(x))
})

test_that("β0 = ȳ - β1·x̄ duzeltilen (kaynakta x_i, çizgisiz)", {
  x <- dv$bugday$gubre
  expect_equal(b$ek$kesen, mean(dv$bugday$verim) - b$deger * mean(x))
  expect_false(all(abs(mean(dv$bugday$verim) - b$deger * x - b$ek$kesen) < 1e-9))
})

test_that("artıkların üç özelliği: Σe = 0, Σx·e = 0, Σŷ·e = 0", {
  m <- b$ek$model
  e <- residuals(m)
  expect_equal(sum(e), 0, tolerance = 1e-9)
  expect_equal(sum(dv$bugday$gubre * e), 0, tolerance = 1e-7)
  expect_equal(sum(fitted(m) * e), 0, tolerance = 1e-7)
})

# ------------------------------------------------------------- kütüphane
k <- basit_regresyon(dv$kutuphane$kitap, dv$kutuphane$maliyet)

test_that("tablo toplamları ve a: ŷ = 10 + 5,5x", {
  expect_equal(c(k$ek$SST, k$ek$Sxx, k$ek$Sxy), c(306, 10, 55))
  expect_equal(c(k$ek$kesen, k$deger), c(10, 5.5))
})

test_that("b: MSres duzeltilen (kaynakta 1,16; 3,5/3 = 1,1667) ve t (kaynakta 16,17; doğrusu 16,10)", {
  yakin(k$ek$MSres, 3.5 / 3, 1e-12)
  expect_gt(abs(k$ek$MSres - 1.16), 0.006)
  t <- k$deger / k$se
  yakin(t, 16.10, 0.005)
  expect_gt(abs(t - 16.17), 0.05)
  expect_lt(k$p, 0.05)
})

test_that("c: β1 aralığı (4,42; 6,58)", {
  yakin(k$guven_araligi, c(4.42, 6.58), 0.01)
})

test_that("d: H0: β1 = 4 duzeltilen (kaynakta t = 4,41; doğrusu 4,39), karar aynı", {
  s <- basit_parametre_testi(k, 4)
  yakin(s$deger, 4.3916, 1e-3)
  expect_gt(abs(s$deger - 4.41), 0.015)
  expect_lt(s$p, 0.05)
})

test_that("e: x = 4 ortalama maliyet aralığı (30,47; 33,53)", {
  a <- basit_aralik(k, 4)
  expect_equal(a$deger, 32)
  yakin(a$guven_araligi, c(30.47, 33.53), 0.015)
})

test_that("f: R² = 302,5/306 = 0,988", {
  yakin(k$ek$R2, 0.98856, 1e-5)
  expect_equal(k$ek$SSR, 302.5)
})

test_that("r² = R² ve korelasyon t testi = eğim t testi", {
  r <- korelasyon_testi(dv$kutuphane$kitap, dv$kutuphane$maliyet)
  expect_equal(r$deger^2, k$ek$R2, tolerance = 1e-12)
  expect_equal(r$ek$t, k$deger / k$se, tolerance = 1e-10)
})

test_that("basınç denklemi: 200 m artış basıncı 0,2 azaltır", {
  expect_equal(200 * -0.001, -0.2)
})

# ------------------------------------------------------------- bebek ağırlığı
test_that("önkestirim varyansı 0,44 ve t = 0,45", {
  d <- dv$bebek_agirlik
  X <- cbind(1, d$veri$yas)
  a <- aralik_ozetten(c(1, d$x0), solve(crossprod(X)), c(d$b0, d$b1), d$sigma2, df = 3, tur = "onkestirim")
  expect_equal(a$deger, 6.3)
  yakin(a$se^2, 0.4406, 1e-4)
  yakin((a$deger - d$sav) / a$se, 0.45, 0.005)
})

test_that("sav ortalama ağırlık hakkında: ortalama yanıt varyansı kullanılmalı duzeltilen", {
  d <- dv$bebek_agirlik
  X <- cbind(1, d$veri$yas)
  a <- aralik_ozetten(c(1, d$x0), solve(crossprod(X)), c(d$b0, d$b1), d$sigma2, df = 3, tur = "ortalama")
  t <- (a$deger - d$sav) / a$se
  yakin(t, 0.687, 0.001)
  expect_lt(abs(t), qnorm(0.975))   # σ² bilinen: z ile de, t ile de karar aynı (reddedilemez)
})

test_that("verilen doğru okunan veriden çıkmıyor duzeltilen", {
  s <- basit_regresyon(dv$bebek_agirlik$veri$yas, dv$bebek_agirlik$veri$agirlik)
  expect_equal(s$ek$Sxx, 16)
  yakin(c(s$ek$kesen, s$deger), c(3.38, 0.575), 1e-9)
  expect_false(isTRUE(all.equal(s$deger, 0.5)))
})

# ------------------------------------------------------------- test puanı (matris)
tp <- dv$test_puani

test_that("a: β̂ = (46, 1, 0,4), MSres = 4", {
  m <- matris_ekk(tp$XtX_ters, tp$Xty, tp$yty, tp$n)
  expect_equal(m$deger, c(46, 1, 0.4), tolerance = 1e-12)
  expect_equal(m$ek$SSres, 88)
  expect_equal(m$ek$MSres, 4)
})

test_that("soru satırındaki C11 = 0,003 çözümü vermiyor (çözümdeki 0,005 doğru)", {
  C <- tp$XtX_ters; C[2, 2] <- 0.003
  expect_equal(drop(C %*% tp$Xty)[2], -0.6)
})

test_that("c: t = 7,07 ve 10", {
  m <- matris_ekk(tp$XtX_ters, tp$Xty, tp$yty, tp$n)
  yakin(m$ek$katsayilar$t[2:3], c(7.07, 10), 0.005)
  yakin(m$ek$t_kritik, 2.074, 5e-4)
})

test_that("b: ortalama yanıt aralığı (125,22; 146,78), x0'Cx0 = 6,76", {
  a <- aralik_ozetten(tp$x0, tp$XtX_ters, c(46, 1, 0.4), 4, 22, "ortalama")
  expect_equal(a$deger, 136)
  expect_equal(a$ek$x0_C_x0, 6.76, tolerance = 1e-12)
  yakin(a$guven_araligi, c(125.22, 146.78), 0.01)
})

test_that("b: tek öğrenci için önkestirim gerekir duzeltilen (124,44; 147,56)", {
  a <- aralik_ozetten(tp$x0, tp$XtX_ters, c(46, 1, 0.4), 4, 22, "onkestirim")
  yakin(a$guven_araligi, c(124.44, 147.56), 0.01)
})

# ------------------------------------------------------------- verim - ısı - yağmur
vi <- dv$verim_isi

test_that("önkestirim aralığı duzeltilen (kaynakta alt sınır 57,35; kesin 57,40)", {
  a <- suppressWarnings(aralik_ozetten(vi$x0, vi$XtX_ters, vi$beta, vi$sigma2, vi$n - 3, "onkestirim"))
  expect_equal(a$deger, 64.5)
  expect_equal(a$ek$x0_C_x0, 0.26, tolerance = 1e-12)
  yakin(a$guven_araligi, c(57.395, 71.605), 1e-3)
  expect_gt(abs(a$guven_araligi[1] - 57.35), 0.04)
})

test_that("verilen (X'X)^-1 pozitif tanımlı değil duzeltilen", {
  expect_warning(aralik_ozetten(vi$x0, vi$XtX_ters, vi$beta, vi$sigma2, 17, "onkestirim"), "pozitif tanımlı")
  expect_lt(min(eigen(vi$XtX_ters)$values), 0)
})

# ------------------------------------------------------------- SSres tablosu
st <- dv$ssres_tablosu

test_that("a: tümel F = 24,75, F(4, 11) = 3,36", {
  s <- tumel_f_ozetten(st$sst, st$ss_tam, st$n, st$p_tam)
  yakin(s$deger, 24.75, 1e-9)
  yakin(s$ek$F_kritik, 3.36, 0.005)
  expect_lt(s$p, 0.05)
})

test_that("b, c, d kısmi F değerleri 12,65; 4,4; 16,5", {
  b_ <- kismi_f_ozetten(st$ss[["1,2"]], st$ss_tam, 2, st$n, st$p_tam)
  c_ <- kismi_f_ozetten(st$ss[["1,4"]], st$ss_tam, 2, st$n, st$p_tam)
  d_ <- kismi_f_ozetten(st$ss[["2,3,4"]], st$ss_tam, 1, st$n, st$p_tam)
  yakin(c(b_$deger, c_$deger, d_$deger), c(12.65, 4.4, 16.5), 1e-9)
  yakin(c(b_$ek$F_kritik, d_$ek$F_kritik), c(3.98, 4.84), 0.005)
})

test_that("SSres tablosu iç tutarsız duzeltilen (değişken eklemek SSres'i artıramaz)", {
  ss <- st$ss
  expect_gt(ss[["1,2,3"]], ss[["2,3"]])
  expect_gt(ss[["2,3,4"]], ss[["2,3"]])
  expect_error(kismi_f_ozetten(ss[["2,3"]], ss[["2,3,4"]], 1, st$n, 4), "küçük olamaz")
})

test_that("bebek boyu: t değerleri ve önem sırası (C > DA > AY), DA t duzeltilen (2,91 değil 2,917)", {
  bb <- dv$bebek_boy
  t <- bb$tahmin / bb$se
  yakin(t, c(2.9167, 0.95, 3.3333), 1e-4)
  expect_gt(abs(t[["DA"]] - 2.91), 0.005)
  expect_equal(names(sort(abs(t), decreasing = TRUE))[2], "DA")
  yakin(qt(0.975, bb$n - bb$p), 2.12, 0.001)
})

# ------------------------------------------------------------- R² ve düzeltilmiş R²
test_that("R² değişken eklenince azalmaz, düzeltilmiş R² azalabilir", {
  set.seed(13)
  d <- data.frame(x = 1:12, gurultu = rnorm(12))
  d$y <- 3 + 2 * d$x + rnorm(12)
  a <- coklu_regresyon(y ~ x, d); b2 <- coklu_regresyon(y ~ x + gurultu, d)
  expect_gte(b2$ek$R2, a$ek$R2)
  expect_equal(b2$ek$R2_duzeltilmis, 1 - (1 - b2$ek$R2) * 11 / 9, tolerance = 1e-12)
})

test_that("orijinden geçen model: R0² düzeltilmemiş, 1 - SSres/SST negatif olabilir", {
  x <- c(1, 2, 3, 4, 5); y <- c(10, 9, 11, 10, 12)
  o <- orijinden_regresyon(x, y)
  expect_equal(o$deger, sum(x * y) / sum(x^2))
  expect_equal(o$ek$df, 4)
  expect_gte(o$ek$R0_kare, 0); expect_lte(o$ek$R0_kare, 1)
  expect_lt(1 - o$ek$SSres / sum((y - mean(y))^2), 0)
  expect_equal(o$ek$tercih, "kesenli")
})

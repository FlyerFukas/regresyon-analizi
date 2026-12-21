# Giriş denetimleri, eksik değer politikası, uç durumlar.

test_that("eksik değer: varsayılan hata, dusur sayıyı yazar", {
  x <- c(1, 2, NA, 4, 5, 6); y <- c(2, 4, 5, NA, 9, 13)
  expect_error(basit_regresyon(x, y), "eksik")
  s <- basit_regresyon(x, y, eksik = "dusur")
  expect_equal(s$ek$n, 4); expect_equal(s$ek$dusen, 2)
  expect_match(s$yorum, "2 eksik gözlem")
  d <- data.frame(x = x, y = y, z = 1:6)
  expect_error(coklu_regresyon(y ~ x, d), "eksik")
  expect_equal(coklu_regresyon(y ~ x, d, eksik = "cikar")$ek$dusen, 2)
  expect_error(basit_regresyon(x, y, eksik = "sessiz"), "eksik şu")
})

test_that("tam çoklu bağlantı hata verir ve sütunu adlandırır", {
  d <- data.frame(x1 = 1:8, x3 = c(2, 5, 1, 7, 3, 8, 4, 6)); d$x2 <- 2 * d$x1 + d$x3; d$y <- rnorm(8)
  expect_error(coklu_regresyon(y ~ x1 + x3 + x2, d), "x2")
})

test_that("n ≤ p ve sabit x reddedilir", {
  expect_error(basit_regresyon(c(1, 2), c(3, 4)), "en az 3")
  expect_error(basit_regresyon(c(2, 2, 2), c(1, 2, 3)), "Sxx = 0")
  expect_error(coklu_regresyon(y ~ a + b, data.frame(y = 1:3, a = c(1, 3, 2), b = c(2, 1, 5))), "n > p")
})

test_that("güven düzeyi ve kural denetimi", {
  expect_error(basit_regresyon(1:5, c(2, 4, 5, 4, 6), guven = 95), "guven")
  expect_error(etki_tanilari(lm(dist ~ speed, cars), kural = "x"), "kural")
})

test_that("Box-Cox y ≤ 0 reddeder", {
  expect_error(donusum_oner(y ~ x, data.frame(x = 1:5, y = c(-1, 2, 3, 4, 5))), "y > 0")
})

test_that("regresyon_coz tam rapor üretir ve JSON'a çevrilir", {
  set.seed(1)
  d <- data.frame(x1 = rnorm(30), x2 = rnorm(30)); d$y <- 1 + d$x1 + rnorm(30)
  r <- regresyon_coz(y ~ x1 + x2, d)
  expect_s3_class(r, "sonuc_listesi")
  expect_true(all(c("model", "katsayi_x1", "tanilar", "cok_baglanti") %in% names(r)))
  j <- jsonlite::fromJSON(sonuc_json(r))
  expect_equal(j$model$istatistik_adi, "F")
  expect_null(j$model$ek$model)
})

test_that("print yöntemleri hata vermez", {
  s <- basit_regresyon(cars$speed, cars$dist)
  expect_output(print(s), "Yorum")
  expect_output(print(regresyon_coz(dist ~ speed, cars)), "== model ==")
})

test_that("metin değerli sonuç (değişken seçimi) yazdırılabilir", {
  set.seed(1)
  d <- data.frame(a = rnorm(40), b = rnorm(40)); d$y <- 1 + 2 * d$a + rnorm(40)
  expect_output(print(degisken_sec(y ~ a + b, d, yontem = "ileri")), "seçilen değişkenler = a")
})

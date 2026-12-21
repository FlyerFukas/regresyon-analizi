# inst/cli.R JSON köprüsü (Python projelerinden çağrı).
cli_calistir <- function(girdi) {
  betik <- system.file("cli.R", package = "regresyon")
  if (!nzchar(betik)) betik <- testthat::test_path("..", "..", "inst", "cli.R")
  f <- tempfile(fileext = ".json"); writeLines(enc2utf8(girdi), f, useBytes = TRUE)
  rs <- file.path(R.home("bin"), "Rscript")
  cikti <- suppressWarnings(system2(rs, c(shQuote(betik), shQuote(f)), stdout = TRUE, stderr = FALSE))
  list(json = jsonlite::fromJSON(paste(cikti, collapse = "\n")), durum = attr(cikti, "status"))
}

test_that("cli: veriyle regresyon_coz ve özetten kısmi F", {
  skip_on_cran()
  r <- cli_calistir('{"islem": "coklu_regresyon", "argumanlar": {"model": "verim ~ gubre", "veri": {"gubre": [100,200,300,400,500], "verim": [40,50,50,70,75]}}}')
  expect_equal(r$json$deger, 34.714, tolerance = 1e-4)
  expect_equal(r$json$ek$katsayilar$tahmin, c(30, 0.09))
  k <- cli_calistir('{"islem": "kismi_f_ozetten", "argumanlar": {"ss_indirgenmis": 66, "ss_tam": 20, "kisit_sayisi": 2, "n": 16, "p": 5}}')
  expect_equal(k$json$deger, 12.65, tolerance = 1e-9)
})

test_that("cli: izinsiz işlem hata JSON'u ve çıkış kodu 1", {
  skip_on_cran()
  r <- cli_calistir('{"islem": "system", "argumanlar": {}}')
  expect_match(r$json$hata, "islem")
  expect_equal(r$durum, 1)
})

test_that("cli: kitaptan lojistik regresyon (formul argümanı)", {
  skip_on_cran()
  r <- cli_calistir('{"islem": "lojistik_regresyon", "argumanlar": {"formul": "y ~ x", "veri": {"x": [1,2,3,4,5,6,7,8,9,10], "y": [0,0,0,1,0,1,0,1,1,1]}}}')
  g <- glm(y ~ x, binomial, data.frame(x = 1:10, y = c(0, 0, 0, 1, 0, 1, 0, 1, 1, 1)))
  expect_equal(r$json$ek$katsayilar$tahmin, unname(coef(g)), tolerance = 1e-6)
})

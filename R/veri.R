# kaynaktaki çözümlü örneklerin verileri.
# Öğretici, uydurma küçük tablolar; gerçek kişi / kurum verisi değil.

#' kaynaktaki örnek veriler
#'
#' @return Adlı liste.
#' \describe{
#'   \item{bugday}{gübre (kg/dönüm) - buğday verimi, n = 5.}
#'   \item{kutuphane}{yeni kitap sayısı - maliyet, n = 5.}
#'   \item{bebek_agirlik}{yaş (ay) - ağırlık; verilen σ² = 0,25 ve ŷ = 2,8 + 0,5x (veriyle tutarsız).}
#'   \item{test_puani}{25 gözlem; (X'X)^-1, X'y, y'y.}
#'   \item{verim_isi}{20 gözlem; ısı ve yağmur, (X'X)^-1, σ² = 9.}
#'   \item{ssres_tablosu}{16 gözlem, alt modellerin SSres değerleri.}
#'   \item{bebek_boy}{katsayılar ve standart hatalar, n = 20.}
#'   \item{tani}{n = 54, k = 5, σ = 2; dört gözlemin e, h, r değerleri.}
#'   \item{maas}{maaş, yönetim (0/1), eğitim (LM, ÜM, YM).}
#' }
#' @export
ornek_verileri <- function() {
  list(
    bugday = data.frame(gubre = c(100, 200, 300, 400, 500), verim = c(40, 50, 50, 70, 75)),
    kutuphane = data.frame(kitap = 2:6, maliyet = c(20, 27, 33, 38, 42)),
    bebek_agirlik = list(veri = data.frame(yas = c(6, 4, 2, 6, 2), agirlik = c(7.2, 7.2, 3.6, 5.7, 4.7)),
                         sigma2 = 0.25, b0 = 2.8, b1 = 0.5, x0 = 7, sav = 6),
    test_puani = list(XtX_ters = matrix(c(0.46, -0.01, 0.004,
                                          -0.01, 0.005, -0.001,
                                          0.004, -0.001, 0.0004), 3, byrow = TRUE),
                      Xty = c(100, 800, 2000), yty = 6288, n = 25, x0 = c(1, 50, 100)),
    verim_isi = list(XtX_ters = matrix(c(0.01, 0, 0,
                                         0, 0.0002, 0.001,
                                         0, 0.001, 0.0003), 3, byrow = TRUE),
                     beta = c(20.5, 1.8, 2.6), sigma2 = 9, n = 20, x0 = c(1, 10, 10)),
    ssres_tablosu = list(n = 16, sst = 200, ss_tam = 20, p_tam = 5,
                         ss = c("1" = 96, "2" = 130, "3" = 148, "4" = 166, "1,2" = 66, "1,3" = 48, "1,4" = 36,
                                "2,3" = 32, "2,4" = 42, "3,4" = 38, "1,2,3" = 60, "1,2,4" = 30, "1,3,4" = 35, "2,3,4" = 50)),
    bebek_boy = list(n = 20, p = 4, tahmin = c(DA = 5.25, AY = 0.095, C = 1), se = c(DA = 1.8, AY = 0.1, C = 0.3)),
    tani = list(n = 54, p = 6, ms_res = 4, e = c(0.6325, 1.7320, 9.0000, 10.295),
                h = c(0.9, 0.75, 0.25, 0.0185), r = c(1.0, 1.7320, 5.196, 5.196),
                not_D = c(1.5, 1.49, 1.50, 0.08)),
    maas = data.frame(maas = c(13876, 11608, 18701, 11283, 12767, 20872), yonetim = c(1, 0, 1, 0, 0, 1),
                      egitim = factor(c("LM", "UM", "UM", "YM", "UM", "YM"), levels = c("LM", "UM", "YM")))
  )
}

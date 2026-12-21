# Tek çağrıda tam regresyon çözümlemesi: bir sisteme eklenecek ana giriş noktası.

#' Regresyon modelini kur, sına, tanıla ve öner
#'
#' Sırasıyla: model ve tümel F (coklu_regresyon), her katsayının t testi, varsayımlar, artık / etki
#' tanıları, (en az iki açıklayıcı varsa) çoklu bağlantı ve bozulan varsayıma göre düzeltme önerisi
#' (Box-Cox, ridge).
#' @param model Formül (veri ile) ya da lm.
#' @param veri data.frame.
#' @param guven Güven düzeyi.
#' @param eksik "hata" ya da "dusur".
#' @param agirlik Ağırlıklı EKK ağırlıkları.
#' @param zaman_sirali Satır sırası zaman sırası mı?
#' @param kural Tanı eşikleri: "literatur" ya da "klasik".
#' @return sonuc_listesi: model, katsayi_<ad>..., tanilar, cok_baglanti (varsa), donusum (gerekirse).
#' @examples
#' d <- ornek_verileri()$bugday
#' regresyon_coz(verim ~ gubre, d)
#' @export
regresyon_coz <- function(model, veri = NULL, guven = 0.95, eksik = "hata", agirlik = NULL,
                          zaman_sirali = FALSE, kural = "literatur") {
  m <- model_al(model, veri, eksik, agirlik)
  ana <- coklu_regresyon(m, guven = guven, zaman_sirali = zaman_sirali)
  ana$ek$dusen <- attr(m, "dusen")
  sl <- list(model = ana)
  for (terim in ana$ek$katsayilar$terim) sl[[paste0("katsayi_", terim)]] <- katsayi_testi(m, terim, guven = guven)
  if (stats::df.residual(m) >= 2) sl$tanilar <- etki_tanilari(m, kural = kural)
  X <- stats::model.matrix(m)
  if (sum(colnames(X) != "(Intercept)") >= 2) sl$cok_baglanti <- cok_baglanti(m)
  bozuk <- vapply(ana$varsayimlar, function(v) if (isFALSE(v$saglandi)) v$ad else "", "")
  y <- stats::model.response(stats::model.frame(m))
  if (any(bozuk %in% c("Sabit varyans", "Normallik (artıklar)", "Doğrusallık (fonksiyon biçimi)")) && all(y > 0))
    sl$donusum <- donusum_oner(m, guven = guven)
  if ("Çoklu bağlantı yok" %in% bozuk) sl$ridge <- ridge_regresyon(m)
  do.call(sonuc_listesi, sl)
}

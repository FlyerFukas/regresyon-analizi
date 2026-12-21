# JSON köprüsü: Python ya da başka bir dilden regresyon paketinin fonksiyonlarını çağırır.
#
#   Rscript cli.R girdi.json        (ya da girdi standart girişten)
#
# Girdi: {"islem": "<fonksiyon adı>", "argumanlar": {...}}
# Çıktı: sonuc nesnesinin JSON'u (sonuc listesi ise ada göre sözlük).
# Hata: {"hata": "<mesaj>"} ve çıkış kodu 1.

IZINLI <- c("basit_regresyon", "ozetten_basit", "orijinden_regresyon", "korelasyon_testi",
            "coklu_regresyon", "regresyon_coz", "katsayi_testi", "kismi_f_testi", "kismi_f_ozetten",
            "tumel_f_ozetten", "aralik_kestirimi", "aralik_ozetten", "matris_ekk", "sigma2_araligi",
            "standart_katsayilar", "etki_tanilari", "tani_ozetten", "cok_baglanti", "ridge_regresyon",
            "tbr_regresyon", "donusum_oner", "polinom_sec", "degisken_sec",
            # kitaptan eklenenler
            "genel_dogrusal_hipotez", "es_zamanli_araliklar", "korelasyon_rho0_testi", "uyum_eksikligi_testi",
            "aykiri_testi", "anova_regresyon", "genel_ekk", "agirlik_kestir", "spline_regresyon", "dogrulama",
            "cochrane_orcutt", "saglam_regresyon", "bootstrap_regresyon", "lojistik_regresyon",
            "poisson_regresyon", "dogrusal_olmayan")

paketi_yukle <- function() {
  if (suppressWarnings(requireNamespace("regresyon", quietly = TRUE))) return(asNamespace("regresyon"))
  # Kurulmamış geliştirme kopyası: inst/../R altındaki dosyalar.
  betik <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  kok <- normalizePath(file.path(dirname(betik), ".."), mustWork = FALSE)
  ortam <- new.env()
  for (f in list.files(file.path(kok, "R"), "\\.R$", full.names = TRUE)) sys.source(f, ortam, keep.source = FALSE)
  ortam
}

yaz <- function(metin) {
  con <- stdout()
  writeLines(enc2utf8(as.character(metin)), con, useBytes = TRUE)
}

calistir <- function() {
  arg <- commandArgs(TRUE)
  metin <- if (length(arg) && arg[1] != "-") readLines(arg[1], encoding = "UTF-8", warn = FALSE) else readLines(file("stdin"), encoding = "UTF-8", warn = FALSE)
  girdi <- jsonlite::fromJSON(paste(metin, collapse = "\n"), simplifyVector = TRUE)
  if (is.null(girdi$islem) || !(girdi$islem %in% IZINLI))
    stop(sprintf("islem şunlardan biri olmalı: %s.", paste(IZINLI, collapse = ", ")), call. = FALSE)
  ns <- paketi_yukle()
  argumanlar <- as.list(girdi$argumanlar)
  # Formül metin olarak gelir ("y ~ x1 + x2"); veri JSON nesne dizisi ya da sütun sözlüğü olarak.
  for (ad in c("model", "tam", "indirgenmis", "formul")) if (is.character(argumanlar[[ad]])) argumanlar[[ad]] <- stats::as.formula(argumanlar[[ad]])
  if (!is.null(argumanlar$veri)) argumanlar$veri <- as.data.frame(argumanlar$veri, stringsAsFactors = TRUE)
  sonuc <- do.call(get(girdi$islem, envir = ns), argumanlar)
  cikti <- if (inherits(sonuc, "sonuc") || inherits(sonuc, "sonuc_listesi")) get("sonuc_json", envir = ns)(sonuc)
           else jsonlite::toJSON(sonuc, auto_unbox = TRUE, digits = NA, pretty = TRUE)
  yaz(cikti)
}

tryCatch(calistir(), error = function(e) {
  yaz(jsonlite::toJSON(list(hata = conditionMessage(e)), auto_unbox = TRUE))
  quit(status = 1)
})

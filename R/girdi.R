# Veri giriş noktaları ve eksik değer politikası.
# R'ın na.action / na.rm varsayılanına güvenilmez: lm her zaman na.fail ile çağrılır,
# eksik satırlar burada açıkça "hata" ya da "dusur" politikasıyla işlenir.

EKSIK_POLITIKALARI <- c("hata", "dusur", "cikar")

eksik_denetle <- function(eksik) {
  if (!(length(eksik) == 1 && eksik %in% EKSIK_POLITIKALARI))
    stop(sprintf("eksik şu değerlerden biri olmalı: %s.", paste(EKSIK_POLITIKALARI, collapse = ", ")), call. = FALSE)
}

dusurme_notu <- function(dusen) if (dusen > 0) sprintf(" (%d eksik gözlem çıkarıldı.)", dusen) else ""

#' İki sayısal vektörü eksik değer politikasıyla eşler
#'
#' @param x,y Aynı uzunlukta sayısal vektörler.
#' @param eksik "hata" (varsayılan) ya da "dusur" / "cikar".
#' @return list(x, y, dusen)
#' @export
vektor_hazirla <- function(x, y, eksik = "hata") {
  eksik_denetle(eksik)
  if (!is.numeric(x) || !is.numeric(y)) stop("x ve y sayısal olmalı.", call. = FALSE)
  if (length(x) != length(y)) stop("x ve y aynı uzunlukta olmalı.", call. = FALSE)
  maske <- !is.finite(x) | !is.finite(y)
  dusen <- sum(maske)
  if (dusen > 0 && eksik == "hata")
    stop(sprintf("%d gözlemde eksik değer var; eksik = \"dusur\" ile açıkça çıkarın.", dusen), call. = FALSE)
  list(x = as.numeric(x[!maske]), y = as.numeric(y[!maske]), dusen = dusen)
}

#' Formül ve veri çerçevesinden eksik politikalı model çerçevesi
#'
#' Yalnız formüldeki değişkenlere (ve ağırlığa) bakılır.
#' @param formul Model formülü.
#' @param veri data.frame.
#' @param eksik "hata" ya da "dusur".
#' @param agirlik NULL ya da sayısal ağırlık vektörü.
#' @return list(veri, agirlik, dusen)
#' @export
cerceve_hazirla <- function(formul, veri, eksik = "hata", agirlik = NULL) {
  eksik_denetle(eksik)
  if (!inherits(formul, "formula")) stop("formul bir R formülü olmalı (ör. y ~ x1 + x2).", call. = FALSE)
  if (!is.data.frame(veri)) stop("veri bir data.frame olmalı.", call. = FALSE)
  degiskenler <- all.vars(formul)
  if ("." %in% degiskenler) degiskenler <- names(veri)
  yok <- setdiff(degiskenler, names(veri))
  if (length(yok)) stop(sprintf("Veride olmayan değişken: %s.", paste(yok, collapse = ", ")), call. = FALSE)
  maske <- !stats::complete.cases(veri[, degiskenler, drop = FALSE])
  for (d in degiskenler) if (is.numeric(veri[[d]])) maske <- maske | !is.finite(veri[[d]])
  if (!is.null(agirlik)) {
    if (length(agirlik) != nrow(veri)) stop("agirlik veri ile aynı uzunlukta olmalı.", call. = FALSE)
    maske <- maske | !is.finite(agirlik)
  }
  dusen <- sum(maske)
  if (dusen > 0 && eksik == "hata")
    stop(sprintf("%d satırda eksik değer var; eksik = \"dusur\" ile açıkça çıkarın.", dusen), call. = FALSE)
  w <- if (is.null(agirlik)) NULL else agirlik[!maske]
  if (!is.null(w) && any(w <= 0)) stop("Ağırlıklar pozitif olmalı.", call. = FALSE)
  list(veri = veri[!maske, , drop = FALSE], agirlik = w, dusen = dusen)
}

# lm'i eksik politikasıyla uydurur; tam çoklu bağlantıda hangi sütunun bağımlı olduğunu söyler.
uydur <- function(formul, veri, eksik = "hata", agirlik = NULL) {
  h <- cerceve_hazirla(formul, veri, eksik, agirlik)
  v <- h$veri
  v$.w <- h$agirlik
  m <- if (is.null(h$agirlik)) stats::lm(formul, data = v, na.action = stats::na.fail)
       else stats::lm(formul, data = v, weights = .w, na.action = stats::na.fail)
  if (anyNA(stats::coef(m))) {
    eksikler <- names(stats::coef(m))[is.na(stats::coef(m))]
    stop(sprintf(paste0("Tam çoklu doğrusal bağlantı: %s diğer sütunların doğrusal birleşimi, X'X tekil ve ",
                        "(X'X)^-1 hesaplanamaz. Bu değişkeni çıkarın ya da kukla kodlamada bir kılavuz kategori bırakın."),
                 paste(eksikler, collapse = ", ")), call. = FALSE)
  }
  if (stats::df.residual(m) < 1) stop("Artık serbestlik derecesi 0: gözlem sayısı parametre sayısından fazla olmalı (n > p).", call. = FALSE)
  attr(m, "dusen") <- h$dusen
  m
}

# Model girdisi: lm nesnesi ya da formül + veri.
model_al <- function(model, veri = NULL, eksik = "hata", agirlik = NULL) {
  if (inherits(model, "lm") && !inherits(model, "glm")) {
    if (anyNA(stats::coef(model))) stop("Modelde tahmin edilemeyen (NA) katsayı var: tam çoklu doğrusal bağlantı.", call. = FALSE)
    if (is.null(attr(model, "dusen"))) attr(model, "dusen") <- 0L
    return(model)
  }
  if (inherits(model, "formula")) {
    if (is.null(veri)) stop("Formül verildiğinde veri de verilmeli.", call. = FALSE)
    return(uydur(model, veri, eksik, agirlik))
  }
  stop("model bir lm nesnesi ya da formül olmalı.", call. = FALSE)
}

guven_denetle <- function(guven) {
  if (!(is.numeric(guven) && length(guven) == 1 && guven > 0 && guven < 1))
    stop("guven (0, 1) aralığında tek bir sayı olmalı (ör. 0.95).", call. = FALSE)
}

yuzde <- function(g) sprintf("%%%g", 100 * g)

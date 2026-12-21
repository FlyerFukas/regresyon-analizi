# Basit doğrusal regresyon (Montgomery bölüm 2).
# Hesap klasik toplamlarıyla yapılır (Sxx, Sxy, Syy); testlerde lm ile birebir karşılaştırılır.

f2_yorumu <- function(f2) {
  if (f2 < 0.02) "önemsiz" else if (f2 < 0.15) "küçük" else if (f2 < 0.35) "orta" else "büyük"
}

r_yorumu <- function(r) {
  a <- abs(r)
  if (a < 0.1) "önemsiz" else if (a < 0.3) "zayıf" else if (a < 0.5) "orta" else "güçlü"
}

p_metni <- function(p) if (p < 0.001) "p < 0,001" else sprintf("p = %.4f", p)

# Toplamlardan bütün basit regresyon büyüklükleri. 
basit_hesap <- function(n, xbar, ybar, Sxx, Sxy, Syy, guven) {
  if (n < 3) stop("Basit regresyonda en az 3 gözlem gerekir (artık sd = n - 2 ≥ 1).", call. = FALSE)
  if (Sxx <= 0) stop("Sxx = 0: x'in tüm değerleri eşit, eğim tanımsız.", call. = FALSE)
  b1 <- Sxy / Sxx
  b0 <- ybar - b1 * xbar
  SSR <- b1 * Sxy
  SSres <- max(Syy - SSR, 0)
  df <- n - 2
  MSres <- SSres / df
  se1 <- sqrt(MSres / Sxx)
  se0 <- sqrt(MSres * (1 / n + xbar^2 / Sxx))
  tk <- stats::qt(1 - (1 - guven) / 2, df)
  t1 <- b1 / se1
  t0 <- b0 / se0
  Fh <- SSR / MSres
  R2 <- if (Syy > 0) SSR / Syy else NA_real_
  list(n = n, xbar = xbar, ybar = ybar, Sxx = Sxx, Sxy = Sxy, Syy = Syy, b0 = b0, b1 = b1,
       SSR = SSR, SSres = SSres, SST = Syy, df = df, MSres = MSres, sigma = sqrt(MSres),
       se0 = se0, se1 = se1, t_kritik = tk, t0 = t0, t1 = t1,
       p0 = 2 * stats::pt(-abs(t0), df), p1 = 2 * stats::pt(-abs(t1), df),
       F = Fh, pF = stats::pf(Fh, 1, df, lower.tail = FALSE), F_kritik = stats::qf(guven, 1, df),
       R2 = R2, R2_duz = 1 - (SSres / df) / (Syy / (n - 1)), r = sign(b1) * sqrt(max(R2, 0)),
       b0_ga = b0 + c(-1, 1) * tk * se0, b1_ga = b1 + c(-1, 1) * tk * se1,
       sigma2_ga = c(df * MSres / stats::qchisq(1 - (1 - guven) / 2, df), df * MSres / stats::qchisq((1 - guven) / 2, df)))
}

anova_tablosu <- function(SSR, SSres, df_R, df_res) {
  data.frame(kaynak = c("Regresyon", "Artık", "Toplam"), SS = c(SSR, SSres, SSR + SSres),
             sd = c(df_R, df_res, df_R + df_res), MS = c(SSR / df_R, SSres / df_res, NA),
             F = c((SSR / df_R) / (SSres / df_res), NA, NA), stringsAsFactors = FALSE)
}

basit_sonuc <- function(h, guven, varsayimlar, ek_ek, x_ad = "x", y_ad = "y", dusen = 0) {
  f2 <- h$R2 / (1 - h$R2)
  anlamli <- h$p1 < 1 - guven
  yorum <- sprintf(paste0("Kestirilen doğru ŷ = %.4g %s %.4g·%s: %s bir birim artınca %s ortalama %.4g birim %s. ",
                          "Eğim %s düzeyinde %s (t = %.3f, %s; F = t² = %.3f). ",
                          "R² = %.3f: %s'deki değişimin %%%.1f'i %s ile açıklanıyor (Cohen f² = %.3f, %s etki). ",
                          "Bu yöntemle kurulan aralıkların %s'i gerçek eğimi kapsar: [%.4g, %.4g].%s"),
                   h$b0, if (h$b1 < 0) "-" else "+", abs(h$b1), x_ad, x_ad, y_ad, abs(h$b1),
                   if (h$b1 < 0) "azalır" else "artar", yuzde(guven),
                   if (anlamli) "anlamlı, doğrusal ilişki var" else "anlamsız, doğrusal ilişki gösterilemedi",
                   h$t1, p_metni(h$p1), h$F, h$R2, y_ad, 100 * h$R2, x_ad, f2, f2_yorumu(f2),
                   yuzde(guven), h$b1_ga[1], h$b1_ga[2], dusurme_notu(dusen))
  ek <- c(list(kesen = h$b0, se_kesen = h$se0, t_kesen = h$t0, p_kesen = h$p0, kesen_ga = h$b0_ga,
               Sxx = h$Sxx, Sxy = h$Sxy, Syy = h$Syy, SSR = h$SSR, SSres = h$SSres, SST = h$SST,
               MSres = h$MSres, sigma = h$sigma, df = h$df, t_kritik = h$t_kritik, F = h$F, p_F = h$pF,
               F_kritik = h$F_kritik, R2 = h$R2, R2_duzeltilmis = h$R2_duz, r = h$r, sigma2_ga = h$sigma2_ga,
               n = h$n, xbar = h$xbar, ybar = h$ybar, dusen = dusen,
               anova = anova_tablosu(h$SSR, h$SSres, 1, h$df)), ek_ek)
  sonuc(yontem = "Basit doğrusal regresyon (EKK)", deger = h$b1, se = h$se1, guven_araligi = h$b1_ga,
        guven_duzeyi = guven, p = h$p1, istatistik_adi = "eğim (β̂1)",
        etki = list(ad = "Cohen f²", deger = f2, yorum = f2_yorumu(f2)),
        varsayimlar = varsayimlar, yorum = yorum, ek = ek)
}

#' Basit doğrusal regresyon
#'
#' EKK kestirimi, eğim ve kesen t testleri, ANOVA F testi, β0 / β1 / σ² güven aralıkları,
#' R², korelasyon ve varsayım denetimleri. Klasik toplam formülleriyle hesaplanır.
#'
#' @param x Bağımsız değişken (sayısal vektör).
#' @param y Bağımlı değişken.
#' @param guven Güven düzeyi (varsayılan 0.95).
#' @param eksik "hata" ya da "dusur".
#' @param zaman_sirali Gözlem sırası zaman sırasıysa TRUE (Durbin-Watson kararı için).
#' @return sonuc (deger = eğim); `ek` içinde kesen, ANOVA tablosu, R², σ² aralığı, lm modeli.
#' @examples
#' d <- ornek_verileri()$bugday
#' basit_regresyon(d$gubre, d$verim)
#' @export
basit_regresyon <- function(x, y, guven = 0.95, eksik = "hata", zaman_sirali = FALSE) {
  guven_denetle(guven)
  v <- vektor_hazirla(x, y, eksik)
  x <- v$x; y <- v$y
  n <- length(x)
  h <- basit_hesap(n, mean(x), mean(y), sum((x - mean(x))^2), sum((x - mean(x)) * (y - mean(y))),
                   sum((y - mean(y))^2), guven)
  m <- stats::lm(y ~ x, na.action = stats::na.fail)
  vs <- varsayim_denetle(m, zaman_sirali = zaman_sirali)
  basit_sonuc(h, guven, vs, list(model = m), dusen = v$dusen)
}

#' Özet istatistiklerden basit doğrusal regresyon
#'
#' ek örnek sorularındaki gibi yalnız toplamlar verildiğinde. Ham veri olmadığı için varsayımlar
#' denetlenemez (NA).
#' @param n Gözlem sayısı.
#' @param xbar,ybar Ortalamalar.
#' @param Sxx,Sxy,Syy Düzeltilmiş kareler / çarpımlar toplamları.
#' @param guven Güven düzeyi.
#' @export
ozetten_basit <- function(n, xbar, ybar, Sxx, Sxy, Syy, guven = 0.95) {
  guven_denetle(guven)
  h <- basit_hesap(n, xbar, ybar, Sxx, Sxy, Syy, guven)
  vs <- list(varsayim("Hata varsayımları", NA, "Yalnız özet istatistik verildi; artıklar olmadan denetlenemez.",
                      "Ham veriyle basit_regresyon() çağırın."))
  basit_sonuc(h, guven, vs, list())
}

#' Eğim ya da kesen için H0: β = b testi
#'
#' d (H0: β1 = 4).
#' @param s basit_regresyon / ozetten_basit sonucu.
#' @param deger H0 değeri.
#' @param parametre "egim" ya da "kesen".
#' @param yon "iki_yonlu", "buyuk" (H1: β > b) ya da "kucuk".
#' @export
basit_parametre_testi <- function(s, deger = 0, parametre = "egim", yon = "iki_yonlu") {
  if (!parametre %in% c("egim", "kesen")) stop("parametre \"egim\" ya da \"kesen\" olmalı.", call. = FALSE)
  if (!yon %in% c("iki_yonlu", "buyuk", "kucuk")) stop("yon iki_yonlu / buyuk / kucuk olmalı.", call. = FALSE)
  b <- if (parametre == "egim") s$deger else s$ek$kesen
  se <- if (parametre == "egim") s$se else s$ek$se_kesen
  df <- s$ek$df
  t <- (b - deger) / se
  p <- switch(yon, iki_yonlu = 2 * stats::pt(-abs(t), df), buyuk = stats::pt(t, df, lower.tail = FALSE),
              kucuk = stats::pt(t, df))
  alfa <- 1 - s$guven_duzeyi
  ad <- if (parametre == "egim") "β1" else "β0"
  yorum <- sprintf("H0: %s = %g. t = %.3f (sd = %d), %s; %s düzeyinde %s. Kestirim %.4g, H0 değerinden %.4g birim %s.",
                   ad, deger, t, df, p_metni(p), yuzde(alfa),
                   if (p < alfa) "H0 reddedilir" else "H0 reddedilemez", b, abs(b - deger),
                   if (b >= deger) "yukarıda" else "aşağıda")
  sonuc(yontem = sprintf("Basit regresyonda %s = %g t testi", ad, deger), deger = t, se = se, p = p,
        istatistik_adi = "t", varsayimlar = s$varsayimlar, yorum = yorum,
        ek = list(kestirim = b, h0 = deger, df = df, yon = yon,
                  t_kritik = if (yon == "iki_yonlu") stats::qt(1 - alfa / 2, df) else stats::qt(1 - alfa, df)))
}

#' Basit regresyonda ortalama yanıt ya da önkestirim aralığı
#'
#' uyum kestirimi $\hat y_0 \pm t\sqrt{MS_{res}(1/n + (x_0-\bar x)^2/S_{xx})}$;
#' önkestirim (yeni tek gözlem) aynı + 1.
#' @param s basit_regresyon / ozetten_basit sonucu.
#' @param x0 Yeni x değer(ler)i.
#' @param tur "ortalama" ya da "onkestirim".
#' @export
basit_aralik <- function(s, x0, tur = "ortalama") {
  if (!tur %in% c("ortalama", "onkestirim")) stop("tur \"ortalama\" ya da \"onkestirim\" olmalı.", call. = FALSE)
  e <- s$ek
  yhat <- e$kesen + s$deger * x0
  ek1 <- if (tur == "onkestirim") 1 else 0
  se <- sqrt(e$MSres * (ek1 + 1 / e$n + (x0 - e$xbar)^2 / e$Sxx))
  tk <- stats::qt(1 - (1 - s$guven_duzeyi) / 2, e$df)
  alt <- yhat - tk * se; ust <- yhat + tk * se
  disarida <- !is.null(s$ek$model) && any(x0 < min(s$ek$model$model$x) | x0 > max(s$ek$model$model$x))
  ne <- if (tur == "ortalama") "x0'daki ortalama yanıtı E(y|x0)" else "x0'da gözlenecek tek bir yeni y değerini"
  yorum <- sprintf("x0 = %s için ŷ0 = %s. Bu yöntemle kurulan aralıkların %s'i %s kapsar: %s.%s",
                   paste(signif(x0, 6), collapse = ", "), paste(signif(yhat, 6), collapse = ", "),
                   yuzde(s$guven_duzeyi), ne,
                   paste(sprintf("[%.4g, %.4g]", alt, ust), collapse = ", "),
                   if (disarida) " UYARI: x0 veri aralığının dışında (dışdeğerleme); aralık modelin orada da doğru olduğunu varsayar." else "")
  sonuc(yontem = if (tur == "ortalama") "Ortalama yanıt (uyum kestirimi) güven aralığı" else "Önkestirim (kestirim) aralığı",
        deger = yhat, se = se, guven_araligi = if (length(x0) == 1) c(alt, ust) else NULL,
        guven_duzeyi = s$guven_duzeyi, istatistik_adi = "ŷ0", varsayimlar = s$varsayimlar, yorum = yorum,
        ek = list(x0 = x0, alt = alt, ust = ust, t_kritik = tk, df = e$df, disdegerleme = disarida))
}

#' Orijinden geçen regresyon (Montgomery 2.10)
#'
#' $\hat\beta_1 = \sum xy / \sum x^2$, $MS_{res}$ (n - 1), $R_0^2 = \sum\hat y^2/\sum y^2$.
#' Kesenli modelle kıyas $MS_{res}$ ile yapılır (R² kıyaslanamaz).
#' @inheritParams basit_regresyon
#' @export
orijinden_regresyon <- function(x, y, guven = 0.95, eksik = "hata") {
  guven_denetle(guven)
  v <- vektor_hazirla(x, y, eksik)
  x <- v$x; y <- v$y; n <- length(x)
  if (n < 2) stop("En az 2 gözlem gerekir.", call. = FALSE)
  Sxx0 <- sum(x^2)
  if (Sxx0 == 0) stop("Tüm x sıfır.", call. = FALSE)
  b1 <- sum(x * y) / Sxx0
  SSres <- sum(y^2) - b1 * sum(x * y)
  df <- n - 1
  MSres <- SSres / df
  se <- sqrt(MSres / Sxx0)
  tk <- stats::qt(1 - (1 - guven) / 2, df)
  t <- b1 / se
  p <- 2 * stats::pt(-abs(t), df)
  R02 <- sum((b1 * x)^2) / sum(y^2)
  kesenli <- if (n >= 3 && stats::var(x) > 0) basit_hesap(n, mean(x), mean(y), sum((x - mean(x))^2),
                                                         sum((x - mean(x)) * (y - mean(y))), sum((y - mean(y))^2), guven) else NULL
  tercih <- if (is.null(kesenli)) NA_character_ else if (MSres <= kesenli$MSres) "orijinden geçen" else "kesenli"
  yorum <- sprintf(paste0("ŷ = %.4g·x (kesen yok). Eğim t = %.3f, %s. R0² = %.3f düzeltilmemiş kareler toplamıyla ",
                          "hesaplanır, kesenli modelin R²'siyle kıyaslanmaz. %s"),
                   b1, t, p_metni(p), R02,
                   if (is.na(tercih)) "" else sprintf("MSres kıyası: orijinden %.4g, kesenli %.4g → %s model tercih edilir; kesenin anlamlılığı da ayrıca sınanmalı (t = %.3f, %s).",
                                                   MSres, kesenli$MSres, tercih, kesenli$t0, p_metni(kesenli$p0)))
  sonuc(yontem = "Orijinden geçen regresyon", deger = b1, se = se, guven_araligi = b1 + c(-1, 1) * tk * se,
        guven_duzeyi = guven, p = p, istatistik_adi = "eğim (β̂1)",
        varsayimlar = list(varsayim("Model orijinden geçer", NA,
                                    "x = 0'da E(y) = 0 kuramsal bir bilgi olmalı; veriyle değil konu bilgisiyle gerekçelendirilir.")),
        yorum = yorum,
        ek = list(SSres = SSres, MSres = MSres, df = df, R0_kare = R02, t_kritik = tk, n = n, Sxx0 = Sxx0,
                  Sxy0 = sum(x * y), MSres_kesenli = if (is.null(kesenli)) NA else kesenli$MSres, tercih = tercih,
                  dusen = v$dusen))
}

#' Orijinden geçen modelde önkestirim aralığı
#' @param s orijinden_regresyon sonucu.
#' @param x0 Yeni x.
#' @param tur "ortalama" ya da "onkestirim".
#' @export
orijinden_aralik <- function(s, x0, tur = "onkestirim") {
  e <- s$ek
  yhat <- s$deger * x0
  se <- sqrt(e$MSres * ((tur == "onkestirim") + x0^2 / e$Sxx0))
  alt <- yhat - e$t_kritik * se; ust <- yhat + e$t_kritik * se
  sonuc(yontem = "Orijinden geçen modelde aralık", deger = yhat, se = se,
        guven_araligi = if (length(x0) == 1) c(alt, ust) else NULL, guven_duzeyi = s$guven_duzeyi, istatistik_adi = "ŷ0",
        yorum = sprintf("x0 = %s için ŷ0 = %s; %s aralık %s.", paste(x0, collapse = ", "), paste(signif(yhat, 6), collapse = ", "),
                        yuzde(s$guven_duzeyi), paste(sprintf("[%.4g, %.4g]", alt, ust), collapse = ", ")),
        ek = list(alt = alt, ust = ust))
}

#' Korelasyon katsayısı ve H0: ρ = 0 testi
#'
#' $t = r\sqrt{n-2}/\sqrt{1-r^2}$; güven aralığı Fisher z dönüşümüyle (ek yöntem).
#' @inheritParams basit_regresyon
#' @export
korelasyon_testi <- function(x, y, guven = 0.95, eksik = "hata") {
  guven_denetle(guven)
  v <- vektor_hazirla(x, y, eksik)
  x <- v$x; y <- v$y; n <- length(x)
  if (n < 3) stop("En az 3 gözlem gerekir.", call. = FALSE)
  Sxx <- sum((x - mean(x))^2); Syy <- sum((y - mean(y))^2)
  if (Sxx == 0 || Syy == 0) stop("Değişkenlerden biri sabit; korelasyon tanımsız.", call. = FALSE)
  r <- sum((x - mean(x)) * (y - mean(y))) / sqrt(Sxx * Syy)
  t <- r * sqrt(n - 2) / sqrt(1 - r^2)
  p <- 2 * stats::pt(-abs(t), n - 2)
  ga <- if (n > 3) tanh(atanh(r) + c(-1, 1) * stats::qnorm(1 - (1 - guven) / 2) / sqrt(n - 3)) else NULL
  vs <- list(normallik(x, ad = "x normalliği"), normallik(y, ad = "y normalliği"))
  yorum <- sprintf("r = %.4f (%s, %s yönlü). H0: ρ = 0 için t = %.3f (sd = %d), %s → %s. r² = %.3f = basit regresyonun R²'si.%s",
                   r, r_yorumu(r), if (r >= 0) "aynı" else "ters", t, n - 2, p_metni(p),
                   if (p < 1 - guven) "doğrusal ilişki anlamlı" else "doğrusal ilişki gösterilemedi", r^2,
                   dusurme_notu(v$dusen))
  sonuc(yontem = "Pearson korelasyonu, H0: ρ = 0", deger = r, guven_araligi = ga, guven_duzeyi = guven, p = p,
        istatistik_adi = "r", etki = list(ad = "r", deger = r, yorum = r_yorumu(r)), varsayimlar = vs, yorum = yorum,
        ek = list(t = t, df = n - 2, n = n, r_kare = r^2, dusen = v$dusen))
}

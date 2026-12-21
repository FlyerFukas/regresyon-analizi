# Çoklu doğrusal regresyon (Montgomery bölüm 3).
# Matris EKK: β̂ = (X'X)^-1 X'y, V(β̂) = σ²(X'X)^-1, SSres = y'y - β̂'X'y, MSres = SSres/(n - p).

katsayi_tablosu <- function(m, guven) {
  X <- stats::model.matrix(m)
  w <- stats::weights(m)
  sw <- if (is.null(w)) rep(1, nrow(X)) else sqrt(w)
  Xw <- X * sw
  C <- solve(crossprod(Xw))
  df <- stats::df.residual(m)
  e <- stats::residuals(m) * sw
  MSres <- sum(e^2) / df
  b <- stats::coef(m)
  se <- sqrt(MSres * diag(C))
  t <- b / se
  tk <- stats::qt(1 - (1 - guven) / 2, df)
  y <- stats::model.response(stats::model.frame(m))
  sy <- stats::sd(y)
  sx <- apply(X, 2, stats::sd)
  std <- ifelse(sx > 0, b * sx / sy, NA_real_)
  data.frame(terim = names(b), tahmin = unname(b), se = unname(se), t = unname(t),
             p = unname(2 * stats::pt(-abs(t), df)), alt = unname(b - tk * se), ust = unname(b + tk * se),
             standart = unname(std), C_jj = unname(diag(C)), stringsAsFactors = FALSE)
}

ss_hesap <- function(m) {
  w <- stats::weights(m)
  sw <- if (is.null(w)) 1 else sqrt(w)
  y <- stats::model.response(stats::model.frame(m))
  e <- stats::residuals(m) * sw
  kesenli <- attr(stats::terms(m), "intercept") == 1
  SSres <- sum(e^2)
  SST <- if (kesenli) {
    if (is.null(w)) sum((y - mean(y))^2) else sum(w * (y - stats::weighted.mean(y, w))^2)
  } else sum((y * sw)^2)
  list(SSres = SSres, SST = SST, SSR = SST - SSres, kesenli = kesenli)
}

#' Çoklu doğrusal regresyon: tümel F testi ve katsayı tablosu
#'
#' @param model Formül (veri ile) ya da lm nesnesi.
#' @param veri data.frame.
#' @param guven Güven düzeyi.
#' @param eksik "hata" ya da "dusur".
#' @param agirlik Ağırlıklı EKK için ağırlıklar; NULL ise sıradan EKK.
#' @param zaman_sirali Durbin-Watson kararı için.
#' @return sonuc: deger = tümel F; `ek$katsayilar` (tahmin, se, t, p, GA, standartlaştırılmış), R², düzeltilmiş R², ANOVA, model.
#' @examples
#' d <- ornek_verileri()$maas
#' coklu_regresyon(maas ~ yonetim + egitim, d)
#' @export
coklu_regresyon <- function(model, veri = NULL, guven = 0.95, eksik = "hata", agirlik = NULL, zaman_sirali = FALSE) {
  guven_denetle(guven)
  m <- model_al(model, veri, eksik, agirlik)
  ss <- ss_hesap(m)
  p <- length(stats::coef(m)); n <- stats::nobs(m)
  df_R <- if (ss$kesenli) p - 1 else p
  df_res <- n - p
  kt <- katsayi_tablosu(m, guven)
  MSres <- ss$SSres / df_res
  if (df_R < 1) stop("Modelde açıklayıcı yok; tümel F tanımsız.", call. = FALSE)
  Fh <- (ss$SSR / df_R) / MSres
  pF <- stats::pf(Fh, df_R, df_res, lower.tail = FALSE)
  R2 <- ss$SSR / ss$SST
  R2d <- 1 - (ss$SSres / df_res) / (ss$SST / (if (ss$kesenli) n - 1 else n))
  f2 <- R2 / (1 - R2)
  vs <- varsayim_denetle(m, 1 - guven, zaman_sirali)
  terimler <- kt[kt$terim != "(Intercept)", ]
  anlamli <- terimler$terim[terimler$p < 1 - guven]
  ilk <- if (nrow(terimler)) terimler[which.max(abs(terimler$t)), ] else NULL
  yorum <- sprintf(paste0("Tümel F = %.3f (%d, %d), %s: %s. R² = %.3f, düzeltilmiş R² = %.3f, Cohen f² = %.3f (%s etki). ",
                          "Tek tek anlamlı terimler (%s): %s.%s%s"),
                   Fh, df_R, df_res, p_metni(pF),
                   if (pF < 1 - guven) "en az bir katsayı sıfırdan farklı, model anlamlı" else "modelin açıklayıcılarından hiçbirinin etkisi gösterilemedi (tümel F anlamsızken tek tek t testlerine dayanarak karar vermeyin)",
                   R2, R2d, f2, f2_yorumu(f2), yuzde(1 - guven),
                   if (length(anlamli)) paste(anlamli, collapse = ", ") else "yok",
                   if (!is.null(ilk)) sprintf(" En güçlü terim %s: diğerleri sabitken bir birim artışı y'yi ortalama %.4g birim değiştirir (standartlaştırılmış %.3f).",
                                              ilk$terim, ilk$tahmin, ilk$standart) else "",
                   dusurme_notu(attr(m, "dusen")))
  if (!ss$kesenli) yorum <- paste(yorum, "Kesensiz model: R² düzeltilmemiş kareler toplamıyla (R0²) hesaplandı, kesenli modelle kıyaslamayın; MSres'e bakın.")
  sonuc(yontem = if (is.null(agirlik)) "Çoklu doğrusal regresyon (EKK), tümel F testi" else "Ağırlıklı EKK (AEKK), tümel F testi",
        deger = Fh, p = pF, istatistik_adi = "F",
        etki = list(ad = "Cohen f²", deger = f2, yorum = f2_yorumu(f2)), varsayimlar = vs, yorum = yorum,
        ek = list(katsayilar = kt, R2 = R2, R2_duzeltilmis = R2d, SSR = ss$SSR, SSres = ss$SSres, SST = ss$SST,
                  MSres = MSres, sigma = sqrt(MSres), df_R = df_R, df_res = df_res, n = n, p = p,
                  F_kritik = stats::qf(guven, df_R, df_res), anova = anova_tablosu(ss$SSR, ss$SSres, df_R, df_res),
                  dusen = attr(m, "dusen"), model = m))
}

#' Tek katsayı testi: H0: βj = b
#'
#' $t = (\hat\beta_j - b)/\sqrt{\hat\sigma^2 C_{jj}}$, sd = n - p.
#' @param model lm ya da formül.
#' @param terim Katsayının adı (ör. "x1", "(Intercept)").
#' @param deger H0 değeri.
#' @param veri Formül verildiyse veri.
#' @param guven Güven düzeyi.
#' @export
katsayi_testi <- function(model, terim, deger = 0, veri = NULL, guven = 0.95) {
  guven_denetle(guven)
  m <- model_al(model, veri)
  kt <- katsayi_tablosu(m, guven)
  if (!terim %in% kt$terim) stop(sprintf("Modelde %s terimi yok. Terimler: %s.", terim, paste(kt$terim, collapse = ", ")), call. = FALSE)
  s <- kt[kt$terim == terim, ]
  df <- stats::df.residual(m)
  t <- (s$tahmin - deger) / s$se
  p <- 2 * stats::pt(-abs(t), df)
  kismi_r2 <- t^2 / (t^2 + df)
  yorum <- sprintf(paste0("H0: β(%s) = %g. Kestirim %.4g (se %.4g), t = %.3f (sd = %d), %s → %s. ",
                          "Diğer açıklayıcılar sabitken %s bir birim artınca y ortalama %.4g birim değişir; ",
                          "kısmi R² = %.3f (bu terimin, diğerlerinin açıklayamadığı değişimden payı)."),
                   terim, deger, s$tahmin, s$se, t, df, p_metni(p),
                   if (p < 1 - guven) "H0 reddedilir" else "H0 reddedilemez", terim, s$tahmin, kismi_r2)
  sonuc(yontem = sprintf("Katsayı t testi: β(%s) = %g", terim, deger), deger = t, se = s$se,
        guven_araligi = c(s$alt, s$ust), guven_duzeyi = guven, p = p, istatistik_adi = "t",
        etki = list(ad = "kısmi R²", deger = kismi_r2, yorum = f2_yorumu(kismi_r2 / (1 - kismi_r2))),
        yorum = yorum, ek = list(kestirim = s$tahmin, h0 = deger, df = df, t_kritik = stats::qt(1 - (1 - guven) / 2, df)))
}

ic_ice_mi <- function(kucuk, buyuk) {
  Xk <- stats::model.matrix(kucuk); Xb <- stats::model.matrix(buyuk)
  if (nrow(Xk) != nrow(Xb)) return(FALSE)
  yk <- stats::model.response(stats::model.frame(kucuk)); yb <- stats::model.response(stats::model.frame(buyuk))
  if (!isTRUE(all.equal(unname(yk), unname(yb)))) return(FALSE)
  r <- stats::lm.fit(Xb, Xk)$residuals
  all(abs(r) <= 1e-8 * max(1, abs(Xk)))
}

#' Kısmi F testi: indirgenmiş modele karşı tam model
#'
#' $F = [(SS_{res}(ind) - SS_{res}(tam))/q]/[SS_{res}(tam)/(n-p)]$. R'ın `anova(indirgenmis, tam)`
#' sonucunu sarar; önce iç içeliği denetler (Doğrusal Modeller deposundaki `model_karsilastir`'ın karşılığı,
#').
#' @param tam,indirgenmis lm nesneleri ya da formüller (aynı veri).
#' @param veri Formül verildiyse veri.
#' @param guven Güven düzeyi.
#' @param eksik "hata" ya da "dusur" (iki model aynı satırlarla uydurulur).
#' @export
kismi_f_testi <- function(tam, indirgenmis, veri = NULL, guven = 0.95, eksik = "hata") {
  guven_denetle(guven)
  if (inherits(tam, "formula") && inherits(indirgenmis, "formula")) {
    birlesik <- stats::as.formula(paste(deparse(tam[[2]]), "~", paste(unique(c(all.vars(tam[[3]]), all.vars(indirgenmis[[3]]))), collapse = "+")))
    h <- cerceve_hazirla(birlesik, veri, eksik)
    veri <- h$veri
    tam <- uydur(tam, veri); indirgenmis <- uydur(indirgenmis, veri)
    attr(tam, "dusen") <- h$dusen
  } else {
    tam <- model_al(tam); indirgenmis <- model_al(indirgenmis)
  }
  if (!ic_ice_mi(indirgenmis, tam)) stop("İndirgenmiş model tam modelin içinde değil (aynı y ve tam modelin sütun uzayında olmalı).", call. = FALSE)
  a <- stats::anova(indirgenmis, tam)
  q <- a$Df[2]; df2 <- a$Res.Df[2]
  if (is.na(q) || q < 1) stop("İki model aynı: kısıt sayısı 0.", call. = FALSE)
  ss_ind <- a$RSS[1]; ss_tam <- a$RSS[2]
  Fh <- a$F[2]; p <- a$`Pr(>F)`[2]
  f2 <- (ss_ind - ss_tam) / ss_tam
  atilan <- setdiff(names(stats::coef(tam)), names(stats::coef(indirgenmis)))
  yorum <- sprintf(paste0("H0: %s katsayıları birlikte 0 (kısıt sayısı %d). F = %.3f (%d, %d), %s → %s. ",
                          "Bu terimler artık kareler toplamını %.4g'ten %.4g'e indiriyor (kısmi R² = %.3f, kısmi f² = %.3f, %s etki).%s"),
                   if (length(atilan)) paste(atilan, collapse = ", ") else "atılan", q, Fh, q, df2, p_metni(p),
                   if (p < 1 - guven) "en az biri sıfırdan farklı, terimler modelde kalmalı" else "terimler birlikte atılabilir, indirgenmiş model yeterli",
                   ss_ind, ss_tam, (ss_ind - ss_tam) / ss_ind, f2, f2_yorumu(f2), dusurme_notu(if (is.null(attr(tam, "dusen"))) 0 else attr(tam, "dusen")))
  sonuc(yontem = "Kısmi F testi (indirgenmiş - tam model)", deger = Fh, p = p, istatistik_adi = "F",
        etki = list(ad = "kısmi f²", deger = f2, yorum = f2_yorumu(f2)), varsayimlar = varsayim_denetle(tam, 1 - guven),
        yorum = yorum,
        ek = list(SSres_indirgenmis = ss_ind, SSres_tam = ss_tam, kisit_sayisi = q, df_res = df2,
                  F_kritik = stats::qf(guven, q, df2), atilan_terimler = atilan, tam = tam, indirgenmis = indirgenmis))
}

#' Kısmi F testi yalnız SSres özetlerinden (tipi soru)
#'
#' @param ss_indirgenmis,ss_tam Artık kareler toplamları.
#' @param kisit_sayisi Sıfıra eşitlenen parametre sayısı.
#' @param n Gözlem sayısı.
#' @param p Tam modeldeki parametre sayısı (kesen dahil).
#' @param guven Güven düzeyi.
#' @export
kismi_f_ozetten <- function(ss_indirgenmis, ss_tam, kisit_sayisi, n, p, guven = 0.95) {
  guven_denetle(guven)
  if (ss_indirgenmis < ss_tam) stop("İndirgenmiş modelin SSres'i tam modelinkinden küçük olamaz (iç içe modellerde değişken eklemek SSres'i artırmaz).", call. = FALSE)
  df2 <- n - p
  if (df2 < 1 || kisit_sayisi < 1) stop("n - p ve kısıt sayısı en az 1 olmalı.", call. = FALSE)
  Fh <- ((ss_indirgenmis - ss_tam) / kisit_sayisi) / (ss_tam / df2)
  pv <- stats::pf(Fh, kisit_sayisi, df2, lower.tail = FALSE)
  Fk <- stats::qf(guven, kisit_sayisi, df2)
  f2 <- (ss_indirgenmis - ss_tam) / ss_tam
  sonuc(yontem = "Kısmi F testi (özetten)", deger = Fh, p = pv, istatistik_adi = "F",
        etki = list(ad = "kısmi f²", deger = f2, yorum = f2_yorumu(f2)),
        varsayimlar = list(varsayim("Hata varsayımları", NA, "Yalnız SS özetleri verildi; denetlenemez.")),
        yorum = sprintf("F = [(%.4g - %.4g)/%d] / [%.4g/%d] = %.3f; F(%g; %d, %d) = %.3f → %s (%s).",
                        ss_indirgenmis, ss_tam, kisit_sayisi, ss_tam, df2, Fh, guven, kisit_sayisi, df2, Fk,
                        if (Fh > Fk) "H0 reddedilir" else "H0 reddedilemez", p_metni(pv)),
        ek = list(F_kritik = Fk, df1 = kisit_sayisi, df2 = df2))
}

#' Tümel F yalnız özetten: SST, SSres, n, p
#' @inheritParams kismi_f_ozetten
#' @param sst Toplam kareler toplamı.
#' @param ss_res Artık kareler toplamı.
#' @export
tumel_f_ozetten <- function(sst, ss_res, n, p, guven = 0.95) {
  s <- kismi_f_ozetten(sst, ss_res, p - 1, n, p, guven)
  s$yontem <- "Tümel F testi (özetten)"
  s$ek$R2 <- (sst - ss_res) / sst
  s$ek$R2_duzeltilmis <- 1 - (ss_res / (n - p)) / (sst / (n - 1))
  s
}

#' Ortalama yanıt ya da önkestirim aralığı
#'
#' Ortalama: $\hat y_0 \pm t\sqrt{\hat\sigma^2 x_0'(X'X)^{-1}x_0}$; önkestirim: kök içine 1 eklenir.
#' Yeni nokta veri bölgesinin dışındaysa (kaldıraç > en büyük h_ii) gizli dışdeğerleme uyarısı verir
#' (Montgomery 3.8).
#' @param model lm ya da formül.
#' @param yeni Yeni x değerleri (data.frame).
#' @param tur "ortalama" ya da "onkestirim".
#' @param veri Formül verildiyse veri.
#' @param guven Güven düzeyi.
#' @export
aralik_kestirimi <- function(model, yeni, tur = "ortalama", veri = NULL, guven = 0.95) {
  guven_denetle(guven)
  if (!tur %in% c("ortalama", "onkestirim")) stop("tur \"ortalama\" ya da \"onkestirim\" olmalı.", call. = FALSE)
  m <- model_al(model, veri)
  tt <- stats::delete.response(stats::terms(m))
  X0 <- stats::model.matrix(tt, stats::model.frame(tt, yeni, xlev = m$xlevels, na.action = stats::na.fail))
  X <- stats::model.matrix(m)
  C <- solve(crossprod(X))
  b <- stats::coef(m)
  yhat <- drop(X0 %*% b)
  h0 <- rowSums((X0 %*% C) * X0)
  MSres <- sum(stats::residuals(m)^2) / stats::df.residual(m)
  se <- sqrt(MSres * ((tur == "onkestirim") + h0))
  tk <- stats::qt(1 - (1 - guven) / 2, stats::df.residual(m))
  alt <- yhat - tk * se; ust <- yhat + tk * se
  hmax <- max(stats::hatvalues(m))
  dis <- h0 > hmax
  ne <- if (tur == "ortalama") "x0'daki ortalama yanıtı" else "x0'da gözlenecek tek bir yeni değeri"
  yorum <- sprintf("ŷ0 = %s. Bu yöntemle kurulan aralıkların %s'i %s kapsar: %s.%s",
                   paste(signif(yhat, 6), collapse = ", "), yuzde(guven), ne,
                   paste(sprintf("[%.4g, %.4g]", alt, ust), collapse = ", "),
                   if (any(dis)) sprintf(" UYARI: %d nokta veri bölgesinin dışında (x0'(X'X)^-1x0 > en büyük h_ii = %.3f): gizli dışdeğerleme.", sum(dis), hmax) else "")
  sonuc(yontem = if (tur == "ortalama") "Ortalama yanıt güven aralığı" else "Önkestirim (kestirim) aralığı",
        deger = yhat, se = se, guven_araligi = if (length(yhat) == 1) c(alt, ust) else NULL, guven_duzeyi = guven,
        istatistik_adi = "ŷ0", yorum = yorum,
        ek = list(alt = alt, ust = ust, x0_C_x0 = h0, t_kritik = tk, MSres = MSres, disdegerleme = dis, h_max = hmax))
}

#' Ortalama yanıt / önkestirim aralığı yalnız matris özetlerinden (tipi)
#'
#' @param x0 Yeni nokta (kesen için başta 1 ile).
#' @param XtX_ters $(X'X)^{-1}$.
#' @param beta Katsayılar.
#' @param sigma2 $\hat\sigma^2 = MS_{res}$.
#' @param df Artık serbestlik derecesi (n - p).
#' @param tur "ortalama" ya da "onkestirim".
#' @param guven Güven düzeyi.
#' @export
aralik_ozetten <- function(x0, XtX_ters, beta, sigma2, df, tur = "ortalama", guven = 0.95) {
  guven_denetle(guven)
  XtX_ters <- as.matrix(XtX_ters)
  dv <- matris_denetle(XtX_ters)
  yhat <- sum(x0 * beta)
  q <- drop(t(x0) %*% XtX_ters %*% x0)
  se <- sqrt(sigma2 * ((tur == "onkestirim") + q))
  tk <- stats::qt(1 - (1 - guven) / 2, df)
  sonuc(yontem = if (tur == "ortalama") "Ortalama yanıt güven aralığı (özetten)" else "Önkestirim aralığı (özetten)",
        deger = yhat, se = se, guven_araligi = yhat + c(-1, 1) * tk * se, guven_duzeyi = guven, istatistik_adi = "ŷ0",
        varsayimlar = list(dv),
        yorum = sprintf("ŷ0 = %.4g, x0'(X'X)^-1x0 = %.4g, t(%d) = %.4f → %s aralık [%.4g, %.4g].",
                        yhat, q, df, tk, yuzde(guven), yhat - tk * se, yhat + tk * se),
        ek = list(x0_C_x0 = q, t_kritik = tk))
}

# (X'X)^-1 olarak verilen matrisin geçerliliği: simetrik ve pozitif tanımlı olmalı.
matris_denetle <- function(C) {
  if (nrow(C) != ncol(C)) stop("(X'X)^-1 kare matris olmalı.", call. = FALSE)
  if (max(abs(C - t(C))) > 1e-10 * max(1, abs(C))) stop("(X'X)^-1 simetrik olmalı.", call. = FALSE)
  oz <- eigen(C, symmetric = TRUE, only.values = TRUE)$values
  ok <- min(oz) > 0
  v <- varsayim("(X'X)^-1 pozitif tanımlı", ok, sprintf("En küçük özdeğer %.4g.", min(oz)),
                "Bu matris hiçbir gerçek X'ten elde edilemez (uydurma ya da yanlış yazılmış); sonuçlar sayısal olarak hesaplandı ama anlamsız olabilir.")
  if (!ok) warning("Verilen (X'X)^-1 pozitif tanımlı değil; hiçbir veri kümesinden çıkamaz.", call. = FALSE)
  v
}

#' Matris özetlerinden EKK (tipi)
#'
#' $\hat\beta = (X'X)^{-1}X'y$, $SS_{res} = y'y - \hat\beta'X'y$, $MS_{res} = SS_{res}/(n-p)$,
#' tek tek t testleri.
#' @param XtX_ters $(X'X)^{-1}$.
#' @param Xty $X'y$.
#' @param yty $y'y$.
#' @param n Gözlem sayısı.
#' @param guven Güven düzeyi.
#' @export
matris_ekk <- function(XtX_ters, Xty, yty, n, guven = 0.95) {
  guven_denetle(guven)
  C <- as.matrix(XtX_ters)
  dv <- matris_denetle(C)
  b <- drop(C %*% Xty)
  p <- length(b)
  SSres <- yty - sum(b * Xty)
  df <- n - p
  MSres <- SSres / df
  se <- sqrt(MSres * diag(C))
  t <- b / se
  tk <- stats::qt(1 - (1 - guven) / 2, df)
  ad <- paste0("b", seq_len(p) - 1)
  kt <- data.frame(terim = ad, tahmin = b, se = se, t = t, p = 2 * stats::pt(-abs(t), df), alt = b - tk * se, ust = b + tk * se)
  sonuc(yontem = "Matris EKK (özetten)", deger = b, istatistik_adi = "β̂", varsayimlar = list(dv),
        yorum = sprintf("β̂ = (%s); SSres = %.4g, MSres = σ̂² = %.4g (sd = %d). |t| > %.3f olan katsayılar anlamlı: %s.",
                        paste(signif(b, 6), collapse = "; "), SSres, MSres, df, tk,
                        paste(ad[abs(t) > tk], collapse = ", ")),
        ek = list(katsayilar = kt, SSres = SSres, MSres = MSres, df = df, t_kritik = tk))
}

#' σ² için güven aralığı: $(n-p)MS_{res}/\chi^2$
#' @param model lm ya da formül.
#' @param veri Formül verildiyse veri.
#' @param guven Güven düzeyi.
#' @export
sigma2_araligi <- function(model, veri = NULL, guven = 0.95) {
  guven_denetle(guven)
  m <- model_al(model, veri)
  df <- stats::df.residual(m)
  SSres <- sum(stats::residuals(m)^2)
  ga <- c(SSres / stats::qchisq(1 - (1 - guven) / 2, df), SSres / stats::qchisq((1 - guven) / 2, df))
  sonuc(yontem = "σ² güven aralığı (ki-kare)", deger = SSres / df, guven_araligi = ga, guven_duzeyi = guven,
        istatistik_adi = "MSres", varsayimlar = list(normallik(stats::residuals(m), 1 - guven)),
        yorum = sprintf("σ̂² = %.4g (σ̂ = %.4g, regresyonun standart hatası). Bu yöntemle kurulan aralıkların %s'i σ²'yi kapsar: [%.4g, %.4g]. Aralık normalliğe duyarlıdır.",
                        SSres / df, sqrt(SSres / df), yuzde(guven), ga[1], ga[2]),
        ek = list(df = df))
}

#' Standartlaştırılmış regresyon katsayıları
#'
#' Değişkenler z-puanına çevrilip kesensiz uydurulur: $\hat b_j^* = \hat\beta_j s_j/s_y$.
#' @param model lm ya da formül.
#' @param veri Formül verildiyse veri.
#' @export
standart_katsayilar <- function(model, veri = NULL) {
  m <- model_al(model, veri)
  kt <- katsayi_tablosu(m, 0.95)
  kt <- kt[kt$terim != "(Intercept)", ]
  sira <- kt$terim[order(-abs(kt$standart))]
  sonuc(yontem = "Standartlaştırılmış regresyon katsayıları", deger = stats::setNames(kt$standart, kt$terim),
        istatistik_adi = "b*",
        yorum = sprintf("Birimden bağımsız büyüklük sırası: %s. b* = 0,5: x bir standart sapma artınca y ortalama yarım standart sapma değişir.",
                        paste(sira, collapse = " > ")),
        ek = list(sira = sira))
}

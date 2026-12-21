# Model yeterliliği: ölçeklenmiş artıklar, kaldıraç ve etki tanıları
# (Montgomery 4.2 ve bölüm 6). Hepsi tek uydurmadan, gözlem silmeden
# kapalı formüllerle hesaplanır; testlerde stats::influence.measures ile birebir.

ESIKLER_ACIKLAMA <- "kaldıraç h > 2p/n; Cook D > 1; |DFFITS| > 2√(p/n); |DFBETAS| > 2/√n; COVRATIO ∉ 1 ± 3p/n; |r|, |t| > 3"

tani_hesap <- function(e, h, MSres, n, p) {
  if (any(h >= 1)) warning("h_ii = 1 olan gözlem var: model o noktadan tam geçer, silinmiş ölçüler tanımsız.", call. = FALSE)
  df <- n - p
  d <- e / sqrt(MSres)
  r <- e / sqrt(MSres * (1 - h))
  S2i <- (df * MSres - e^2 / (1 - h)) / (df - 1)
  t <- e / sqrt(S2i * (1 - h))
  data.frame(e = e, h = h, d = d, r = r, t = t, press = e / (1 - h), S2_i = S2i,
             cook = r^2 / p * h / (1 - h), dffits = t * sqrt(h / (1 - h)),
             covratio = (S2i / MSres)^p / (1 - h))
}

isaretle <- function(tb, n, p, kural) {
  d_esik <- if (kural == "klasik") 2 else 3
  tb$aykiri <- abs(tb$r) > 3 | abs(tb$t) > 3 | abs(tb$d) > d_esik
  tb$kaldirac <- tb$h > 2 * p / n
  tb$etkili <- tb$cook > 1 | abs(tb$dffits) > 2 * sqrt(p / n) | tb$covratio > 1 + 3 * p / n | tb$covratio < 1 - 3 * p / n
  tb
}

tani_yorumu <- function(tb, n, p, kural) {
  ad <- function(x) if (any(x)) paste(rownames(tb)[x], collapse = ", ") else "yok"
  sprintf(paste0("Eşikler (%s; d için %s): aykırı %s; kaldıraç (h > %.3f) %s; Cook D > 1 %s; ",
                 "etkili (herhangi bir ölçüt) %s. Kaldıraç noktası x uzayında uzaktadır ama doğrunun uzantısındaysa ",
                 "sonucu bozmaz; hem kaldıraçlı hem aykırı olan gözlem katsayıları sürükler."),
          ESIKLER_ACIKLAMA, if (kural == "klasik") "klasik kuralı |d| > 2" else "literatür |d| > 3",
          ad(tb$aykiri), 2 * p / n, ad(tb$kaldirac), ad(tb$cook > 1), ad(tb$etkili))
}

#' Ölçeklenmiş artıklar, kaldıraç ve etki tanıları
#'
#' Her gözlem için e, h_ii, standartlaştırılmış d, student türü r, R-student t, PRESS artığı,
#' Cook D, DFFITS, COVRATIO ve DFBETAS; eşik aşımları işaretli.
#' @param model lm ya da formül.
#' @param veri Formül verildiyse veri.
#' @param kural "literatur" (|d| > 3, Montgomery 4.2.2) ya da "klasik" (|d| > 2).
#' @return sonuc: deger = etkili gözlem sayısı; `ek$tablo`, `ek$dfbetas`, PRESS ve tahmin R²'si.
#' @export
etki_tanilari <- function(model, veri = NULL, kural = "literatur") {
  if (!kural %in% c("literatur", "klasik")) stop("kural \"literatur\" ya da \"klasik\" olmalı.", call. = FALSE)
  m <- model_al(model, veri)
  X <- stats::model.matrix(m)
  n <- nrow(X); p <- ncol(X)
  if (n - p < 2) stop("Silinmiş ölçüler için n - p ≥ 2 gerekir.", call. = FALSE)
  C <- solve(crossprod(X))
  h <- rowSums((X %*% C) * X)
  e <- stats::residuals(m)
  MSres <- sum(e^2) / (n - p)
  tb <- tani_hesap(e, h, MSres, n, p)
  rownames(tb) <- rownames(X)
  fark <- (X %*% C) * (e / (1 - h))
  dfbetas <- fark / outer(sqrt(tb$S2_i), sqrt(diag(C)))
  colnames(dfbetas) <- colnames(X); rownames(dfbetas) <- rownames(X)
  tb$dfbetas_asim <- rowSums(abs(dfbetas) > 2 / sqrt(n)) > 0
  tb <- isaretle(tb, n, p, kural)
  y <- stats::model.response(stats::model.frame(m))
  PRESS <- sum(tb$press^2)
  R2_tahmin <- 1 - PRESS / sum((y - mean(y))^2)
  yorum <- paste(tani_yorumu(tb, n, p, kural),
                 sprintf("PRESS = %.4g, tahmin R²'si = %.3f (model yeni gözlemlerdeki değişimin yaklaşık %%%.1f'ini açıklar).",
                         PRESS, R2_tahmin, 100 * R2_tahmin))
  sonuc(yontem = "Artık, kaldıraç ve etki tanıları", deger = sum(tb$etkili), istatistik_adi = "etkili gözlem sayısı",
        yorum = yorum,
        ek = list(tablo = tb, dfbetas = dfbetas, PRESS = PRESS, R2_tahmin = R2_tahmin, n = n, p = p,
                  esik_kaldirac = 2 * p / n, esik_dffits = 2 * sqrt(p / n), esik_dfbetas = 2 / sqrt(n),
                  esik_covratio = 1 + c(-1, 1) * 3 * p / n, kural = kural))
}

#' Tanılar yalnız e, h ve MSres özetinden (tipi soru)
#'
#' Verilmeyen büyüklükler buradan türetilir: r, d, t, Cook D, DFFITS, COVRATIO.
#' @param e Artıklar (bilinmiyorsa NULL; o zaman r verilmeli).
#' @param h Kaldıraçlar.
#' @param ms_res $MS_{res}$ (σ = 2 verildiyse 4).
#' @param n,p Gözlem ve parametre sayısı (p = k + 1).
#' @param r Student türü artıklar (e yerine verilebilir).
#' @param kural "literatur" ya da "klasik".
#' @export
tani_ozetten <- function(e = NULL, h, ms_res, n, p, r = NULL, kural = "literatur") {
  if (is.null(e) && is.null(r)) stop("e ya da r verilmeli.", call. = FALSE)
  if (is.null(e)) e <- r * sqrt(ms_res * (1 - h))
  tb <- isaretle(tani_hesap(e, h, ms_res, n, p), n, p, kural)
  rownames(tb) <- seq_along(e)
  sonuc(yontem = "Artık / kaldıraç / etki tanıları (özetten)", deger = sum(tb$etkili), istatistik_adi = "etkili gözlem sayısı",
        yorum = tani_yorumu(tb, n, p, kural), ek = list(tablo = tb, n = n, p = p, esik_kaldirac = 2 * p / n))
}

#' Ölçeklenmiş artıklar
#' @param model lm ya da formül.
#' @param veri Formül verildiyse veri.
#' @return data.frame: e, d, r, t, press, h.
#' @export
artiklar <- function(model, veri = NULL) {
  s <- etki_tanilari(model, veri)
  s$ek$tablo[, c("e", "d", "r", "t", "press", "h")]
}

#' Normal olasılık grafiği koordinatları
#'
#' Sıralı R-student artıklar ile $P_i = (i - 1/2)/n$ ve normal yüzdelik $\Phi^{-1}(P_i)$.
#' Not ekseni $P_i$ diye yazar; doğru çizgi yalnız normal yüzdelik ölçeğinde elde edilir.
#' @param model lm ya da formül.
#' @param veri Formül verildiyse veri.
#' @export
normal_olasilik <- function(model, veri = NULL) {
  t <- sort(artiklar(model, veri)$t)
  n <- length(t)
  P <- (seq_len(n) - 0.5) / n
  z <- stats::qnorm(P)
  rr <- stats::cor(t, z)
  sonuc(yontem = "Normal olasılık grafiği (R-student artıklar)", deger = rr, istatistik_adi = "grafik korelasyonu",
        yorum = sprintf("Sıralı artıklarla normal yüzdelikler arasındaki korelasyon %.4f; 1'e ne kadar yakınsa nokta dizisi o kadar doğrusal (normal). Uçlarda yukarı / aşağı kıvrılma çarpıklık ya da ağır kuyruk demektir.", rr),
        ek = list(tablo = data.frame(t = t, P = P, z = z)))
}

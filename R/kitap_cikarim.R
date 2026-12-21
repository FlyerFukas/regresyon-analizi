# Kitaptan (Montgomery-Peck-Vining, 5. bs.) kaynakta olmayan çıkarım yöntemleri.
# Formüller kitabın gösterimiyle; açıklamalar kendi cümlelerimizle.

#' Genel doğrusal hipotez testi: H0: Tβ = c (kitap 3.3.4)
#'
#' $F = (T\hat\beta - c)'[T(X'X)^{-1}T']^{-1}(T\hat\beta - c)/r \,/\, MS_{res}$, r = T'nin satır sayısı
#' (bağımsız kısıt sayısı). Kısmi F ve tek katsayı t testi bunun özel hâlleridir.
#' @param model lm ya da formül.
#' @param T Kısıt matrisi (her satır bir doğrusal birleşim; sütunlar katsayı sırasında).
#' @param c Sağ taraf (varsayılan 0).
#' @param veri Formül verildiyse veri.
#' @param guven Güven düzeyi.
#' @examples
#' m <- lm(mpg ~ wt + hp + qsec, mtcars)
#' genel_dogrusal_hipotez(m, rbind(c(0, 0, 1, -1)))   # H0: β_hp = β_qsec
#' @export
genel_dogrusal_hipotez <- function(model, T, c = NULL, veri = NULL, guven = 0.95) {
  m <- model_al(model, veri)
  T <- if (is.matrix(T)) T else matrix(T, nrow = 1)
  b <- stats::coef(m)
  if (ncol(T) != length(b)) stop(sprintf("T'nin %d sütunu olmalı (katsayılar: %s).", length(b), paste(names(b), collapse = ", ")), call. = FALSE)
  if (is.null(c)) c <- rep(0, nrow(T))
  r <- qr(T)$rank
  if (r < nrow(T)) stop("T'nin satırları doğrusal bağımsız olmalı (gereksiz kısıt var).", call. = FALSE)
  C <- solve(crossprod(stats::model.matrix(m)))
  MSres <- sum(stats::residuals(m)^2) / stats::df.residual(m)
  d <- T %*% b - c
  SSh <- drop(t(d) %*% solve(T %*% C %*% t(T)) %*% d)
  Fh <- (SSh / r) / MSres
  df2 <- stats::df.residual(m)
  p <- stats::pf(Fh, r, df2, lower.tail = FALSE)
  f2 <- SSh / (MSres * df2)
  sonuc(yontem = "Genel doğrusal hipotez (Tβ = c) F testi", deger = Fh, p = p, istatistik_adi = "F",
        etki = list(ad = "kısmi f²", deger = f2, yorum = f2_yorumu(f2)), varsayimlar = varsayim_denetle(m, 1 - guven),
        yorum = sprintf("%d bağımsız kısıt; hipotezin kareler toplamı SS_H = %.4g. F = %.3f (%d, %d), %s → %s.",
                        r, SSh, Fh, r, df2, p_metni(p), if (p < 1 - guven) "H0 reddedilir: kısıtlar veriyle uyuşmuyor" else "H0 reddedilemez: kısıtlı model yeterli"),
        ek = list(SS_H = SSh, r = r, df2 = df2, T = T, c = c, F_kritik = stats::qf(guven, r, df2)))
}

#' Eşzamanlı (birlikte) güven aralıkları (kitap 3.4.3)
#'
#' Bonferroni: $t_{\alpha/(2p), n-p}$; Scheffé (Working-Hotelling türü): $\sqrt{pF_{\alpha,p,n-p}}$.
#' Birden çok katsayıya aynı anda bakılırken her aralığı tek başına %95 kurmak toplam güveni düşürür.
#' @param model lm ya da formül.
#' @param veri Formül verildiyse veri.
#' @param guven Birlikte güven düzeyi.
#' @param yontem "bonferroni" ya da "scheffe".
#' @export
es_zamanli_araliklar <- function(model, veri = NULL, guven = 0.95, yontem = "bonferroni") {
  if (!yontem %in% c("bonferroni", "scheffe")) stop("yontem \"bonferroni\" ya da \"scheffe\" olmalı.", call. = FALSE)
  m <- model_al(model, veri)
  kt <- katsayi_tablosu(m, guven)
  p <- nrow(kt); df <- stats::df.residual(m)
  carpan <- if (yontem == "bonferroni") stats::qt(1 - (1 - guven) / (2 * p), df) else sqrt(p * stats::qf(guven, p, df))
  tb <- data.frame(terim = kt$terim, tahmin = kt$tahmin, alt = kt$tahmin - carpan * kt$se, ust = kt$tahmin + carpan * kt$se)
  tek <- stats::qt(1 - (1 - guven) / 2, df)
  sonuc(yontem = sprintf("Eşzamanlı güven aralıkları (%s)", yontem), deger = carpan, istatistik_adi = "çarpan",
        guven_duzeyi = guven,
        yorum = sprintf("%d katsayının hepsini birlikte %s güvenle kapsamak için çarpan %.4f (tek aralık için %.4f). Aralıklar tek tek kurulanlardan %%%.0f daha geniş; karşılığında 'hepsi birden doğru' güvencesi verir.",
                        p, yuzde(guven), carpan, tek, 100 * (carpan / tek - 1)),
        ek = list(tablo = tb, tek_carpan = tek))
}

#' Korelasyon için H0: ρ = ρ0 (rastgele x, iki değişkenli normal; kitap 2.12.2)
#'
#' Fisher z: $Z = (\operatorname{arctanh} r - \operatorname{arctanh}\rho_0)\sqrt{n-3}$.
#' @inheritParams basit_regresyon
#' @param rho0 H0 değeri.
#' @export
korelasyon_rho0_testi <- function(x, y, rho0 = 0, guven = 0.95, eksik = "hata") {
  k <- korelasyon_testi(x, y, guven, eksik)
  n <- k$ek$n
  if (abs(rho0) >= 1) stop("rho0 (-1, 1) aralığında olmalı.", call. = FALSE)
  z <- (atanh(k$deger) - atanh(rho0)) * sqrt(n - 3)
  p <- 2 * stats::pnorm(-abs(z))
  k$yontem <- sprintf("Korelasyon, H0: ρ = %g (Fisher z)", rho0)
  k$p <- p
  k$ek$z <- z
  k$yorum <- sprintf("r = %.4f; H0: ρ = %g için Fisher z = %.3f, %s → %s. Bu yöntemle kurulan aralıkların %s'i ρ'yu kapsar: [%.4f, %.4f].",
                     k$deger, rho0, z, p_metni(p), if (p < 1 - guven) "H0 reddedilir" else "H0 reddedilemez",
                     yuzde(guven), k$guven_araligi[1], k$guven_araligi[2])
  k
}

#' Uyum eksikliği (lack of fit) testi (kitap 4.5.1)
#'
#' Aynı x'te tekrarlanan gözlemler saf hatayı verir: $SS_{res} = SS_{PE} + SS_{LOF}$,
#' $F = [SS_{LOF}/(m - p)]/[SS_{PE}/(n - m)]$, m = farklı x noktası sayısı. Anlamlıysa doğrusal
#' model veriye uymuyor (eğrisellik); anlamsızsa $MS_{res}$ σ²'nin iyi bir kestiricisidir.
#' @param model lm ya da formül.
#' @param veri Formül verildiyse veri.
#' @param guven Güven düzeyi.
#' @export
uyum_eksikligi_testi <- function(model, veri = NULL, guven = 0.95) {
  m <- model_al(model, veri)
  X <- stats::model.matrix(m)
  y <- stats::model.response(stats::model.frame(m))
  anahtar <- apply(signif(X, 12), 1, paste, collapse = "|")
  grup <- factor(anahtar)
  n <- length(y); mm <- nlevels(grup); p <- ncol(X)
  if (mm == n) stop("Tekrarlanan x noktası yok; saf hata kestirilemez (kitap 4.5.2 komşu gözlem yöntemine bakın).", call. = FALSE)
  if (mm <= p) stop("Farklı x noktası sayısı parametre sayısından büyük olmalı.", call. = FALSE)
  SSPE <- sum((y - stats::ave(y, grup))^2)
  SSres <- sum(stats::residuals(m)^2)
  SSLOF <- SSres - SSPE
  Fh <- (SSLOF / (mm - p)) / (SSPE / (n - mm))
  pv <- stats::pf(Fh, mm - p, n - mm, lower.tail = FALSE)
  sonuc(yontem = "Uyum eksikliği F testi (saf hata)", deger = Fh, p = pv, istatistik_adi = "F",
        yorum = sprintf("SSres = %.4g = SS_LOF %.4g + SS_PE %.4g (%d farklı x, %d tekrar sd). F = %.3f (%d, %d), %s → %s.",
                        SSres, SSLOF, SSPE, mm, n - mm, Fh, mm - p, n - mm, p_metni(pv),
                        if (pv < 1 - guven) "model biçimi yetersiz: eğrisellik ya da eksik terim var" else "uyum eksikliği yok; doğrusal biçim yeterli"),
        ek = list(SS_LOF = SSLOF, SS_PE = SSPE, df_LOF = mm - p, df_PE = n - mm, MS_PE = SSPE / (n - mm)))
}

#' Kısmi regresyon (eklenen değişken) grafiği koordinatları (kitap 4.2.4)
#'
#' y ve x_j ayrı ayrı diğer açıklayıcılara regresyonlanır; iki artık dizisinin eğimi $\hat\beta_j$'dir.
#' Grafik x_j'nin modele katkısının doğrusal olup olmadığını, diğerlerinden arındırılmış hâliyle gösterir.
#' Kısmi artık (bileşen + artık) $e_i + \hat\beta_jx_{ij}$ de döndürülür.
#' @param model lm ya da formül.
#' @param terim Açıklayıcının adı.
#' @param veri Formül verildiyse veri.
#' @export
kismi_regresyon_grafigi <- function(model, terim, veri = NULL) {
  m <- model_al(model, veri)
  X <- stats::model.matrix(m)
  if (!terim %in% colnames(X)) stop(sprintf("Model matrisinde %s yok.", terim), call. = FALSE)
  y <- stats::model.response(stats::model.frame(m))
  digeri <- X[, colnames(X) != terim, drop = FALSE]
  ey <- stats::lm.fit(digeri, y)$residuals
  ex <- stats::lm.fit(digeri, X[, terim])$residuals
  egim <- sum(ex * ey) / sum(ex^2)
  sonuc(yontem = "Kısmi regresyon grafiği", deger = egim, istatistik_adi = "eğim (= β̂j)",
        yorum = sprintf("%s için eklenen değişken grafiğinin eğimi %.4g (modeldeki katsayıyla aynı). Noktalar doğrusal bir bant oluşturuyorsa %s doğrusal girmeli; eğrisellik dönüşüm gerektirir; yatay bant terimin katkısız olduğunu gösterir.",
                        terim, egim, terim),
        ek = list(tablo = data.frame(e_x = ex, e_y = ey, kismi_artik = stats::residuals(m) + stats::coef(m)[[terim]] * X[, terim])))
}

#' R-student ile en büyük artığın Bonferroni aykırı değer testi (kitap 4.4, ek C.9)
#'
#' $\max|t_i|$, $t_{\alpha/(2n),\,n-p-1}$ ile karşılaştırılır; `car::outlierTest` ile aynı.
#' @param model lm ya da formül.
#' @param veri Formül verildiyse veri.
#' @param alfa Anlamlılık düzeyi (aile bazında).
#' @export
aykiri_testi <- function(model, veri = NULL, alfa = 0.05) {
  m <- model_al(model, veri)
  t <- stats::rstudent(m)
  n <- length(t); df <- stats::df.residual(m) - 1
  i <- which.max(abs(t))
  p_ham <- 2 * stats::pt(-abs(t[i]), df)
  p_bonf <- min(1, n * p_ham)
  sonuc(yontem = "Bonferroni aykırı değer testi (R-student)", deger = unname(t[i]), p = p_bonf, istatistik_adi = "en büyük |t_i|",
        yorum = sprintf("En büyük R-student artık gözlem %s'de: t = %.3f (sd = %d), ham p = %.4g, Bonferroni p = %.4g → %s. Aykırı bulunan gözlem silinmeden önce veri hatası, ölçüm koşulu ve konu bilgisiyle incelenmeli; yalnız istatistiksel gerekçeyle atılmaz.",
                        names(t)[i], t[i], df, p_ham, p_bonf,
                        if (p_bonf < alfa) "aykırı değer" else "aykırı değer kanıtı yok"),
        ek = list(gozlem = names(t)[i], p_ham = unname(p_ham), kritik = stats::qt(1 - alfa / (2 * n), df)))
}

#' Regresyonla tek yönlü varyans analizi (kitap 8.3)
#'
#' a düzeyli faktör a - 1 kukla değişkenle kodlanır; tümel F = ANOVA F.
#' @param y Yanıt.
#' @param grup Grup etiketleri.
#' @param eksik "hata" ya da "dusur".
#' @export
anova_regresyon <- function(y, grup, eksik = "hata") {
  d <- data.frame(y = y, grup = factor(grup))
  s <- coklu_regresyon(y ~ grup, d, eksik = eksik)
  s$yontem <- "Regresyonla tek yönlü ANOVA"
  s$yorum <- paste(s$yorum, "Kesen kılavuz grubun ortalaması, her kukla katsayısı o grubun kılavuz gruptan farkıdır.")
  s
}

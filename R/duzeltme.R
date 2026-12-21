# Model yetersizliklerinin düzeltilmesi ve model kurma (Montgomery bölüm 5, 7, 8, 10).

DONUSUM_TABLOSU <- data.frame(
  lambda = c(1, 0.5, 0, -0.5, -1),
  donusum = c("y (dönüşüm yok)", "√y (karekök)", "ln y (logaritma)", "1/√y (ters karekök)", "1/y (ters)"),
  varyans_iliskisi = c("σ² sabit", "σ² ∝ E(y) (Poisson)", "σ² ∝ E(y)²", "σ² ∝ E(y)³", "σ² ∝ E(y)⁴"),
  stringsAsFactors = FALSE)

#' Box-Cox ile varyans dengeleyici dönüşüm önerisi (Montgomery 5.4.1)
#'
#' $y^{(\lambda)} = (y^\lambda - 1)/(\lambda\dot y^{\lambda-1})$ ($\dot y$ geometrik ortalama),
#' $\lambda = 0$'da $\dot y\ln y$. $SS_{res}(\lambda)$'yı en küçükleyen λ seçilir; yaklaşık güven aralığı
#' $SS^* = SS_{res}(\hat\lambda)(1 + t^2_{\alpha/2,\nu}/\nu)$ eşiğinin altında kalan λ'lar. Aralıktaki en
#' yakın "güzel" λ (1, 0,5, 0, -0,5, -1) önerilir.
#' @param model lm ya da formül.
#' @param veri Formül verildiyse veri.
#' @param guven Güven düzeyi.
#' @param izgara Denenecek λ değerleri.
#' @export
donusum_oner <- function(model, veri = NULL, guven = 0.95, izgara = seq(-2, 2, by = 0.01)) {
  m <- model_al(model, veri)
  y <- stats::model.response(stats::model.frame(m))
  if (any(y <= 0)) stop("Box-Cox için y > 0 olmalı; önce sabit ekleyin (y + c).", call. = FALSE)
  X <- stats::model.matrix(m)
  gm <- exp(mean(log(y)))
  ss <- vapply(izgara, function(l) {
    yl <- if (abs(l) < 1e-12) gm * log(y) else (y^l - 1) / (l * gm^(l - 1))
    sum(stats::lm.fit(X, yl)$residuals^2)
  }, numeric(1))
  i <- which.min(ss)
  nu <- stats::df.residual(m)
  esik <- ss[i] * (1 + stats::qt(1 - (1 - guven) / 2, nu)^2 / nu)
  ga <- range(izgara[ss <= esik])
  aday <- DONUSUM_TABLOSU[DONUSUM_TABLOSU$lambda >= ga[1] & DONUSUM_TABLOSU$lambda <= ga[2], ]
  oneri <- if (nrow(aday)) aday[which.min(abs(aday$lambda - izgara[i])), ] else DONUSUM_TABLOSU[which.min(abs(DONUSUM_TABLOSU$lambda - izgara[i])), ]
  sonuc(yontem = "Box-Cox dönüşüm önerisi", deger = izgara[i], guven_araligi = ga, guven_duzeyi = guven,
        istatistik_adi = "λ̂",
        yorum = sprintf(paste0("λ̂ = %.2f, yaklaşık %s aralık [%.2f, %.2f]. Önerilen dönüşüm: %s (%s). %s"),
                        izgara[i], yuzde(guven), ga[1], ga[2], oneri$donusum, oneri$varyans_iliskisi,
                        if (1 >= ga[1] && 1 <= ga[2]) "λ = 1 aralıkta: dönüşüm gerekmeyebilir." else "λ = 1 aralık dışında: y dönüştürülmeli; yorum dönüştürülmüş ölçekte yapılır."),
        ek = list(izgara = izgara, ss_res = ss, oneri_lambda = oneri$lambda, tablo = DONUSUM_TABLOSU))
}

#' Doğrusallaştırıcı dönüşümler
#'
#' @param x,y Veriler.
#' @param model "us" (y = b0·x^b1), "ustel" (y = b0·e^(b1 x)), "ters" (y = x/(b0 x - b1)).
#' @return sonuc: özgün parametreler (b0, b1) ve dönüştürülmüş ölçekteki regresyon.
#' @export
dogrusallastir <- function(x, y, model = "us") {
  v <- vektor_hazirla(x, y)
  x <- v$x; y <- v$y
  if (model == "us") {
    if (any(x <= 0) || any(y <= 0)) stop("Üs modeli için x, y > 0.", call. = FALSE)
    s <- basit_regresyon(log(x), log(y)); b0 <- exp(s$ek$kesen); b1 <- s$deger; ac <- "ln y = ln b0 + b1·ln x"
  } else if (model == "ustel") {
    if (any(y <= 0)) stop("Üstel model için y > 0.", call. = FALSE)
    s <- basit_regresyon(x, log(y)); b0 <- exp(s$ek$kesen); b1 <- s$deger; ac <- "ln y = ln b0 + b1·x"
  } else if (model == "ters") {
    if (any(x == 0) || any(y == 0)) stop("Ters model için x, y ≠ 0.", call. = FALSE)
    s <- basit_regresyon(1 / x, 1 / y); b0 <- s$ek$kesen; b1 <- -s$deger; ac <- "1/y = b0 - b1·(1/x)"
  } else stop("model \"us\", \"ustel\" ya da \"ters\" olmalı.", call. = FALSE)
  sonuc(yontem = "Doğrusallaştırılmış model", deger = c(b0 = b0, b1 = b1), istatistik_adi = "(b0, b1)",
        varsayimlar = s$varsayimlar,
        yorum = sprintf("%s ile uyduruldu: b0 = %.4g, b1 = %.4g, dönüştürülmüş ölçekte R² = %.3f. Hata terimi dönüştürülmüş ölçekte toplamsal varsayılır (özgün ölçekte çarpımsal).",
                        ac, b0, b1, s$ek$R2),
        ek = list(dogrusal = s))
}

#' Polinom derecesi seçimi (Montgomery 7.2)
#'
#' "ileri": derece birer artırılır, en yüksek terimin t testi anlamsız olunca durulur.
#' "geri": en yüksek dereceden başlanır, en yüksek terim anlamlı olana kadar birer düşülür.
#' Hiyerarşi korunur (alt dereceli terimler her zaman modelde). Ham kuvvetlerde koşul sayısı
#' raporlanır; `merkezle = TRUE` x'i ortalamadan arındırarak kötü koşulluluğu azaltır.
#' @param x,y Veriler.
#' @param en_yuksek En yüksek denenecek derece.
#' @param strateji "ileri" ya da "geri".
#' @param alfa Anlamlılık düzeyi.
#' @param merkezle x - x̄ kullanılsın mı?
#' @param eksik "hata" ya da "dusur".
#' @export
polinom_sec <- function(x, y, en_yuksek = 3, strateji = "ileri", alfa = 0.05, merkezle = FALSE, eksik = "hata") {
  if (!strateji %in% c("ileri", "geri")) stop("strateji \"ileri\" ya da \"geri\" olmalı.", call. = FALSE)
  v <- vektor_hazirla(x, y, eksik)
  x <- v$x; y <- v$y
  if (length(unique(x)) <= en_yuksek) stop("Farklı x değeri sayısı dereceden büyük olmalı.", call. = FALSE)
  xm <- if (merkezle) x - mean(x) else x
  uyd <- function(d) stats::lm(y ~ stats::poly(xm, d, raw = TRUE))
  son_p <- function(m) { s <- summary(m)$coefficients; s[nrow(s), 4] }
  adimlar <- data.frame(derece = integer(), p_en_yuksek = numeric())
  if (strateji == "ileri") {
    d <- 1
    adimlar[1, ] <- list(1L, son_p(uyd(1)))
    while (d < en_yuksek) {
      pp <- son_p(uyd(d + 1)); adimlar[nrow(adimlar) + 1, ] <- list(d + 1L, pp)
      if (pp >= alfa) break
      d <- d + 1
    }
  } else {
    d <- en_yuksek
    repeat {
      pp <- son_p(uyd(d)); adimlar[nrow(adimlar) + 1, ] <- list(d, pp)
      if (pp < alfa || d == 1) break
      d <- d - 1
    }
  }
  m <- uyd(d)
  Xr <- stats::model.matrix(m)[, -1, drop = FALSE]
  ks <- if (ncol(Xr) > 1) { o <- eigen(stats::cor(Xr), only.values = TRUE)$values; max(o) / min(o) } else 1
  sonuc(yontem = sprintf("Polinom regresyon, derece seçimi (%s)", strateji), deger = d, istatistik_adi = "derece",
        varsayimlar = varsayim_denetle(m, alfa),
        yorum = sprintf(paste0("Seçilen derece %d (%s; adımlar: %s). Katsayılar: %s. Ham kuvvetlerin koşul sayısı %.1f%s. ",
                               "Polinomla veri aralığı dışına dışdeğerleme tehlikelidir; 2'den yüksek derece için konu gerekçesi gerekir."),
                        d, if (merkezle) "x merkezlendi" else "ham x", paste(sprintf("d=%d p=%.4f", adimlar$derece, adimlar$p_en_yuksek), collapse = "; "),
                        paste(signif(stats::coef(m), 5), collapse = ", "), ks,
                        if (ks > 1000) " (kötü koşullu; merkezle = TRUE önerilir)" else ""),
        ek = list(adimlar = adimlar, model = m, kosul_sayisi = ks, merkez = if (merkezle) mean(x) else 0))
}

#' Nitel değişkeni kukla (gösterge) değişkenlere çevirir
#'
#' a düzeyli değişken a - 1 adet 0 / 1 sütunla temsil edilir; kılavuz kategori tüm sütunlarda 0'dır.
#' Tek sütunda 0, 1, 2, 3 kodlamak ardışık kategoriler arası farkı eşit sayar, yapılmaz.
#' @param faktor Nitel değişken.
#' @param kilavuz Kılavuz (referans) kategori; NULL ise ilk düzey.
#' @param onek Sütun adı öneki.
#' @export
kukla_kodla <- function(faktor, kilavuz = NULL, onek = "") {
  if (anyNA(faktor)) stop("Nitel değişkende eksik değer var.", call. = FALSE)
  f <- factor(faktor)
  if (!is.null(kilavuz)) {
    if (!kilavuz %in% levels(f)) stop(sprintf("Kılavuz kategori %s düzeyler arasında yok.", kilavuz), call. = FALSE)
    f <- stats::relevel(f, ref = kilavuz)
  }
  if (nlevels(f) < 2) stop("En az iki düzey gerekir.", call. = FALSE)
  M <- sapply(levels(f)[-1], function(l) as.integer(f == l))
  if (is.null(dim(M))) M <- matrix(M, nrow = 1)
  colnames(M) <- paste0(onek, levels(f)[-1])
  attr(M, "kilavuz") <- levels(f)[1]
  M
}

alt_kume_olcutleri <- function(y, X, n, sigma2_tam, SST) {
  f <- stats::lm.fit(X, y)
  p <- ncol(X)
  SSres <- sum(f$residuals^2)
  h <- rowSums((X %*% solve(crossprod(X))) * X)
  c(p = p, R2 = 1 - SSres / SST, R2_duz = 1 - (SSres / (n - p)) / (SST / (n - 1)), MSres = SSres / (n - p),
    Cp = SSres / sigma2_tam - n + 2 * p, PRESS = sum((f$residuals / (1 - h))^2),
    AIC = n * log(SSres / n) + 2 * p, BIC = n * log(SSres / n) + p * log(n))
}

#' Değişken seçimi (Montgomery bölüm 10)
#'
#' "tum": bütün alt kümeler (en çok 15 aday) R², düzeltilmiş R², MSres, Mallows Cp, PRESS, AIC, BIC.
#' "ileri", "geri", "adimsal": kısmi F (t) p değerleriyle; giriş `alfa_gir`, çıkış `alfa_cik`.
#' @param model Tam model (formül + veri ya da lm); her terim bir aday.
#' @param veri Formül verildiyse veri.
#' @param yontem "tum", "ileri", "geri" ya da "adimsal".
#' @param alfa_gir,alfa_cik Giriş / çıkış anlamlılık düzeyleri.
#' @param eksik "hata" ya da "dusur".
#' @export
degisken_sec <- function(model, veri = NULL, yontem = "adimsal", alfa_gir = 0.05, alfa_cik = 0.10, eksik = "hata") {
  if (!yontem %in% c("tum", "ileri", "geri", "adimsal")) stop("yontem tum / ileri / geri / adimsal olmalı.", call. = FALSE)
  m <- model_al(model, veri, eksik)
  Xt <- stats::model.matrix(m)
  y <- stats::model.response(stats::model.frame(m))
  if (colnames(Xt)[1] != "(Intercept)") stop("Değişken seçimi kesenli model için yazıldı.", call. = FALSE)
  aday <- colnames(Xt)[-1]
  k <- length(aday); n <- length(y)
  SST <- sum((y - mean(y))^2)
  sigma2 <- sum(stats::residuals(m)^2) / (n - k - 1)
  pdeg <- function(secili, j) {
    X1 <- Xt[, c("(Intercept)", secili), drop = FALSE]
    f <- stats::lm.fit(X1, y)
    df <- n - ncol(X1)
    C <- solve(crossprod(X1))
    se <- sqrt(sum(f$residuals^2) / df * diag(C))
    tt <- f$coefficients / se
    2 * stats::pt(-abs(tt[j]), df)
  }
  if (yontem == "tum") {
    if (k > 15) stop("Tüm alt kümeler için en çok 15 aday (2^15 model).", call. = FALSE)
    altlar <- unlist(lapply(seq_len(k), function(s) utils::combn(aday, s, simplify = FALSE)), recursive = FALSE)
    tb <- do.call(rbind, lapply(altlar, function(a) alt_kume_olcutleri(y, Xt[, c("(Intercept)", a), drop = FALSE], n, sigma2, SST)))
    tb <- data.frame(degiskenler = vapply(altlar, paste, "", collapse = " + "), tb, stringsAsFactors = FALSE)
    sec_cp <- tb[which.min(abs(tb$Cp - tb$p) + 1e-6 * tb$p), ]
    sec_duz <- tb[which.max(tb$R2_duz), ]
    sec_press <- tb[which.min(tb$PRESS), ]
    secilen <- strsplit(sec_press$degiskenler, " + ", fixed = TRUE)[[1]]
    yorum <- sprintf(paste0("%d alt küme karşılaştırıldı. Düzeltilmiş R² en büyük: %s (%.3f). Cp ≈ p en küçük: %s (Cp = %.2f, p = %d). ",
                            "PRESS en küçük (tahmin gücü): %s. Ölçütler ayrışırsa konu bilgisi ve tanılar karar verir; seçimden sonra varsayımları yeniden denetleyin."),
                     nrow(tb), sec_duz$degiskenler, sec_duz$R2_duz, sec_cp$degiskenler, sec_cp$Cp, sec_cp$p, sec_press$degiskenler)
    return(sonuc(yontem = "Değişken seçimi: tüm alt kümeler", deger = secilen, istatistik_adi = "seçilen (PRESS)",
                 yorum = yorum, ek = list(tablo = tb[order(tb$p, -tb$R2), ], duzeltilmis_R2 = sec_duz$degiskenler,
                                          Cp = sec_cp$degiskenler, PRESS = sec_press$degiskenler)))
  }
  secili <- if (yontem == "geri") aday else character(0)
  iz <- character(0)
  for (adim in seq_len(4 * k + 4)) {
    degisti <- FALSE
    if (yontem %in% c("ileri", "adimsal")) {
      kalan <- setdiff(aday, secili)
      if (length(kalan)) {
        pp <- vapply(kalan, function(a) pdeg(c(secili, a), a), numeric(1))
        if (min(pp) < alfa_gir) {
          secili <- c(secili, names(which.min(pp))); iz <- c(iz, sprintf("+%s (p = %.4f)", names(which.min(pp)), min(pp))); degisti <- TRUE
        }
      }
    }
    if (yontem %in% c("geri", "adimsal") && length(secili)) {
      pp <- vapply(secili, function(a) pdeg(secili, a), numeric(1))
      if (max(pp) > alfa_cik) {
        cik <- names(which.max(pp))
        secili <- setdiff(secili, cik); iz <- c(iz, sprintf("-%s (p = %.4f)", cik, max(pp))); degisti <- TRUE
      }
    }
    if (!degisti) break
  }
  son <- if (length(secili)) alt_kume_olcutleri(y, Xt[, c("(Intercept)", secili), drop = FALSE], n, sigma2, SST) else NULL
  sonuc(yontem = sprintf("Değişken seçimi: %s (giriş %g, çıkış %g)", yontem, alfa_gir, alfa_cik),
        deger = secili, istatistik_adi = "seçilen değişkenler",
        yorum = sprintf("Adımlar: %s. Son model: %s%s. Adımsal yöntemler tek bir 'en iyi' modeli garanti etmez; tüm alt kümelerle (yontem = \"tum\") karşılaştırın.",
                        if (length(iz)) paste(iz, collapse = ", ") else "değişiklik yok",
                        if (length(secili)) paste(secili, collapse = " + ") else "yalnız kesen",
                        if (!is.null(son)) sprintf(" (R² = %.3f, düzeltilmiş R² = %.3f, Cp = %.2f)", son["R2"], son["R2_duz"], son["Cp"]) else ""),
        ek = list(adimlar = iz, olcutler = son))
}

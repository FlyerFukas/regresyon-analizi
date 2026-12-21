# Kitaptan model yöntemleri: genelleştirilmiş EKK, ağırlık kestirimi, spline, doğrulama,
# zaman serisi regresyonu, sağlam regresyon, ters kestirim, bootstrap, ölçüm hatası.

#' Genelleştirilmiş EKK (kitap 5.5.1)
#'
#' $Var(\varepsilon) = \sigma^2V$ biliniyorsa $\hat\beta = (X'V^{-1}X)^{-1}X'V^{-1}y$,
#' $Var(\hat\beta) = \sigma^2(X'V^{-1}X)^{-1}$, $\hat\sigma^2 = (y - X\hat\beta)'V^{-1}(y - X\hat\beta)/(n - p)$.
#' V köşegense ağırlıklı EKK'dir (w = 1/v_ii).
#' @param model Formül (veri ile) ya da lm (yalnız X ve y alınır).
#' @param V n × n pozitif tanımlı matris.
#' @param veri Formül verildiyse veri.
#' @param guven Güven düzeyi.
#' @export
genel_ekk <- function(model, V, veri = NULL, guven = 0.95) {
  m <- model_al(model, veri)
  X <- stats::model.matrix(m); y <- stats::model.response(stats::model.frame(m))
  n <- nrow(X); p <- ncol(X)
  if (!all(dim(V) == n)) stop("V n × n olmalı.", call. = FALSE)
  K <- chol(V)                       # V = K'K; P = (K')^-1 ile Py = PXβ + Pε, Var(Pε) = σ²I
  Xs <- backsolve(K, X, transpose = TRUE); ys <- backsolve(K, y, transpose = TRUE)
  f <- stats::lm.fit(Xs, ys)
  C <- solve(crossprod(Xs))
  s2 <- sum(f$residuals^2) / (n - p)
  b <- f$coefficients; se <- sqrt(s2 * diag(C))
  tk <- stats::qt(1 - (1 - guven) / 2, n - p)
  kt <- data.frame(terim = colnames(X), tahmin = b, se = se, t = b / se, p = 2 * stats::pt(-abs(b / se), n - p),
                   alt = b - tk * se, ust = b + tk * se)
  sonuc(yontem = "Genelleştirilmiş EKK", deger = stats::setNames(b, colnames(X)), istatistik_adi = "β̂_GEKK",
        yorum = sprintf("Dönüştürülmüş modelde (V^-1/2 ile) sıradan EKK: %s; σ̂² = %.4g. Bu kestirici, V doğruysa doğrusal yansız kestiriciler içinde en küçük varyanslıdır (Aitken / Gauss-Markov, kitap ek C.11).",
                        paste(sprintf("%s = %.4g (se %.3g)", colnames(X), b, se), collapse = ", "), s2),
        ek = list(katsayilar = kt, sigma2 = s2))
}

#' Ağırlıkların veriden kestirimi (kitap 5.5.3)
#'
#' EKK artıklarının mutlak değeri (σ'nın kestiricisi) uyum değerine ya da bir açıklayıcıya
#' regresyonlanır; $w_i = 1/\hat\sigma_i^2$. Sonra ağırlıklı EKK uydurulur.
#' @param model lm ya da formül.
#' @param veri Formül verildiyse veri.
#' @param karsi "uyum" (ŷ) ya da açıklayıcı adı.
#' @export
agirlik_kestir <- function(model, veri = NULL, karsi = "uyum") {
  m <- model_al(model, veri)
  e <- abs(stats::residuals(m))
  z <- if (karsi == "uyum") stats::fitted(m) else stats::model.frame(m)[[karsi]]
  if (is.null(z)) stop(sprintf("%s bulunamadı.", karsi), call. = FALSE)
  sh <- stats::fitted(stats::lm(e ~ z))
  if (any(sh <= 0)) stop("Kestirilen σ_i negatif / sıfır çıktı; başka bir değişkene karşı deneyin.", call. = FALSE)
  w <- 1 / sh^2
  mf <- stats::model.frame(m)
  ag <- coklu_regresyon(stats::formula(m), mf, agirlik = w)
  bp_once <- breusch_pagan(m)
  sonuc(yontem = "Kestirilmiş ağırlıklı EKK", deger = ag$ek$katsayilar$tahmin, istatistik_adi = "β̂_AEKK",
        varsayimlar = list(bp_once),
        yorum = sprintf("|e| ~ %s regresyonuyla σ_i kestirildi, w = 1/σ̂_i². AEKK katsayıları: %s (EKK: %s). Ağırlıklar kestirildiği için standart hatalar biraz iyimserdir; büyük örneklemde sorun azalır.",
                        if (karsi == "uyum") "ŷ" else karsi,
                        paste(signif(ag$ek$katsayilar$tahmin, 5), collapse = ", "), paste(signif(stats::coef(m), 5), collapse = ", ")),
        ek = list(agirlik = w, aekk = ag))
}

#' Parçalı polinom (spline) regresyon, kesik kuvvet tabanı (kitap 7.2.2)
#'
#' $y = \sum_{j=0}^{k}\beta_jx^j + \sum_i\beta_i(x - t_i)_+^k + \varepsilon$; düğümlerde k - 1. türeve kadar süreklidir.
#' Düğümlerin gerekliliği kısmi F ile sınanır (düğümsüz polinoma karşı).
#' @param x,y Veriler.
#' @param dugumler Düğüm noktaları.
#' @param derece Polinom derecesi (1 doğrusal, 3 kübik).
#' @param guven Güven düzeyi.
#' @export
spline_regresyon <- function(x, y, dugumler, derece = 3, guven = 0.95) {
  v <- vektor_hazirla(x, y)
  x <- v$x; y <- v$y
  B <- sapply(seq_len(derece), function(j) x^j)
  K <- sapply(dugumler, function(t) pmax(x - t, 0)^derece)
  Xs <- cbind(B, K)
  colnames(Xs) <- c(paste0("x", seq_len(derece)), paste0("dugum", seq_along(dugumler)))
  d <- data.frame(y = y, Xs)
  tam <- stats::lm(stats::reformulate(colnames(Xs), "y"), d)
  pol <- stats::lm(stats::reformulate(colnames(Xs)[seq_len(derece)], "y"), d)
  kf <- kismi_f_testi(tam, pol, guven = guven)
  sonuc(yontem = sprintf("Spline regresyon (derece %d, %d düğüm)", derece, length(dugumler)), deger = stats::coef(tam),
        istatistik_adi = "β̂", varsayimlar = varsayim_denetle(tam, 1 - guven),
        yorum = sprintf("R² = %.3f. Düğüm terimleri birlikte: F = %.3f, %s → %s. Düğüm sayısı az tutulmalı; her düğüm bir parametre harcar.",
                        summary(tam)$r.squared, kf$deger, p_metni(kf$p),
                        if (kf$p < 1 - guven) "eğim / eğrilik düğümlerde değişiyor, spline gerekli" else "tek polinom yeterli"),
        ek = list(model = tam, dugum_testi = kf))
}

#' Veri bölme ve k-katlı çapraz doğrulama (kitap 11.2.3)
#'
#' Kestirim kümesinde uydurulan modelin doğrulama kümesindeki tahmin hatası ve tahmin R²'si;
#' ayrıca k-katlı CV ve PRESS (bir dışarıda bırakma). Model katsayıları da iki kümede karşılaştırılır.
#' @param model Formül (veri ile).
#' @param veri data.frame.
#' @param oran Kestirim kümesi oranı.
#' @param k Çapraz doğrulama kat sayısı.
#' @param tohum Rastgele bölme için tohum.
#' @export
dogrulama <- function(model, veri, oran = 0.7, k = 5, tohum = 1) {
  if (!inherits(model, "formula")) stop("Doğrulama için formül ve veri verin.", call. = FALSE)
  h <- cerceve_hazirla(model, veri)
  d <- h$veri; n <- nrow(d)
  eski <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (!is.null(eski)) assign(".Random.seed", eski, envir = globalenv()))
  set.seed(tohum)
  ki <- sample(n, round(oran * n))
  mk <- stats::lm(model, d[ki, , drop = FALSE])
  yv <- stats::model.response(stats::model.frame(model, d[-ki, , drop = FALSE]))
  tahmin <- stats::predict(mk, d[-ki, , drop = FALSE])
  MSE_dog <- mean((yv - tahmin)^2)
  R2_dog <- 1 - sum((yv - tahmin)^2) / sum((yv - mean(yv))^2)
  katlar <- sample(rep_len(seq_len(k), n))
  cv <- sum(vapply(seq_len(k), function(j) {
    mj <- stats::lm(model, d[katlar != j, , drop = FALSE])
    yj <- stats::model.response(stats::model.frame(model, d[katlar == j, , drop = FALSE]))
    sum((yj - stats::predict(mj, d[katlar == j, , drop = FALSE]))^2)
  }, numeric(1))) / n
  tam <- stats::lm(model, d)
  press <- sum((stats::residuals(tam) / (1 - stats::hatvalues(tam)))^2)
  MSres <- sum(stats::residuals(tam)^2) / stats::df.residual(tam)
  sonuc(yontem = "Model doğrulama (veri bölme, k-katlı CV, PRESS)", deger = R2_dog, istatistik_adi = "doğrulama R²'si",
        yorum = sprintf(paste0("Kestirim kümesi %d, doğrulama %d gözlem. Doğrulama MSE = %.4g (tam modelin MSres'i %.4g), doğrulama R² = %.3f (uydurma R² %.3f). ",
                               "%d-katlı CV MSE = %.4g; PRESS/n = %.4g. Doğrulama hatası MSres'ten belirgin büyükse model yeni veriye iyi genellenmiyor."),
                        length(ki), n - length(ki), MSE_dog, MSres, R2_dog, summary(tam)$r.squared, k, cv, press / n),
        ek = list(MSE_dogrulama = MSE_dog, CV_MSE = cv, PRESS = press, katsayi_kestirim = stats::coef(mk), katsayi_tam = stats::coef(tam)))
}

#' Cochrane-Orcutt: birinci derece otokorelasyonlu hatalarla regresyon (kitap 14.3)
#'
#' $\hat\rho = \sum e_te_{t-1}/\sum e_t^2$; $y_t' = y_t - \hat\rho y_{t-1}$, $x_t' = x_t - \hat\rho x_{t-1}$ ile
#' EKK; kesen $\beta_0' /(1 - \hat\rho)$'ya geri çevrilir. ρ yakınsayana kadar yinelenir.
#' @param model Formül (veri ile; satırlar zaman sırasında) ya da lm.
#' @param veri data.frame.
#' @param tolerans,en_cok Yakınsama ayarları.
#' @export
cochrane_orcutt <- function(model, veri = NULL, tolerans = 1e-8, en_cok = 100) {
  m <- model_al(model, veri)
  X <- stats::model.matrix(m); y <- stats::model.response(stats::model.frame(m))
  if (colnames(X)[1] != "(Intercept)") stop("Kesenli model gerekir.", call. = FALSE)
  n <- length(y)
  b <- stats::coef(m); rho <- 0
  for (i in seq_len(en_cok)) {
    e <- drop(y - X %*% b)
    yeni <- sum(e[-1] * e[-n]) / sum(e[-n]^2)
    ys <- y[-1] - yeni * y[-n]; Xs <- X[-1, , drop = FALSE] - yeni * X[-n, , drop = FALSE]
    f <- stats::lm.fit(Xs, ys)
    b <- f$coefficients
    if (abs(yeni - rho) < tolerans) { rho <- yeni; break }
    rho <- yeni
  }
  df <- (n - 1) - ncol(X)
  s2 <- sum(f$residuals^2) / df
  se <- sqrt(s2 * diag(solve(crossprod(Xs))))
  d_sonra <- sum(diff(f$residuals)^2) / sum(f$residuals^2)
  sonuc(yontem = "Cochrane-Orcutt (AR(1) hatalar)", deger = stats::setNames(b, colnames(X)), se = stats::setNames(se, colnames(X)),
        istatistik_adi = "β̂",
        yorum = sprintf("ρ̂ = %.4f (%d yineleme). Katsayılar: %s. Dönüştürülmüş modelin Durbin-Watson d'si %.3f (EKK'de %.3f). Otokorelasyon görmezden gelinirse EKK standart hataları (pozitif ρ'da) küçük çıkar ve katsayılar olduğundan anlamlı görünür.",
                        rho, i, paste(sprintf("%s = %.4g (se %.3g)", colnames(X), b, se), collapse = ", "),
                        d_sonra, attr(durbin_watson(m, TRUE), "istatistik")),
        ek = list(rho = rho, yineleme = i, df = df, sigma2 = s2, d_sonra = d_sonra))
}

#' Sağlam (M-kestirici) regresyon, yinelemeli yeniden ağırlıklandırma (kitap 15.1.2)
#'
#' Ölçek $s = \text{medyan}|e_i - \text{medyan}(e)|/0{,}6745$ (kitap; `merkez = FALSE` ile medyan|e_i|/0,6745, rlm tanımı); Huber ψ (t = 1,345) ya da Tukey bisquare
#' (c = 4,685) ağırlıklarıyla AEKK yinelenir. Aykırı gözlemlerin ağırlığı düşer, silinmez.
#' `merkez = FALSE` iken `MASS::rlm` ile aynı kestirimleri verir.
#' @param model Formül (veri ile) ya da lm.
#' @param veri data.frame.
#' @param psi "huber" ya da "bisquare".
#' @param merkez Ölçekte artıkların medyanı çıkarılsın mı (kitap: TRUE).
#' @param en_cok,tolerans Yineleme ayarları.
#' @export
saglam_regresyon <- function(model, veri = NULL, psi = "huber", merkez = TRUE, en_cok = 200, tolerans = 1e-10) {
  if (!psi %in% c("huber", "bisquare")) stop("psi \"huber\" ya da \"bisquare\" olmalı.", call. = FALSE)
  m <- model_al(model, veri)
  X <- stats::model.matrix(m); y <- stats::model.response(stats::model.frame(m))
  b <- if (psi == "bisquare") saglam_regresyon(m, psi = "huber", merkez = merkez)$deger else stats::coef(m)
  agir <- function(u) if (psi == "huber") pmin(1, 1.345 / abs(u)) else ifelse(abs(u) < 4.685, (1 - (u / 4.685)^2)^2, 0)
  for (i in seq_len(en_cok)) {
    e <- drop(y - X %*% b)
    s <- stats::median(abs(e - if (merkez) stats::median(e) else 0)) / 0.6745
    w <- agir(e / s)
    yeni <- stats::lm.wfit(X, y, w)$coefficients
    if (max(abs(yeni - b)) < tolerans * max(1, abs(b))) { b <- yeni; break }
    b <- yeni
  }
  dusuk <- which(w < 0.5)
  sonuc(yontem = sprintf("Sağlam regresyon (M, %s)", psi), deger = stats::setNames(b, colnames(X)), istatistik_adi = "β̂_M",
        yorum = sprintf("M-kestirimleri: %s (EKK: %s). Ağırlığı 0,5'in altına düşen gözlemler: %s. EKK ile büyük fark, sonucun birkaç aykırı gözleme bağlı olduğunu gösterir.",
                        paste(signif(b, 5), collapse = ", "), paste(signif(stats::coef(m), 5), collapse = ", "),
                        if (length(dusuk)) paste(rownames(X)[dusuk], collapse = ", ") else "yok"),
        ek = list(agirlik = w, olcek = s, yineleme = i))
}

#' Ters kestirim (kalibrasyon) (kitap 15.3)
#'
#' Gözlenen y0 için $\hat x_0 = (y_0 - \hat\beta_0)/\hat\beta_1$; güven aralığı
#' $|y_0 - \hat\beta_0 - \hat\beta_1x| \le t\,\hat\sigma\sqrt{1 + 1/n + (x - \bar x)^2/S_{xx}}$ eşitsizliğini
#' sağlayan x'lerdir (Fieller türü; ikinci derece denklemin kökleri).
#' @param s basit_regresyon sonucu.
#' @param y0 Gözlenen yanıt.
#' @export
ters_kestirim <- function(s, y0) {
  e <- s$ek; b0 <- e$kesen; b1 <- s$deger
  t2s2 <- e$t_kritik^2 * e$MSres
  A <- b1^2 - t2s2 / e$Sxx
  B <- -2 * (b1 * (y0 - b0) - t2s2 * e$xbar / e$Sxx)
  C <- (y0 - b0)^2 - t2s2 * (1 + 1 / e$n + e$xbar^2 / e$Sxx)
  disk <- B^2 - 4 * A * C
  x0 <- (y0 - b0) / b1
  ga <- if (A > 0 && disk > 0) sort((-B + c(-1, 1) * sqrt(disk)) / (2 * A)) else c(-Inf, Inf)
  sonuc(yontem = "Ters kestirim (kalibrasyon)", deger = x0, guven_araligi = ga, guven_duzeyi = s$guven_duzeyi,
        istatistik_adi = "x̂0",
        yorum = if (A > 0) sprintf("y0 = %g için x̂0 = %.4g; %s aralık [%.4g, %.4g]. Aralık x̂0'a göre simetrik değildir; eğim ne kadar belirsizse o kadar geniştir.",
                                   y0, x0, yuzde(s$guven_duzeyi), ga[1], ga[2])
                else "Eğim sıfırdan anlamlı ayrışmıyor: ters kestirim aralığı sınırsız; kalibrasyon için daha güçlü bir ilişki gerekir.",
        ek = list(A = A))
}

#' Regresyonda bootstrap güven aralıkları (kitap 15.4)
#'
#' "artik": sabit X, artıklar yerine koyarak yeniden örneklenir; "durum": (x, y) satırları
#' yeniden örneklenir (rastgele X ya da değişen varyansta daha güvenli). Yüzdelik aralıklar.
#' @param model Formül (veri ile) ya da lm.
#' @param veri data.frame.
#' @param B Tekrar sayısı.
#' @param tur "artik" ya da "durum".
#' @param guven Güven düzeyi.
#' @param tohum Tohum.
#' @export
bootstrap_regresyon <- function(model, veri = NULL, B = 2000, tur = "artik", guven = 0.95, tohum = 1) {
  if (!tur %in% c("artik", "durum")) stop("tur \"artik\" ya da \"durum\" olmalı.", call. = FALSE)
  m <- model_al(model, veri)
  X <- stats::model.matrix(m); y <- stats::model.response(stats::model.frame(m))
  n <- nrow(X); yh <- stats::fitted(m); e <- stats::residuals(m)
  eski <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (!is.null(eski)) assign(".Random.seed", eski, envir = globalenv()))
  set.seed(tohum)
  bs <- replicate(B, {
    if (tur == "artik") stats::lm.fit(X, yh + sample(e, n, replace = TRUE))$coefficients
    else { i <- sample(n, n, replace = TRUE); stats::lm.fit(X[i, , drop = FALSE], y[i])$coefficients }
  })
  bs <- matrix(bs, nrow = ncol(X), dimnames = list(colnames(X), NULL))
  a <- (1 - guven) / 2
  tb <- data.frame(terim = colnames(X), tahmin = stats::coef(m), se_boot = apply(bs, 1, stats::sd, na.rm = TRUE),
                   alt = apply(bs, 1, stats::quantile, a, na.rm = TRUE), ust = apply(bs, 1, stats::quantile, 1 - a, na.rm = TRUE),
                   se_ekk = sqrt(diag(stats::vcov(m))))
  sonuc(yontem = sprintf("Bootstrap (%s yeniden örnekleme, B = %d)", tur, B), deger = tb$se_boot, istatistik_adi = "bootstrap se",
        guven_duzeyi = guven,
        yorum = sprintf("Yüzdelik aralıklar: %s. Bootstrap se'si EKK se'sinden belirgin farklıysa normallik / sabit varyans varsayımları şüphelidir.",
                        paste(sprintf("%s [%.4g, %.4g]", tb$terim, tb$alt, tb$ust), collapse = "; ")),
        ek = list(tablo = tb, ornekler = bs))
}

#' Açıklayıcıdaki ölçüm hatasının etkisi (kitap 15.2.1)
#'
#' x hatalı ölçülürse (x = ξ + δ) EKK eğimi sıfıra doğru küçülür: $E(\hat\beta_1) \approx \beta_1\,
#' \sigma_\xi^2/(\sigma_\xi^2 + \sigma_\delta^2)$. Ölçüm hatası varyansı biliniyorsa düzeltilmiş eğim
#' $\hat\beta_1/\lambda$, $\lambda = (s_x^2 - \sigma_\delta^2)/s_x^2$.
#' @param s basit_regresyon sonucu.
#' @param hata_varyansi Ölçüm hatasının varyansı σ_δ².
#' @export
olcum_hatasi_duzelt <- function(s, hata_varyansi) {
  sx2 <- s$ek$Sxx / (s$ek$n - 1)
  lam <- (sx2 - hata_varyansi) / sx2
  if (lam <= 0) stop("Ölçüm hatası varyansı x'in gözlenen varyansından küçük olmalı.", call. = FALSE)
  sonuc(yontem = "Ölçüm hatası için eğim düzeltmesi", deger = s$deger / lam, istatistik_adi = "düzeltilmiş β̂1",
        yorum = sprintf("Güvenilirlik oranı λ = %.3f: EKK eğimi %.4g gerçek eğimin yaklaşık %%%.0f'i; düzeltilmiş eğim %.4g. Berkson durumunda (x hedeflenen değer, gerçekleşen değer saçılıyor) eğim yanlı değildir, düzeltme yapılmaz.",
                        lam, s$deger, 100 * lam, s$deger / lam),
        ek = list(lambda = lam))
}

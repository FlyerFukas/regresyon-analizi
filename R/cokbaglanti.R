# Çoklu doğrusal bağlantı: saptama ve giderme (Montgomery bölüm 9).

# Birim uzunluk ölçekleme (Montgomery 3.9): sütun ortalamadan arındırılıp √S_jj'ye bölünür;
# böylece W'W korelasyon matrisidir.
birim_uzunluk <- function(X) {
  Xc <- sweep(X, 2, colMeans(X))
  s <- sqrt(colSums(Xc^2))
  list(W = sweep(Xc, 2, s, "/"), s = s, ort = colMeans(X))
}

aciklayicilar <- function(X) {
  X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  sabit <- apply(X, 2, function(v) stats::var(v) < 1e-30)
  if (any(sabit)) stop(sprintf("Sabit sütun: %s.", paste(colnames(X)[sabit], collapse = ", ")), call. = FALSE)
  X
}

#' Varyans şişme değerleri
#'
#' $VIF_j = 1/(1 - R_j^2)$ = korelasyon matrisinin tersinin köşegeni.
#' @param X Model matrisi (kesen sütunu varsa atılır).
#' @export
vif_hesapla <- function(X) {
  X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  if (ncol(X) < 2) return(stats::setNames(rep(1, ncol(X)), colnames(X)))
  R <- stats::cor(X)
  stats::setNames(diag(solve(R)), colnames(X))
}

#' Çoklu bağlantının saptanması
#'
#' Korelasyon matrisi, VIF ve tolerans, $X'X$'in (korelasyon biçiminde) özdeğerleri,
#' koşul sayısı $\lambda_{max}/\lambda_{min}$ ve koşul endeksleri, Belsley koşul endeksleri
#' (birim uzunluklu, kesenli X'in tekil değerleri) ve varyans ayrışım oranları.
#' @param model lm ya da formül.
#' @param veri Formül verildiyse veri.
#' @return sonuc: deger = en büyük VIF.
#' @export
cok_baglanti <- function(model, veri = NULL) {
  m <- model_al(model, veri)
  Xt <- stats::model.matrix(m)
  X <- aciklayicilar(Xt)
  if (ncol(X) < 2) stop("Çoklu bağlantı için en az iki açıklayıcı gerekir.", call. = FALSE)
  R <- stats::cor(X)
  vif <- diag(solve(R))
  oz <- eigen(R, symmetric = TRUE)
  ks <- max(oz$values) / min(oz$values)
  endeks <- max(oz$values) / oz$values
  # Belsley: kesen dahil sütunlar birim uzunluğa (ortalamadan arındırmadan) ölçeklenir.
  Z <- sweep(Xt, 2, sqrt(colSums(Xt^2)), "/")
  sv <- svd(Z)
  eta <- max(sv$d) / sv$d
  phi <- sweep(sv$v^2, 2, sv$d^2, "/")
  pi_oran <- t(sweep(phi, 1, rowSums(phi), "/"))
  dimnames(pi_oran) <- list(sprintf("boyut%d (η = %.1f)", seq_along(eta), eta), colnames(Xt))
  sorunlu <- which(eta > 30)
  kar <- if (length(sorunlu)) {
    paste(vapply(sorunlu, function(i) paste(colnames(Xt)[pi_oran[i, ] > 0.5], collapse = " + "), ""), collapse = "; ")
  } else ""
  ks_yorum <- if (ks < 100) "ciddi sorun yok" else if (ks <= 1000) "orta-güçlü çoklu bağlantı" else "ciddi çoklu bağlantı"
  yorum <- sprintf(paste0("En büyük VIF = %.2f (%s)%s. Koşul sayısı λmax/λmin = %.1f: %s. ",
                          "Belsley en büyük koşul endeksi = %.1f%s.%s"),
                   max(vif), names(vif)[which.max(vif)],
                   if (any(vif > 10)) sprintf("; VIF > 10 olanlar: %s, bu katsayıların varyansı bağlantı yüzünden %.0f kata kadar şişmiş", paste(names(vif)[vif > 10], collapse = ", "), max(vif)) else ", tümü ≤ 10",
                   ks, ks_yorum, max(eta), if (max(eta) > 30) " > 30, ciddi" else " ≤ 30",
                   if (nzchar(kar)) sprintf(" Bağlantıya karışan değişkenler (varyans oranı > 0,5): %s.", kar) else "")
  sonuc(yontem = "Çoklu bağlantı tanıları", deger = max(vif), istatistik_adi = "en büyük VIF",
        varsayimlar = list(varsayim("Çoklu bağlantı yok", max(vif) <= 10 && ks < 1000,
                                    sprintf("VIF en büyük %.2f, koşul sayısı %.1f.", max(vif), ks),
                                    "Ek veri toplayın, değişken eleyin (degisken_sec), ridge (ridge_regresyon) ya da temel bileşenler regresyonu (tbr_regresyon) kullanın.")),
        yorum = yorum,
        ek = list(korelasyon = R, vif = vif, tolerans = 1 / vif, ozdegerler = oz$values, ozvektorler = oz$vectors,
                  kosul_sayisi = ks, kosul_endeksleri = endeks, belsley_endeksleri = eta, varyans_oranlari = pi_oran))
}

ridge_coz <- function(W, yc, k) solve(crossprod(W) + k * diag(ncol(W)), crossprod(W, yc))

#' Ridge regresyon (Montgomery 9.5.3)
#'
#' Birim uzunluk ölçekli (korelasyon biçimi) X ile $\hat\beta_R = (W'W + kI)^{-1}W'y$; katsayılar
#' özgün ölçeğe geri çevrilir. k verilmezse Hoerl-Kennard-Baldwin: $k = p\hat\sigma^2/\hat b'\hat b$
#' (EKK'nin standart ölçekli kestirimleriyle). `k` vektörse ridge izi döner.
#' @param model lm ya da formül.
#' @param veri Formül verildiyse veri.
#' @param k Yanlılık sabiti (≥ 0) ya da "hkb".
#' @export
ridge_regresyon <- function(model, veri = NULL, k = "hkb") {
  m <- model_al(model, veri)
  X <- aciklayicilar(stats::model.matrix(m))
  y <- stats::model.response(stats::model.frame(m))
  b <- birim_uzunluk(X)
  W <- b$W
  yc <- y - mean(y)
  sy <- sqrt(sum(yc^2))
  ys <- yc / sy
  p <- ncol(W); n <- length(y)
  b_ekk <- drop(solve(crossprod(W), crossprod(W, ys)))
  s2 <- sum((ys - W %*% b_ekk)^2) / (n - p - 1)
  hkb <- p * s2 / sum(b_ekk^2)
  kler <- if (identical(k, "hkb")) hkb else as.numeric(k)
  if (any(kler < 0)) stop("k negatif olamaz.", call. = FALSE)
  iz <- vapply(kler, function(kk) drop(ridge_coz(W, ys, kk)), numeric(p))
  iz <- matrix(iz, nrow = p, dimnames = list(colnames(X), NULL))
  orj <- function(bs) {
    beta <- bs * sy / b$s
    c("(Intercept)" = mean(y) - sum(beta * b$ort), beta)
  }
  sec <- iz[, ncol(iz)]
  katsayi <- orj(sec)
  yhat <- drop(cbind(1, X) %*% katsayi)
  SSres <- sum((y - yhat)^2)
  R2 <- 1 - SSres / sum(yc^2)
  vif_r <- diag(solve(crossprod(W) + kler[length(kler)] * diag(p)) %*% crossprod(W) %*% solve(crossprod(W) + kler[length(kler)] * diag(p)))
  sonuc(yontem = "Ridge regresyon", deger = katsayi, istatistik_adi = "β̂_R",
        yorum = sprintf(paste0("k = %.4g ile ridge katsayıları: %s. R² = %.3f (EKK R² = %.3f). Ridge katsayıları yanlıdır ama varyansları ",
                               "küçüktür; ridge VIF'leri en büyük %.2f (EKK'de %.2f). k, ridge izinin kararlı hâle geldiği en küçük değer olmalı."),
                        kler[length(kler)], paste(sprintf("%s = %.4g", names(katsayi), katsayi), collapse = ", "),
                        R2, summary(m)$r.squared, max(vif_r), max(vif_hesapla(X))),
        ek = list(k = kler, k_hkb = hkb, iz = iz, standart_katsayilar = sec, ekk_standart = b_ekk, SSres = SSres,
                  R2 = R2, ridge_vif = vif_r))
}

#' Temel bileşenler regresyonu (Montgomery 9.5.4)
#'
#' Korelasyon biçimindeki X'in özvektörleriyle döndürülür, küçük özdeğerli bileşenler atılır.
#' @param model lm ya da formül.
#' @param veri Formül verildiyse veri.
#' @param bilesen Tutulacak bileşen sayısı; NULL ise özdeğeri λmax/1000'den büyük olanlar.
#' @export
tbr_regresyon <- function(model, veri = NULL, bilesen = NULL) {
  m <- model_al(model, veri)
  X <- aciklayicilar(stats::model.matrix(m))
  y <- stats::model.response(stats::model.frame(m))
  b <- birim_uzunluk(X)
  yc <- y - mean(y); sy <- sqrt(sum(yc^2)); ys <- yc / sy
  oz <- eigen(crossprod(b$W), symmetric = TRUE)
  if (is.null(bilesen)) bilesen <- sum(oz$values > max(oz$values) / 1000)
  if (bilesen < 1 || bilesen > ncol(X)) stop("bilesen 1 ile açıklayıcı sayısı arasında olmalı.", call. = FALSE)
  Z <- b$W %*% oz$vectors
  alfa <- drop(crossprod(Z, ys)) / oz$values
  alfa[-seq_len(bilesen)] <- 0
  bs <- drop(oz$vectors %*% alfa)
  beta <- bs * sy / b$s
  katsayi <- c("(Intercept)" = mean(y) - sum(beta * b$ort), stats::setNames(beta, colnames(X)))
  yhat <- drop(cbind(1, X) %*% katsayi)
  R2 <- 1 - sum((y - yhat)^2) / sum(yc^2)
  sonuc(yontem = "Temel bileşenler regresyonu", deger = katsayi, istatistik_adi = "β̂_TB",
        yorum = sprintf("%d / %d bileşen tutuldu (atılan özdeğerler: %s). R² = %.3f. Atılan bileşenler çoklu bağlantının yönleridir; katsayılar yanlı ama kararlıdır.",
                        bilesen, ncol(X), if (bilesen < ncol(X)) paste(signif(oz$values[-seq_len(bilesen)], 3), collapse = ", ") else "yok", R2),
        ek = list(ozdegerler = oz$values, bilesen = bilesen, R2 = R2))
}

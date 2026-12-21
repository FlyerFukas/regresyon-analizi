# Regresyon varsayımlarının denetimi.
# Her denetim bir "varsayim" döndürür; saglandi = NA veriyle sınanamaz demektir.

#' Shapiro-Wilk ile normallik
#' @param x Sayısal vektör (genelde artıklar).
#' @param alfa Anlamlılık düzeyi.
#' @param ad Rapor adı.
#' @export
normallik <- function(x, alfa = 0.05, ad = "Normallik") {
  n <- length(x)
  if (n < 3) return(varsayim(ad, NA, sprintf("n = %d < 3, Shapiro-Wilk uygulanamaz.", n)))
  if (n > 5000) return(varsayim(ad, NA, "n > 5000; Shapiro-Wilk uygulanamaz. Büyük n'de t / F testleri normallik olmadan da yaklaşık geçerlidir; normal olasılık grafiğine bakın."))
  if (diff(range(x)) < 1e-12 * max(1, abs(x))) return(varsayim(ad, NA, "Tüm değerler eşit (artıklar sıfır: tam uyum)."))
  t <- stats::shapiro.test(x)
  ok <- t$p.value >= alfa
  varsayim(ad, ok, sprintf("Shapiro-Wilk W = %.4f, p = %.4f (n = %d).", t$statistic, t$p.value, n),
           if (ok) "" else "y'ye dönüşüm (donusum_oner), sağlam regresyon (MASS::rlm) ya da bootstrap aralıkları deneyin.")
}

#' Breusch-Pagan (Koenker, student türü) sabit varyans testi
#'
#' e² yardımcı regresyonla açıklayıcılara bağlanır; LM = n·R²_yardımcı ~ χ²(p - 1).
#' `lmtest::bptest(model)` varsayılanıyla aynı.
#' @param model lm.
#' @param alfa Anlamlılık düzeyi.
#' @return varsayim (ek bilgi `istatistik`, `p` özniteliklerinde).
#' @export
breusch_pagan <- function(model, alfa = 0.05) {
  X <- stats::model.matrix(model)
  e <- stats::residuals(model)
  w <- stats::weights(model)
  if (!is.null(w)) e <- e * sqrt(w)
  if (ncol(X) < 2) return(varsayim("Sabit varyans", NA, "Açıklayıcı yok; Breusch-Pagan uygulanamaz."))
  u <- e^2
  if (stats::var(u) < 1e-30) return(varsayim("Sabit varyans", NA, "Artıklar sıfır (tam uyum)."))
  yard <- stats::lm.fit(X, u)
  R2 <- 1 - sum(yard$residuals^2) / sum((u - mean(u))^2)
  LM <- length(u) * R2
  df <- ncol(X) - 1
  p <- stats::pchisq(LM, df, lower.tail = FALSE)
  ok <- p >= alfa
  v <- varsayim("Sabit varyans", ok, sprintf("Breusch-Pagan (Koenker) LM = %.4f, sd = %d, p = %.4f.", LM, df, p),
                if (ok) "" else "Varyansı ortalamaya göre dengeleyen dönüşüm (donusum_oner; √y, ln y, 1/y) ya da ağırlıklı EKK (agirlik =) kullanın; artık-uyum grafiğinde huni biçimine bakın.")
  attr(v, "istatistik") <- LM; attr(v, "p") <- p
  v
}

#' Durbin-Watson istatistiği
#'
#' $d = \sum (e_t - e_{t-1})^2 / \sum e_t^2$. p değeri $\hat\rho = 1 - d/2$ için
#' $\sqrt n\,\hat\rho \sim N(0,1)$ yaklaşımıyla (iki yönlü). Gözlem sırası zaman sırası değilse
#' karar verilmez (NA).
#' @param model lm.
#' @param zaman_sirali Satır sırası zaman sırası mı?
#' @param alfa Anlamlılık düzeyi.
#' @export
durbin_watson <- function(model, zaman_sirali = FALSE, alfa = 0.05) {
  e <- stats::residuals(model)
  n <- length(e)
  d <- sum(diff(e)^2) / sum(e^2)
  rho <- 1 - d / 2
  p <- 2 * stats::pnorm(-abs(sqrt(n) * rho))
  aciklama <- sprintf("Durbin-Watson d = %.4f (ρ̂ ≈ %.3f, yaklaşık p = %.4f).", d, rho, p)
  v <- if (!zaman_sirali) {
    varsayim("Bağımsızlık (hataların ilişkisizliği)", NA,
             paste(aciklama, "Satır sırası zaman sırası olarak işaretlenmedi; karar verilmedi (zaman_sirali = TRUE)."),
             "Veri zaman sıralıysa zaman_sirali = TRUE ile yeniden denetleyin.")
  } else {
    ok <- p >= alfa
    varsayim("Bağımsızlık (hataların ilişkisizliği)", ok, aciklama,
             if (ok) "" else if (rho > 0) "Pozitif otokorelasyon: zaman serisi regresyonu (Cochrane-Orcutt / GLS) ya da gecikmeli değişken ekleyin."
                             else "Negatif otokorelasyon: model kurgusunu (fark alma, aşırı düzeltme) gözden geçirin.")
  }
  attr(v, "istatistik") <- d; attr(v, "p") <- p
  v
}

#' Ramsey RESET doğrusallık (fonksiyon biçimi) testi
#'
#' ŷ² ve ŷ³ modele eklenir, kısmi F ile sınanır; `lmtest::resettest(model)` ile aynı.
#' @param model lm.
#' @param alfa Anlamlılık düzeyi.
#' @export
reset_testi <- function(model, alfa = 0.05) {
  X <- stats::model.matrix(model)
  y <- stats::model.response(stats::model.frame(model))
  w <- stats::weights(model)
  yh <- stats::fitted(model)
  if (ncol(X) < 2 || stats::var(yh) < 1e-30) return(varsayim("Doğrusallık (fonksiyon biçimi)", NA, "Uygulanamaz: açıklayıcı yok."))
  Z <- cbind(X, yh^2, yh^3)
  sw <- if (is.null(w)) rep(1, length(y)) else sqrt(w)
  f0 <- stats::lm.fit(X * sw, y * sw); f1 <- stats::lm.fit(Z * sw, y * sw)
  q <- f1$rank - f0$rank
  df2 <- length(y) - f1$rank
  if (q < 1 || df2 < 3) return(varsayim("Doğrusallık (fonksiyon biçimi)", NA, sprintf("RESET için artık serbestlik derecesi yetersiz (%d < 3); artık-uyum grafiğine bakın.", df2)))
  ss0 <- sum(f0$residuals^2); ss1 <- sum(f1$residuals^2)
  Fh <- ((ss0 - ss1) / q) / (ss1 / df2)
  p <- stats::pf(Fh, q, df2, lower.tail = FALSE)
  ok <- p >= alfa
  v <- varsayim("Doğrusallık (fonksiyon biçimi)", ok, sprintf("RESET F = %.4f (%d, %d), p = %.4f.", Fh, q, df2, p),
                if (ok) "" else "Eğrisellik var: polinom terim (polinom_sec), dönüşüm (ln, 1/x) ya da etkileşim ekleyin; artık-uyum grafiğinde U biçimine bakın.")
  attr(v, "istatistik") <- Fh; attr(v, "p") <- p
  v
}

#' Bir regresyon modelinin bütün varsayımlarını denetler
#'
#' Doğrusallık (RESET), normallik (Shapiro), sabit varyans (Breusch-Pagan), bağımsızlık
#' (Durbin-Watson), çoklu bağlantı (VIF ≤ 10), yeterli gözlem (n - p ≥ 10), baskın gözlem
#' (Cook D ≤ 1).
#' @param model lm nesnesi.
#' @param alfa Anlamlılık düzeyi.
#' @param zaman_sirali Satır sırası zaman sırası mı?
#' @return varsayim listesi.
#' @export
varsayim_denetle <- function(model, alfa = 0.05, zaman_sirali = FALSE) {
  e <- stats::residuals(model)
  w <- stats::weights(model)
  if (!is.null(w)) e <- e * sqrt(w)
  n <- length(e); p <- length(stats::coef(model))
  vs <- list(reset_testi(model, alfa), normallik(e, alfa, "Normallik (artıklar)"), breusch_pagan(model, alfa),
             durbin_watson(model, zaman_sirali, alfa))
  vif <- vif_hesapla(stats::model.matrix(model))
  vs[[length(vs) + 1]] <- if (length(vif) < 2) {
    varsayim("Çoklu bağlantı yok", NA, "Tek açıklayıcı; çoklu bağlantı söz konusu değil.")
  } else {
    ok <- max(vif) <= 10
    varsayim("Çoklu bağlantı yok", ok, sprintf("En büyük VIF = %.2f (%s).", max(vif), names(vif)[which.max(vif)]),
             if (ok) "" else "Ridge regresyon (ridge_regresyon), değişken eleme (degisken_sec) ya da temel bileşenler regresyonu; ayrıntı: cok_baglanti().")
  }
  serbest <- n - p
  vs[[length(vs) + 1]] <- varsayim("Yeterli gözlem", serbest >= 10,
                                   sprintf("n = %d, p = %d, artık sd = %d.", n, p, serbest),
                                   "Artık serbestlik derecesi 10'un altında: kestirimler ve testler kararsız; daha fazla veri toplayın ya da değişken sayısını azaltın.")
  cook <- stats::cooks.distance(model)
  cook <- cook[is.finite(cook)]
  vs[[length(vs) + 1]] <- if (!length(cook)) varsayim("Baskın gözlem yok", NA, "Cook uzaklığı hesaplanamadı (h = 1).") else {
    buyuk <- which(cook > 1)
    varsayim("Baskın gözlem yok", length(buyuk) == 0,
             if (length(buyuk)) sprintf("Cook D > 1 olan gözlem(ler): %s (en büyük %.3f).", paste(names(buyuk), collapse = ", "), max(cook))
             else sprintf("En büyük Cook D = %.3f ≤ 1.", max(cook)),
             "Gözlemi veri hatası açısından inceleyin; sonucu onsuz da raporlayın ya da sağlam regresyon (MASS::rlm) kullanın.")
  }
  vs
}

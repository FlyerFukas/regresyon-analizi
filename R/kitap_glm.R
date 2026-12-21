# Genelleştirilmiş doğrusal modeller (kitap bölüm 13, ek C.14) ve doğrusal olmayan regresyon (bölüm 12).
# Kestirim kendi IRLS / Gauss-Newton uygulamamızla; testlerde glm / nls ile birebir.

AILELER <- list(
  binom = list(bag = function(mu) log(mu / (1 - mu)), ters = function(eta) 1 / (1 + exp(-eta)),
               turev = function(mu) 1 / (mu * (1 - mu)), varyans = function(mu) mu * (1 - mu),
               sapma = function(y, mu) 2 * sum(ifelse(y > 0, y * log(y / mu), 0) + ifelse(y < 1, (1 - y) * log((1 - y) / (1 - mu)), 0))),
  poisson = list(bag = log, ters = exp, turev = function(mu) 1 / mu, varyans = function(mu) mu,
                 sapma = function(y, mu) 2 * sum(ifelse(y > 0, y * log(y / mu), 0) - (y - mu))))

#' GLM'nin yinelemeli yeniden ağırlıklandırılmış EKK ile kestirimi (kitap ek C.14.3)
#'
#' $z = \eta + (y - \mu)g'(\mu)$, $w = 1/[V(\mu)g'(\mu)^2]$, $\beta \leftarrow (X'WX)^{-1}X'Wz$.
#' Kanonik bağda bu, Newton-Raphson ile aynıdır.
#' @param X Model matrisi.
#' @param y Yanıt (binom için 0 / 1, Poisson için sayım).
#' @param aile "binom" ya da "poisson".
#' @param en_cok,tolerans Yineleme ayarları.
#' @return list(katsayi, kovaryans, mu, sapma, yineleme)
#' @export
glm_irls <- function(X, y, aile = "binom", en_cok = 50, tolerans = 1e-10) {
  a <- AILELER[[aile]]
  if (is.null(a)) stop("aile \"binom\" ya da \"poisson\" olmalı.", call. = FALSE)
  mu <- if (aile == "binom") (y + 0.5) / 2 else y + 0.1
  eta <- a$bag(mu)
  sapma <- Inf
  for (i in seq_len(en_cok)) {
    gp <- a$turev(mu)
    z <- eta + (y - mu) * gp
    w <- 1 / (a$varyans(mu) * gp^2)
    f <- stats::lm.wfit(X, z, w)
    b <- f$coefficients
    eta <- drop(X %*% b); mu <- a$ters(eta)
    yeni <- a$sapma(y, mu)
    if (abs(yeni - sapma) < tolerans * (abs(yeni) + 0.1)) { sapma <- yeni; break }
    sapma <- yeni
  }
  w <- 1 / (a$varyans(mu) * a$turev(mu)^2)
  kov <- solve(crossprod(X * sqrt(w)))
  list(katsayi = stats::setNames(b, colnames(X)), kovaryans = kov, mu = mu, sapma = sapma, yineleme = i, w = w)
}

glm_ortak <- function(formul, veri, aile, guven, eksik) {
  h <- cerceve_hazirla(formul, veri, eksik)
  mf <- stats::model.frame(formul, h$veri, na.action = stats::na.fail)
  X <- stats::model.matrix(formul, mf); y <- stats::model.response(mf)
  if (is.factor(y) || is.logical(y)) y <- as.numeric(y == utils::tail(levels(factor(y)), 1))
  if (aile == "binom" && !all(y %in% c(0, 1))) stop("Lojistik regresyonda yanıt 0 / 1 olmalı.", call. = FALSE)
  if (aile == "poisson" && (any(y < 0) || any(y != round(y)))) stop("Poisson regresyonda yanıt negatif olmayan tam sayı olmalı.", call. = FALSE)
  q <- qr(X)                          # doğrusal bağımlı (ör. birebir aynı) sütunda katsayı tanımsız: terim modelden çıkar
  cikan <- if (q$rank < ncol(X)) colnames(X)[q$pivot[(q$rank + 1):ncol(X)]] else character()
  terim_notu <- ""
  if (length(cikan)) {
    terim_notu <- sprintf(" Başka terimlerden türetilebildiği için modelden çıkarılan terim: %s.", paste(cikan, collapse = ", "))
    warning(trimws(terim_notu), call. = FALSE)
    X <- X[, setdiff(colnames(X), cikan), drop = FALSE]
  }
  f <- glm_irls(X, y, aile)
  bos <- glm_irls(X[, 1, drop = FALSE], y, aile)
  se <- sqrt(diag(f$kovaryans))
  z <- f$katsayi / se
  zk <- stats::qnorm(1 - (1 - guven) / 2)
  kt <- data.frame(terim = colnames(X), tahmin = unname(f$katsayi), se = unname(se), z = unname(z),
                   p = unname(2 * stats::pnorm(-abs(z))), alt = unname(f$katsayi - zk * se), ust = unname(f$katsayi + zk * se),
                   oran = unname(exp(f$katsayi)), oran_alt = unname(exp(f$katsayi - zk * se)), oran_ust = unname(exp(f$katsayi + zk * se)))
  G <- bos$sapma - f$sapma
  df <- ncol(X) - 1
  list(f = f, kt = kt, X = X, y = y, G = G, df = df, pG = stats::pchisq(G, df, lower.tail = FALSE),
       n = length(y), p = ncol(X), dusen = h$dusen, sapma_bos = bos$sapma, cikan = cikan, terim_notu = terim_notu)
}

#' Lojistik regresyon (kitap 13.2)
#'
#' Katsayılar log-odds; $e^{\beta_j}$ odds oranı (x_j bir birim artınca odds'un çarpıldığı sayı).
#' Model anlamlılığı olabilirlik oranı (sapma farkı) ile; tek katsayı Wald z ile; uyum Hosmer-Lemeshow
#' (g grup) ile sınanır.
#' @param formul Formül (yanıt 0 / 1).
#' @param veri data.frame.
#' @param guven Güven düzeyi.
#' @param eksik "hata" ya da "dusur".
#' @param hl_grup Hosmer-Lemeshow grup sayısı.
#' @export
lojistik_regresyon <- function(formul, veri, guven = 0.95, eksik = "hata", hl_grup = 10) {
  o <- glm_ortak(formul, veri, "binom", guven, eksik)
  mu <- o$f$mu
  # Hosmer-Lemeshow: tahmin olasılığının yüzdeliklerine göre gruplar.
  kes <- unique(stats::quantile(mu, seq(0, 1, length.out = hl_grup + 1)))
  g <- cut(mu, kes, include.lowest = TRUE)
  gz <- tapply(o$y, g, sum); gb <- tapply(mu, g, sum); gn <- tapply(mu, g, length)
  HL <- sum((gz - gb)^2 / (gb * (1 - gb / gn)))
  hl_df <- nlevels(g) - 2
  hl_p <- stats::pchisq(HL, hl_df, lower.tail = FALSE)
  R2_mcf <- 1 - o$f$sapma / o$sapma_bos
  terimler <- o$kt[-1, ]
  vs <- list(varsayim("Uyum (Hosmer-Lemeshow)", hl_p >= 1 - guven, sprintf("HL = %.3f, sd = %d, p = %.4f.", HL, hl_df, hl_p),
                      "Bağ fonksiyonu ya da doğrusal öngörücü yetersiz: etkileşim / dönüşüm ekleyin."),
             varsayim("Yeterli olay sayısı", min(sum(o$y), sum(1 - o$y)) >= 10 * (o$p - 1),
                      sprintf("Az görülen sonuç sayısı %d, açıklayıcı başına %.1f.", min(sum(o$y), sum(1 - o$y)), min(sum(o$y), sum(1 - o$y)) / max(1, o$p - 1)),
                      "Açıklayıcı başına en az 10 olay önerilir; değişken sayısını azaltın."))
  sonuc(yontem = "Lojistik regresyon (EÇO, IRLS)", deger = o$G, p = o$pG, istatistik_adi = "G (olabilirlik oranı)",
        etki = list(ad = "McFadden R²", deger = R2_mcf, yorum = if (R2_mcf < 0.1) "zayıf" else if (R2_mcf < 0.2) "orta" else "iyi"),
        varsayimlar = vs,
        yorum = sprintf(paste0("Model anlamlılığı: G = %.3f (sd = %d), %s. %s. Odds oranı 1'den uzaklaştıkça etki büyür; ",
                               "olasılık üzerindeki etki x'in düzeyine göre değişir (eğri S biçimli).%s"),
                        o$G, o$df, p_metni(o$pG),
                        paste(sprintf("%s: odds oranı %.3f [%.3f, %.3f] (bir birim artış odds'u %%%+.1f değiştirir, %s)",
                                      terimler$terim, terimler$oran, terimler$oran_alt, terimler$oran_ust, 100 * (terimler$oran - 1), vapply(terimler$p, p_metni, "")),
                              collapse = "; "), paste0(dusurme_notu(o$dusen), o$terim_notu)),
        ek = list(katsayilar = o$kt, sapma = o$f$sapma, sapma_bos = o$sapma_bos, HL = HL, HL_p = hl_p,
                  olasilik = mu, yineleme = o$f$yineleme, kovaryans = o$f$kovaryans, cikan_terimler = o$cikan))
}

#' Poisson regresyon (kitap 13.3) ve aşırı yayılım denetimi (13.4.6)
#'
#' Log bağ: $e^{\beta_j}$ oran oranı (x_j bir birim artınca beklenen sayının çarpıldığı sayı).
#' Aşırı yayılım: Pearson χ²/(n - p) belirgin biçimde 1'den büyükse standart hatalar
#' $\sqrt{\hat\phi}$ ile büyütülür (yarı-Poisson) ve uyarı verilir.
#' @inheritParams lojistik_regresyon
#' @param ofset Maruz kalma (log ölçekte eklenecek) için değişken adı, NULL ise yok.
#' @export
poisson_regresyon <- function(formul, veri, guven = 0.95, eksik = "hata", ofset = NULL) {
  if (!is.null(ofset)) stop("ofset bu sürümde desteklenmiyor; oranı y / maruziyet yerine sayım modeline log(maruziyet) açıklayıcısı ekleyerek kurun.", call. = FALSE)
  o <- glm_ortak(formul, veri, "poisson", guven, eksik)
  mu <- o$f$mu
  pearson <- sum((o$y - mu)^2 / mu)
  phi <- pearson / (o$n - o$p)
  sapma_p <- stats::pchisq(o$f$sapma, o$n - o$p, lower.tail = FALSE)
  asiri <- phi > 1.5
  kt <- o$kt
  if (asiri) {
    zk <- stats::qnorm(1 - (1 - guven) / 2)
    kt$se <- kt$se * sqrt(phi); kt$z <- kt$tahmin / kt$se; kt$p <- 2 * stats::pnorm(-abs(kt$z))
    kt$oran_alt <- exp(kt$tahmin - zk * kt$se); kt$oran_ust <- exp(kt$tahmin + zk * kt$se)
  }
  terimler <- kt[-1, ]
  sonuc(yontem = "Poisson regresyon (EÇO, IRLS)", deger = o$G, p = o$pG, istatistik_adi = "G (olabilirlik oranı)",
        varsayimlar = list(varsayim("Aşırı yayılım yok", !asiri, sprintf("Pearson χ²/(n - p) = %.3f.", phi),
                                    "Varyans ortalamadan büyük: yarı-Poisson (se × √φ, uygulandı) ya da negatif binom modeli kullanın."),
                           varsayim("Sapma uyumu", sapma_p >= 1 - guven, sprintf("Sapma = %.3f, sd = %d, p = %.4f.", o$f$sapma, o$n - o$p, sapma_p))),
        yorum = sprintf("Model anlamlılığı: G = %.3f (sd = %d), %s. %s.%s",
                        o$G, o$df, p_metni(o$pG),
                        paste(sprintf("%s: oran oranı %.3f [%.3f, %.3f] (bir birim artış beklenen sayıyı %%%+.1f değiştirir, %s)",
                                      terimler$terim, terimler$oran, terimler$oran_alt, terimler$oran_ust, 100 * (terimler$oran - 1), vapply(terimler$p, p_metni, "")),
                              collapse = "; "),
                        if (asiri) sprintf(" Aşırı yayılım (φ = %.2f): standart hatalar √φ ile büyütüldü.", phi) else ""),
        ek = list(katsayilar = kt, sapma = o$f$sapma, phi = phi, beklenen = mu, yineleme = o$f$yineleme))
}

#' Doğrusal olmayan EKK, Gauss-Newton (kitap 12.3-12.6)
#'
#' Doğrusallaştırma: $\theta \leftarrow \theta + (D'D)^{-1}D'(y - f(x,\theta))$, D sayısal türev matrisi;
#' adım yarılamalı. Çıkarım asimptotik: $Var(\hat\theta) \approx \hat\sigma^2(D'D)^{-1}$.
#' @param formul Sağ tarafı θ parametrelerini içeren formül, ör. `y ~ a * exp(b * x)`.
#' @param veri data.frame.
#' @param baslangic Adlı başlangıç değerleri (kitap 12.5.3: dönüştürülmüş doğrusal modelden alınabilir).
#' @param guven Güven düzeyi.
#' @param en_cok,tolerans Yineleme ayarları.
#' @export
dogrusal_olmayan <- function(formul, veri, baslangic, guven = 0.95, en_cok = 200, tolerans = 1e-10) {
  y <- eval(formul[[2]], veri)
  f <- function(th) eval(formul[[3]], c(as.list(veri), as.list(th)))
  th <- unlist(baslangic)
  ss <- function(th) sum((y - f(th))^2)
  sse <- ss(th)
  for (i in seq_len(en_cok)) {
    D <- sapply(seq_along(th), function(j) { h <- 1e-6 * max(1, abs(th[j])); a <- th; a[j] <- a[j] + h; (f(a) - f(th)) / h })
    adim <- drop(solve(crossprod(D), crossprod(D, y - f(th))))
    k <- 1
    repeat { yeni <- th + k * adim; s_y <- ss(yeni); if (is.finite(s_y) && s_y <= sse) break; k <- k / 2; if (k < 1e-10) break }
    degisim <- abs(sse - s_y)
    th <- yeni; sse_eski <- sse; sse <- s_y
    if (degisim < tolerans * (sse_eski + tolerans)) break
  }
  n <- length(y); p <- length(th)
  D <- sapply(seq_along(th), function(j) { h <- 1e-6 * max(1, abs(th[j])); a <- th; a[j] <- a[j] + h; (f(a) - f(th)) / h })
  s2 <- sse / (n - p)
  se <- sqrt(s2 * diag(solve(crossprod(D))))
  tk <- stats::qt(1 - (1 - guven) / 2, n - p)
  e <- y - f(th)
  sonuc(yontem = "Doğrusal olmayan EKK (Gauss-Newton)", deger = th, se = se, istatistik_adi = "θ̂",
        varsayimlar = list(normallik(e, 1 - guven, "Normallik (artıklar)")),
        yorum = sprintf("%d yinelemede yakınsadı. %s; σ̂² = %.4g. Aralıklar asimptotiktir (küçük n'de yaklaşık); R² doğrusal olmayan modelde doğrudan yorumlanmaz, MSres ve artık grafiklerine bakın.",
                        i, paste(sprintf("%s = %.5g (se %.3g, %s aralık [%.4g, %.4g])", names(th), th, se, yuzde(guven), th - tk * se, th + tk * se), collapse = "; "), s2),
        ek = list(SSres = sse, sigma2 = s2, yineleme = i, uyum = f(th), alt = th - tk * se, ust = th + tk * se))
}

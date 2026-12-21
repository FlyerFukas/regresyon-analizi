# Teoremlerin simülasyonla sınanması (yansızlık, Gauss-Markov, MSres yansız,
# EÇO σ² yanlı, aralıkların kapsaması).

set.seed(42)
R <- 3000
x <- c(1, 3, 4, 6, 8, 9, 11, 14)
n <- length(x)
b0 <- 2; b1 <- 0.7; s <- 1.5
sim <- replicate(R, {
  y <- b0 + b1 * x + rnorm(n, sd = s)
  h <- basit_regresyon(x, y)
  a_ort <- basit_aralik(h, 10, "ortalama")$guven_araligi
  a_on <- basit_aralik(h, 10, "onkestirim")$guven_araligi
  yeni <- b0 + b1 * 10 + rnorm(1, sd = s)
  c(b0 = h$ek$kesen, b1 = h$deger, ms = h$ek$MSres, mle = h$ek$SSres / n,
    kap = h$guven_araligi[1] <= b1 && b1 <= h$guven_araligi[2],
    kap_s2 = h$ek$sigma2_ga[1] <= s^2 && s^2 <= h$ek$sigma2_ga[2],
    ort = a_ort[1] <= b0 + 10 * b1 && b0 + 10 * b1 <= a_ort[2],
    on = a_on[1] <= yeni && yeni <= a_on[2], ort_yeni = a_ort[1] <= yeni && yeni <= a_ort[2])
})

test_that("EKK kestiricileri yansız: E(β̂0) = β0, E(β̂1) = β1", {
  se1 <- s / sqrt(sum((x - mean(x))^2))
  expect_lt(abs(mean(sim["b1", ]) - b1), 4 * se1 / sqrt(R))
  expect_lt(abs(mean(sim["b0", ]) - b0), 4 * s * sqrt(1 / n + mean(x)^2 / sum((x - mean(x))^2)) / sqrt(R))
})

test_that("V(β̂1) = σ²/Sxx", {
  expect_equal(var(sim["b1", ]), s^2 / sum((x - mean(x))^2), tolerance = 0.08)
})

test_that("MSres yansız, EÇO σ̃² = SSres/n yanlı (beklenen (n - 2)/n · σ²)", {
  expect_equal(mean(sim["ms", ]), s^2, tolerance = 0.05)
  expect_equal(mean(sim["mle", ]), (n - 2) / n * s^2, tolerance = 0.05)
  expect_lt(mean(sim["mle", ]), s^2 * 0.9)
})

test_that("%95 aralıkların kapsaması: β1, σ², ortalama yanıt, önkestirim", {
  for (k in c("kap", "kap_s2", "ort", "on")) expect_equal(mean(sim[k, ]), 0.95, tolerance = 0.015)
})

test_that("ortalama yanıt aralığı yeni gözlemi kapsamaz (önkestirim için 1 + gerekir)", {
  expect_lt(mean(sim["ort_yeni", ]), 0.80)
})

test_that("Gauss-Markov: EKK eğimi başka bir doğrusal yansız kestiriciden (uç noktalar) daha az varyanslı", {
  set.seed(7)
  uc <- replicate(R, { y <- b0 + b1 * x + rnorm(n, sd = s); (y[n] - y[1]) / (x[n] - x[1]) })
  expect_lt(var(sim["b1", ]), var(uc))
  expect_equal(mean(uc), b1, tolerance = 0.02)
})

# Testes das funções do projeto. Rode a partir da raiz do repositório:
#   Rscript tests/testar_funcoes.R
library(testthat)
source("R/kalman.R")
source("R/almon.R")

test_that("filtro do Local Level recupera o estado simulado", {
  set.seed(2026)
  T <- 200; V <- 1; W <- 0.5
  mu <- cumsum(c(0, rnorm(T - 1, 0, sqrt(W))))
  y <- mu + rnorm(T, 0, sqrt(V))
  fil <- filtro_kalman(y, F = 1, V = V, W = W, m0 = 0, C0 = 100)
  inf <- fil$m[, 1] - 1.96 * sqrt(fil$C[1, 1, ])
  sup <- fil$m[, 1] + 1.96 * sqrt(fil$C[1, 1, ])
  cobertura <- mean(mu >= inf & mu <= sup)
  expect_gt(cobertura, 0.88)
  suv <- suavizar_kalman(fil)
  # a suavização nunca aumenta a variância
  expect_true(all(suv$Cs[1, 1, ] <= fil$C[1, 1, ] + 1e-10))
  expect_equal(suv$Ms[T, 1], fil$m[T, 1])
})

test_that("forma escalar do Local Level bate com a tabela do relatório", {
  y <- c(1, 2, 0.5); V <- 1; W <- 0.5; m <- 0; C <- 100
  fil <- filtro_kalman(y, V = V, W = W, m0 = m, C0 = C)
  for (t in seq_along(y)) {
    R <- C + W; Q <- R + V; A <- R / Q; e <- y[t] - m
    m <- m + A * e; C <- A * V
    expect_equal(fil$m[t, 1], m); expect_equal(fil$C[1, 1, t], C)
  }
})

test_that("estimar_V encontra a variância usada na simulação (delta fixo)", {
  set.seed(1)
  T <- 300; x <- 20 + 5 * sin(2 * pi * (1:T) / 12) + rnorm(T)
  theta <- 3 + cumsum(rnorm(T, 0, 0.02))
  y <- theta * x + rnorm(T, 0, sqrt(25))
  est <- estimar_V(y, x, delta = 0.98)
  expect_false(est$na_fronteira)
  expect_gt(est$V, 10); expect_lt(est$V, 60)
})

test_that("ajustar_dlm_regressao descarta os meses sem temperatura defasada", {
  set.seed(3)
  x <- 22 + 3 * sin(2 * pi * (1:36) / 12); y <- 4 * x + rnorm(36, 0, 5)
  aj <- ajustar_dlm_regressao(y, x, lag = 2)
  expect_equal(nrow(aj$dados), 34)
  expect_gt(aj$pseudo_r2_filtrado, 0)
})

test_that("Almon recupera coeficientes de grau 2 (cenário 1 do relatório)", {
  set.seed(2024)
  k <- 11; T <- 2000
  theta <- c(0.05, 0.15, -0.018)
  beta <- as.vector(almon_H(k, 2) %*% theta)
  x <- rnorm(T + k)
  X <- sapply(0:k, function(j) x[(k + 1 - j):(T + k - j)])
  y <- 1 + X %*% beta + rnorm(T)
  fit <- almon_ajustar(c(rep(NA, k), y), x, k = k, n = 2)
  expect_lt(max(abs(fit$coeficientes$beta - beta)), 0.05)
  expect_equal(almon_pico(fit$coeficientes)$lag, 4)
})

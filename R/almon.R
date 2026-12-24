# =============================================================================
# Modelo de defasagens distribuídas com a transformação polinomial de Almon
#
#   y_t    = alpha + sum_{j=0}^{k} beta_j x_{t-j} + e_t
#   beta_j = sum_{i=0}^{n} theta_i j^i                (polinômio de grau n)
#   z_it   = sum_{j=0}^{k} j^i x_{t-j}                (variáveis transformadas)
#   y_t    = alpha + sum_{i=0}^{n} theta_i z_it + e_t  (regressão linear comum)
# =============================================================================

#' Matriz H (k+1) x (n+1) com H[j+1, i+1] = j^i, tal que beta = H theta
almon_H <- function(k, n) outer(0:k, 0:n, `^`)

#' Constrói as variáveis transformadas z_0t, ..., z_nt.
#' As k primeiras linhas ficam NA (não há defasagens completas).
almon_Z <- function(x, k, n) {
  T <- length(x)
  X <- sapply(0:k, function(j) c(rep(NA, j), x[seq_len(T - j)]))  # T x (k+1): x_{t-j}
  Z <- X %*% almon_H(k, n)                                        # T x (n+1)
  colnames(Z) <- paste0("z", 0:n)
  Z
}

#' Ajusta o modelo de Almon por mínimos quadrados (= máxima verossimilhança
#' sob erros normais) e recupera beta_j com intervalos de confiança.
#' @param y resposta (ex.: log da taxa de incidência)
#' @param x covariável (ex.: temperatura média semanal)
#' @param k defasagem máxima
#' @param n grau do polinômio
#' @param nivel nível de confiança dos intervalos
almon_ajustar <- function(y, x, k = 20, n = 3, nivel = 0.95) {
  Z <- almon_Z(x, k, n)
  dados <- data.frame(y = y, Z)
  fit <- stats::lm(y ~ ., data = dados)

  H <- almon_H(k, n)
  theta <- stats::coef(fit)[-1]
  Sigma <- stats::vcov(fit)[-1, -1, drop = FALSE]
  beta <- as.vector(H %*% theta)
  ep <- sqrt(diag(H %*% Sigma %*% t(H)))   # Var(beta) = H Sigma H'
  z <- stats::qnorm(1 - (1 - nivel) / 2)

  list(
    modelo = fit,
    theta = theta,
    r2 = summary(fit)$r.squared,
    coeficientes = data.frame(
      lag = 0:k, beta = beta, ep = ep,
      inferior = beta - z * ep, superior = beta + z * ep
    )
  )
}

#' Converte beta (efeito sobre log y) em efeito percentual sobre y: (exp(b) - 1) * 100
efeito_percentual <- function(b) (exp(b) - 1) * 100

#' Pico do efeito fora da zona de artefato de borda (lags > lag_max_valido)
almon_pico <- function(coef, lag_max_valido = 16) {
  ok <- coef$lag <= lag_max_valido
  coef[ok, ][which.max(coef$beta[ok]), ]
}

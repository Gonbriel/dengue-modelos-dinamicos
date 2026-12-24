# =============================================================================
# Filtro e suavizador de Kalman para Modelos Dinâmicos Lineares (DLM)
#
# Notação de West & Harrison (1997): quádrupla {F_t, G_t, V_t, W_t}
#   Y_t     = F_t' theta_t + v_t,      v_t ~ N(0, V)
#   theta_t = G_t  theta_{t-1} + w_t,  w_t ~ N(0, W_t)
#
# Duas formas de especificar a variância de evolução:
#   * filtro_kalman()          -> W conhecido (usado na simulação do Local Level)
#   * filtro_kalman_desconto() -> fator de desconto delta: R_t = G C_{t-1} G' / delta
#                                 (usado nos dados reais de dengue)
# =============================================================================

# Garante que F seja uma matriz T x p
.como_matriz_F <- function(F, T) {
  if (is.null(dim(F))) F <- matrix(F, nrow = T, ncol = 1)
  if (nrow(F) != T) stop("F precisa ter uma linha por observação.")
  F
}

# Núcleo comum do filtro. `evoluir(Ct_1)` devolve R_t a partir de C_{t-1}.
.filtro_nucleo <- function(y, F, G, V, m0, C0, evoluir) {
  T <- length(y)
  F <- .como_matriz_F(F, T)
  p <- ncol(F)
  if (missing(G) || is.null(G)) G <- diag(p)
  m0 <- rep_len(m0, p)
  C0 <- if (is.null(dim(C0))) diag(C0, p) else C0

  a <- m <- matrix(NA_real_, T, p)
  R <- C <- array(NA_real_, c(p, p, T))
  f <- Q <- e <- numeric(T)
  loglik <- 0

  m_ant <- m0
  C_ant <- C0
  for (t in seq_len(T)) {
    Ft <- F[t, ]
    at <- as.vector(G %*% m_ant)
    Rt <- evoluir(C_ant, G)
    ft <- sum(Ft * at)
    Qt <- as.numeric(t(Ft) %*% Rt %*% Ft) + V
    At <- as.vector(Rt %*% Ft) / Qt
    et <- y[t] - ft
    mt <- at + At * et
    Ct <- Rt - tcrossprod(At) * Qt

    a[t, ] <- at; R[, , t] <- Rt; f[t] <- ft; Q[t] <- Qt; e[t] <- et
    m[t, ] <- mt; C[, , t] <- Ct
    loglik <- loglik - 0.5 * (log(2 * pi * Qt) + et^2 / Qt)

    m_ant <- mt
    C_ant <- Ct
  }
  list(y = y, F = F, G = G, V = V, a = a, R = R, f = f, Q = Q, e = e,
       m = m, C = C, loglik = loglik)
}

#' Filtro de Kalman com variância de evolução W conhecida
#' @param y   vetor de observações (T)
#' @param F   vetor (p = 1) ou matriz T x p com os regressores F_t
#' @param G   matriz de evolução p x p (padrão: identidade = passeio aleatório)
#' @param V   variância de observação
#' @param W   variância de evolução (escalar ou matriz p x p)
#' @param m0,C0 média e variância a priori de theta_0
filtro_kalman <- function(y, F = 1, G = NULL, V, W, m0 = 0, C0 = 1e3) {
  T <- length(y)
  F <- .como_matriz_F(if (length(F) == 1) rep(F, T) else F, T)
  p <- ncol(F)
  W <- if (is.null(dim(W))) diag(W, p) else W
  .filtro_nucleo(y, F, G, V, m0, C0, evoluir = function(C_ant, G) G %*% C_ant %*% t(G) + W)
}

#' Filtro de Kalman com fator de desconto (West & Harrison, cap. 6)
#' @param delta fator de desconto em (0, 1]; 1/(1 - delta) ~ "memória" do coeficiente
filtro_kalman_desconto <- function(y, F, G = NULL, V, delta = 0.90, m0 = 0, C0 = 1e3) {
  stopifnot(delta > 0, delta <= 1)
  .filtro_nucleo(y, F, G, V, m0, C0, evoluir = function(C_ant, G) G %*% C_ant %*% t(G) / delta)
}

#' Suavizador de Kalman (recursão retroativa, t = T-1, ..., 1)
#'   J_t   = C_t G' R_{t+1}^{-1}
#'   Ms[t] = m_t + J_t (Ms[t+1] - a_{t+1})
#'   Cs[t] = C_t + J_t (Cs[t+1] - R_{t+1}) J_t'
suavizar_kalman <- function(filtro) {
  T <- nrow(filtro$m); G <- filtro$G
  Ms <- filtro$m
  Cs <- filtro$C
  if (T >= 2) {
    for (t in (T - 1):1) {
      Jt <- filtro$C[, , t] %*% t(G) %*% solve(filtro$R[, , t + 1])
      Ms[t, ] <- filtro$m[t, ] + as.vector(Jt %*% (Ms[t + 1, ] - filtro$a[t + 1, ]))
      Cs[, , t] <- filtro$C[, , t] + Jt %*% (Cs[, , t + 1] - filtro$R[, , t + 1]) %*% t(Jt)
    }
  }
  list(Ms = Ms, Cs = Cs)
}

#' Estima V por máxima verossimilhança (decomposição do erro de previsão),
#' com delta FIXO. Otimizar delta junto degenera (delta -> 0), por isso ele
#' fica fora da otimização. A busca é feita em log(V).
estimar_V <- function(y, F, delta = 0.90, m0 = 0, C0 = 1e3, intervalo_logV = NULL) {
  if (is.null(intervalo_logV)) {
    s2 <- stats::var(y, na.rm = TRUE)
    intervalo_logV <- log(s2) + c(-12, 4)
  }
  nll <- function(logV) -filtro_kalman_desconto(y, F, V = exp(logV), delta = delta,
                                                m0 = m0, C0 = C0)$loglik
  opt <- stats::optimize(nll, interval = intervalo_logV)
  list(V = exp(opt$minimum), loglik = -opt$objective,
       na_fronteira = any(abs(opt$minimum - intervalo_logV) < 1e-3))
}

#' Pseudo-R² = 1 - SQR/SQT entre a série observada e o ajustado F_t theta_t
pseudo_r2 <- function(y, ajustado) {
  1 - sum((y - ajustado)^2) / sum((y - mean(y))^2)
}

#' Ajusta a regressão dinâmica Y_t = theta_t x_{t-lag} + v_t de ponta a ponta:
#' defasa a covariável, estima V, roda filtro e suavizador e devolve um data.frame
#' com o ajustado e o intervalo de credibilidade de 95% (Var(F theta) = F^2 Var(theta)).
ajustar_dlm_regressao <- function(y, x, lag = 0, delta = 0.90, m0 = 0, C0 = 1e3, nivel = 0.95) {
  T <- length(y)
  if (lag > 0) {
    x_def <- c(rep(NA, lag), x[seq_len(T - lag)])
  } else {
    x_def <- x
  }
  ok <- !is.na(x_def) & !is.na(y)
  yy <- y[ok]; xx <- x_def[ok]
  est <- estimar_V(yy, xx, delta = delta, m0 = m0, C0 = C0)
  fil <- filtro_kalman_desconto(yy, xx, V = est$V, delta = delta, m0 = m0, C0 = C0)
  suv <- suavizar_kalman(fil)
  z <- stats::qnorm(1 - (1 - nivel) / 2)

  theta_f <- fil$m[, 1]; var_f <- fil$C[1, 1, ]
  theta_s <- suv$Ms[, 1]; var_s <- suv$Cs[1, 1, ]
  aj_f <- xx * theta_f; aj_s <- xx * theta_s

  dados <- data.frame(
    t = which(ok), y = yy, x = xx,
    theta_filtrado = theta_f,
    theta_filtrado_inf = theta_f - z * sqrt(var_f),
    theta_filtrado_sup = theta_f + z * sqrt(var_f),
    theta_suavizado = theta_s,
    theta_suavizado_inf = theta_s - z * sqrt(var_s),
    theta_suavizado_sup = theta_s + z * sqrt(var_s),
    ajustado_filtrado = aj_f,
    ajustado_filtrado_inf = aj_f - z * abs(xx) * sqrt(var_f),
    ajustado_filtrado_sup = aj_f + z * abs(xx) * sqrt(var_f),
    ajustado_suavizado = aj_s,
    ajustado_suavizado_inf = aj_s - z * abs(xx) * sqrt(var_s),
    ajustado_suavizado_sup = aj_s + z * abs(xx) * sqrt(var_s)
  )
  list(
    dados = dados, V = est$V, loglik = fil$loglik, V_na_fronteira = est$na_fronteira,
    pseudo_r2_filtrado = pseudo_r2(yy, aj_f),
    pseudo_r2_suavizado = pseudo_r2(yy, aj_s),
    lag = lag, delta = delta
  )
}

# =============================================================================
# 02 - Simulação do Local Level Model (validação do filtro e do suavizador)
#
# Mesmos parâmetros do relatório: T = 200, V = 1, W = 0,5, C0 = 100, seed 2026.
# Gera figuras/local_level_simulacao.png.
#
# Uso: Rscript scripts/02_simulacao_local_level.R
# =============================================================================
source("R/kalman.R")
library(ggplot2)

set.seed(2026)
T <- 200; V <- 1; W <- 0.5
mu <- cumsum(c(rnorm(1, 0, 1), rnorm(T - 1, 0, sqrt(W))))
y <- mu + rnorm(T, 0, sqrt(V))

fil <- filtro_kalman(y, F = 1, V = V, W = W, m0 = 0, C0 = 100)
suv <- suavizar_kalman(fil)

df <- rbind(
  data.frame(t = 1:T, metodo = "Filtro (usa D_t)", media = fil$m[, 1], dp = sqrt(fil$C[1, 1, ])),
  data.frame(t = 1:T, metodo = "Suavizador (usa D_T)", media = suv$Ms[, 1], dp = sqrt(suv$Cs[1, 1, ]))
)
df$mu <- rep(mu, 2)
df$y <- rep(y, 2)

cobertura <- tapply(abs(df$mu - df$media) <= 1.96 * df$dp, df$metodo, mean)
largura <- tapply(2 * 1.96 * df$dp, df$metodo, mean)
print(data.frame(cobertura = round(cobertura, 3), largura_media_IC = round(largura, 3)))

g <- ggplot(df, aes(t)) +
  geom_point(aes(y = y), size = 0.6, colour = "grey60") +
  geom_ribbon(aes(ymin = media - 1.96 * dp, ymax = media + 1.96 * dp, fill = metodo), alpha = 0.25) +
  geom_line(aes(y = mu, colour = "Estado verdadeiro"), linewidth = 0.5) +
  geom_line(aes(y = media, colour = metodo), linewidth = 0.7) +
  facet_wrap(~metodo, ncol = 1) +
  scale_colour_manual(values = c("Estado verdadeiro" = "black",
                                 "Filtro (usa D_t)" = "#D73027",
                                 "Suavizador (usa D_T)" = "#7B3294")) +
  scale_fill_manual(values = c("Filtro (usa D_t)" = "#D73027",
                               "Suavizador (usa D_T)" = "#7B3294"), guide = "none") +
  labs(x = "t", y = expression(mu[t]), colour = NULL,
       title = "Local Level Model simulado: estado latente e intervalo de credibilidade de 95%",
       subtitle = "T = 200, V = 1, W = 0,5, seed = 2026") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")

dir.create("figuras", showWarnings = FALSE)
ggsave("figuras/local_level_simulacao.png", g, width = 9, height = 6.5, dpi = 150, bg = "white")
message("Gravado figuras/local_level_simulacao.png")

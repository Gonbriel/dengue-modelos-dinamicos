# =============================================================================
# 00 - Gera dados SINTÉTICOS de exemplo para o painel rodar sem a base real
#
# ATENÇÃO: estes números são inventados. Servem só para demonstrar o painel
# quando data/series_mensais.csv (gerado pelo script 01 a partir da base real)
# ainda não existe. O painel avisa quando está usando este arquivo.
#
# Uso: Rscript scripts/00_gerar_dados_exemplo.R
# =============================================================================
set.seed(2026)

recortes <- rbind(
  data.frame(nivel = "Brasil", unidade = "Brasil", regiao = NA, temp_base = 24, escala = 1),
  data.frame(nivel = "Região",
             unidade = c("Centro-Oeste", "Nordeste", "Norte", "Sudeste", "Sul"),
             regiao = NA, temp_base = c(25, 27, 27.5, 22.5, 19), escala = c(1.3, 0.3, 0.15, 1.5, 1.4)),
  data.frame(nivel = "Estado",
             unidade = c("Goiás", "Distrito Federal", "Bahia", "Ceará", "Pará", "Tocantins",
                         "Minas Gerais", "São Paulo", "Rio de Janeiro", "Paraná",
                         "Santa Catarina", "Rio Grande do Sul"),
             regiao = c("Centro-Oeste", "Centro-Oeste", "Nordeste", "Nordeste", "Norte", "Norte",
                        "Sudeste", "Sudeste", "Sudeste", "Sul", "Sul", "Sul"),
             temp_base = c(25, 23, 26, 27.5, 27.5, 27, 22, 22.5, 24.5, 20, 19.5, 18.5),
             escala = c(1.4, 2, 0.5, 0.4, 0.15, 0.5, 2, 1.3, 0.5, 1.6, 1.4, 0.7))
)

meses <- expand.grid(mes = 1:12, ano = 2022:2024)
gerar <- function(r) {
  t <- seq_len(nrow(meses))
  temp <- r$temp_base + 3 * cos(2 * pi * (meses$mes - 2) / 12) + rnorm(length(t), 0, 0.4)
  temp_def <- c(temp[1], temp[-length(temp)])
  surto <- ifelse(meses$ano == 2024, 4, 1)
  theta <- r$escala * surto * exp(cumsum(rnorm(length(t), 0, 0.05)))
  sazonal <- pmax(0, cos(2 * pi * (meses$mes - 4) / 12))^3
  tx <- pmax(0.5, theta * temp_def * (0.2 + 7 * sazonal) + rnorm(length(t), 0, 5 * r$escala))
  pop <- 1e6
  data.frame(nivel = r$nivel, unidade = r$unidade, regiao = r$regiao,
             ano = meses$ano, mes = meses$mes,
             casos = round(tx * pop / 1e5), populacao = pop,
             temp_media = round(temp, 2), tx_incidencia = round(tx, 2),
             fonte = "SINTÉTICO (exemplo, não são dados reais)")
}
exemplo <- do.call(rbind, lapply(split(recortes, seq_len(nrow(recortes))), gerar))

dir.create("data", showWarnings = FALSE)
utils::write.csv(exemplo, "data/exemplo_sintetico.csv", row.names = FALSE, fileEncoding = "UTF-8")
message("Gravado data/exemplo_sintetico.csv (", nrow(exemplo), " linhas, dados inventados).")

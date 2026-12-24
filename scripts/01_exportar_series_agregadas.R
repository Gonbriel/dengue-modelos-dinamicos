# =============================================================================
# 01 - Exporta as séries mensais agregadas (Brasil, regiões e estados)
#
# Lê a base municipal limpa usada no PIBIC (dados_mensal_limpo.rds, que fica
# fora deste repositório) e grava data/series_mensais.csv, que o painel Shiny
# usa para rodar o DLM ao vivo.
#
# Regras de agregação (as mesmas do relatório):
#   * taxa de incidência = soma(casos) / soma(população) x 100 mil
#   * temperatura        = média aritmética simples entre municípios (sem peso)
#   * Espírito Santo fica fora do nível estadual (dados do SINAN inconsistentes)
#
# Uso (na raiz do repositório):
#   Rscript scripts/01_exportar_series_agregadas.R caminho/para/dados_mensal_limpo.rds
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
arquivo <- if (length(args) >= 1) args[1] else "dados_mensal_limpo.rds"
if (!file.exists(arquivo)) stop("Não achei a base em: ", arquivo)

base <- readRDS(arquivo)
if (inherits(base, "sf")) base <- sf::st_drop_geometry(base)
base <- as.data.frame(base)

# A coluna de região se chama 'reagiao' na base original (sem o "i")
if (!"regiao" %in% names(base) && "reagiao" %in% names(base)) base$regiao <- base$reagiao
necessarias <- c("ano_epidemiologico", "mes", "total_casos", "populacao",
                 "temp_media", "estado", "estado_abreviado", "regiao")
faltando <- setdiff(necessarias, names(base))
if (length(faltando)) stop("Colunas ausentes: ", paste(faltando, collapse = ", "))

agregar <- function(df, chave) {
  grupos <- split(df, df[c(chave, "ano_epidemiologico", "mes")], drop = TRUE)
  out <- do.call(rbind, lapply(grupos, function(g) data.frame(
    unidade = g[[chave]][1],
    regiao = if (chave == "estado") g$regiao[1] else NA_character_,
    ano = g$ano_epidemiologico[1],
    mes = g$mes[1],
    casos = sum(g$total_casos, na.rm = TRUE),
    populacao = sum(g$populacao, na.rm = TRUE),
    temp_media = mean(g$temp_media, na.rm = TRUE)
  )))
  out$tx_incidencia <- out$casos / out$populacao * 1e5
  out
}

base$brasil <- "Brasil"
brasil  <- cbind(nivel = "Brasil", agregar(base, "brasil"))
regioes <- cbind(nivel = "Região", agregar(base, "regiao"))
estados <- cbind(nivel = "Estado", agregar(base[base$estado_abreviado != "ES", ], "estado"))
brasil$regiao <- regioes$regiao <- NA

series <- rbind(brasil, regioes, estados)
series <- series[order(series$nivel, series$unidade, series$ano, series$mes), ]
series$fonte <- "SINAN/DATASUS, ERA5/Copernicus e IBGE (agregado)"
rownames(series) <- NULL

dir.create("data", showWarnings = FALSE)
utils::write.csv(series, "data/series_mensais.csv", row.names = FALSE, fileEncoding = "UTF-8")
message("Gravado data/series_mensais.csv com ", nrow(series), " linhas e ",
        length(unique(series$unidade)), " recortes.")

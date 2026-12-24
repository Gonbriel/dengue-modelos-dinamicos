# =============================================================================
# Painel: Modelos Dinâmicos Bayesianos para a Dengue no Brasil
# Gabriel Gonçalves (UFF) | orientação: Prof. Rafael Erbisti | PIBIC/UFF 2025–2026
#
# Rodar na raiz do repositório:  shiny::runApp("app")
# =============================================================================
library(shiny)
library(bslib)
library(plotly)

raiz <- if (file.exists("R/kalman.R")) "." else ".."
source(file.path(raiz, "R/kalman.R"), local = TRUE)
source(file.path(raiz, "R/almon.R"), local = TRUE)
addResourcePath("figuras", normalizePath(file.path(raiz, "figuras")))

ler_csv <- function(...) utils::read.csv(file.path(raiz, ...), encoding = "UTF-8",
                                         fileEncoding = "UTF-8", stringsAsFactors = FALSE)

# ---- Dados ------------------------------------------------------------------
arq_real <- file.path(raiz, "data/series_mensais.csv")
usando_exemplo <- !file.exists(arq_real)
series <- if (usando_exemplo) ler_csv("data/exemplo_sintetico.csv") else ler_csv("data/series_mensais.csv")
series <- series[order(series$nivel, series$unidade, series$ano, series$mes), ]
series$data <- as.Date(sprintf("%d-%02d-01", series$ano, series$mes))

almon_br <- ler_csv("resultados/almon_brasil.csv")
almon_reg <- ler_csv("resultados/almon_regioes.csv")
dlm_reg <- ler_csv("resultados/dlm_regioes.csv")

recortes <- unique(series[, c("nivel", "unidade", "regiao")])
escolhas_recorte <- list(
  "Brasil" = "Brasil",
  "Regiões" = sort(recortes$unidade[recortes$nivel == "Região"]),
  "Estados" = sort(recortes$unidade[recortes$nivel == "Estado"])
)

cores <- list(obs = "#222222", filtro = "#D73027", suav = "#7B3294", temp = "#2C7FB8")

fmt <- function(x, d = 3) formatC(x, format = "f", digits = d, decimal.mark = ",", big.mark = ".")

# ---- Interface ---------------------------------------------------------------
tema <- bs_theme(version = 5, bootswatch = "flatly", primary = "#B2182B")

caixa <- function(titulo, valor, sub) {
  value_box(title = titulo, value = valor, p(sub), theme = "bg-light")
}

aba_visao <- nav_panel(
  "Visão geral", icon = icon("house"),
  layout_columns(
    col_widths = c(3, 3, 3, 3),
    caixa("Pico do efeito", "5 semanas", "defasagem da temperatura com maior efeito (Brasil)"),
    caixa("+1 °C", "+6,8%", "na taxa de incidência, no pico (IC 95%: 4,9% a 8,7%)"),
    caixa("Ajuste do Almon", "R² = 0,912", "Brasil, dados semanais 2022–2024"),
    caixa("Recortes", "32", "Brasil, 5 regiões e 26 unidades federativas")
  ),
  layout_columns(
    col_widths = c(7, 5),
    card(card_header("A pergunta"),
         p("O calor de hoje vira casos de dengue daqui a quantas semanas? E esse efeito é o mesmo em todo o Brasil e em todos os anos?"),
         p("O efeito da temperatura sobre a dengue não é imediato: ele se espalha por semanas, no ritmo do ciclo do ",
           em("Aedes aegypti"), " e da incubação do vírus. O projeto ataca a pergunta em duas frentes:"),
         tags$ol(
           tags$li(strong("Defasagens distribuídas de Almon:"), " estima a curva inteira de efeito por semana de defasagem, com poucos parâmetros."),
           tags$li(strong("Modelo dinâmico bayesiano (DLM):"), " deixa o coeficiente da temperatura mudar mês a mês, estimado pelo filtro e pelo suavizador de Kalman.")
         ),
         p("A defasagem que o Almon aponta em cada recorte é usada para montar o regressor do DLM, unindo as duas frentes."),
         p(class = "text-muted small",
           "Dados: SINAN/DATASUS (casos notificados), ERA5/Copernicus (temperatura) e IBGE (população), 2022–2024. ",
           "Espírito Santo excluído por inconsistências nos registros.")),
    card(card_header("Temperatura e incidência no Brasil"),
         tags$img(src = "figuras/incidencia_temperatura_brasil.png", class = "img-fluid"),
         p(class = "small text-muted", "Os picos de temperatura antecedem os de incidência. O surto de 2024 foi excepcional, inclusive no Sul."))
  )
)

aba_resultados <- nav_panel(
  "Resultados", icon = icon("chart-line"),
  layout_sidebar(
    sidebar = sidebar(
      width = 280,
      radioButtons("res_nivel", "Recorte", c("Brasil", "Regiões", "Estados")),
      conditionalPanel("input.res_nivel == 'Estados'",
        selectInput("res_regiao", "Estados da região",
                    c("Centro-Oeste" = "centro_oeste", "Nordeste" = "nordeste", "Norte" = "norte",
                      "Sudeste" = "sudeste", "Sul" = "sul"))),
      radioButtons("res_modelo", "Modelo",
                   c("Almon (efeito por defasagem)" = "almon", "DLM (observado vs ajustado)" = "dlm")),
      p(class = "small text-muted", "Figuras e tabelas do relatório final do PIBIC.")
    ),
    uiOutput("res_conteudo")
  )
)

aba_explorar <- nav_panel(
  "Explore o DLM", icon = icon("sliders"),
  layout_sidebar(
    sidebar = sidebar(
      width = 300,
      selectInput("exp_recorte", "Recorte", escolhas_recorte, selected = "Brasil"),
      sliderInput("exp_lag", "Defasagem da temperatura (meses)", 0, 4, 1, step = 1),
      sliderInput("exp_delta", HTML("Fator de desconto &delta;"), 0.80, 0.99, 0.90, step = 0.01),
      radioButtons("exp_versao", "Estimativa", c("Filtrada (usa só o passado)" = "filtrado",
                                                 "Suavizada (usa a série toda)" = "suavizado")),
      helpText(HTML("&delta; perto de 1 deixa o coeficiente quase fixo; valores menores permitem mudanças mais rápidas. ",
                    "Memória aproximada: 1/(1 &minus; &delta;) meses. V é reestimado por máxima verossimilhança a cada ajuste."))
    ),
    uiOutput("exp_aviso"),
    layout_columns(col_widths = c(4, 4, 4), uiOutput("exp_m1"), uiOutput("exp_m2"), uiOutput("exp_m3")),
    card(full_screen = TRUE, card_header("Taxa de incidência observada e ajustada (intervalo de credibilidade de 95%)"),
         plotlyOutput("exp_ajuste", height = "340px")),
    card(full_screen = TRUE, card_header(HTML("Coeficiente dinâmico &theta;<sub>t</sub> da temperatura")),
         plotlyOutput("exp_theta", height = "280px"))
  )
)

aba_lab_kalman <- nav_panel(
  "Laboratório: Kalman", icon = icon("flask"),
  layout_sidebar(
    sidebar = sidebar(
      width = 300,
      p("Simule um ", strong("Local Level Model"), " e veja o filtro e o suavizador recuperarem o estado escondido."),
      sliderInput("lk_V", "V (ruído da observação)", 0.1, 5, 1, step = 0.1),
      sliderInput("lk_W", "W (ruído do estado)", 0.01, 2, 0.5, step = 0.01),
      sliderInput("lk_T", "Tamanho da série T", 50, 400, 200, step = 10),
      numericInput("lk_seed", "Semente", 2026),
      checkboxInput("lk_suav", "Mostrar o suavizador", TRUE)
    ),
    withMathJax(card(
      card_header("Modelo"),
      p("$$Y_t = \\mu_t + v_t,\\; v_t \\sim \\mathcal{N}(0, V) \\qquad \\mu_t = \\mu_{t-1} + w_t,\\; w_t \\sim \\mathcal{N}(0, W)$$"),
      p(class = "small", "\\(Y_t\\): observação no instante \\(t\\); \\(\\mu_t\\): nível latente (o que se quer recuperar); ",
        "\\(v_t\\): erro de observação, com variância \\(V\\); \\(w_t\\): erro de evolução do nível, com variância \\(W\\).")
    )),
    layout_columns(col_widths = c(4, 4, 4), uiOutput("lk_m1"), uiOutput("lk_m2"), uiOutput("lk_m3")),
    card(full_screen = TRUE, plotlyOutput("lk_plot", height = "420px"))
  )
)

aba_lab_almon <- nav_panel(
  "Laboratório: Almon", icon = icon("wave-square"),
  layout_sidebar(
    sidebar = sidebar(
      width = 300,
      p("Gere dados com uma curva de defasagens conhecida e veja o quanto o polinômio de Almon recupera."),
      selectInput("la_cenario", "Curva verdadeira dos \\(\\beta_j\\)",
                  c("Parábola (cenário 1 do relatório)" = "parabola",
                    "Decaimento (cenário 2 do relatório)" = "decaimento",
                    "Pico em 5 semanas (parecido com a dengue)" = "dengue")),
      sliderInput("la_k", "Defasagem máxima k", 6, 20, 11, step = 1),
      sliderInput("la_n", "Grau do polinômio n", 1, 5, 2, step = 1),
      sliderInput("la_T", "Observações T", 50, 1000, 200, step = 50),
      sliderInput("la_sigma", "Desvio-padrão do erro", 0.2, 3, 1, step = 0.1),
      numericInput("la_seed", "Semente", 2026)
    ),
    withMathJax(card(
      card_header("Modelo"),
      p("$$y_t = \\alpha + \\sum_{j=0}^{k} \\beta_j x_{t-j} + \\varepsilon_t, \\qquad \\beta_j = \\sum_{i=0}^{n} \\theta_i j^i$$"),
      p(class = "small", "\\(y_t\\): resposta; \\(x_{t-j}\\): covariável \\(j\\) períodos atrás; \\(\\beta_j\\): efeito da defasagem \\(j\\); ",
        "\\(k\\): defasagem máxima; \\(\\theta_i\\): coeficientes do polinômio de grau \\(n\\) (só \\(n+2\\) parâmetros em vez de \\(k+2\\)); ",
        "\\(\\varepsilon_t\\): erro normal.")
    )),
    card(full_screen = TRUE, plotlyOutput("la_plot", height = "400px")),
    uiOutput("la_resumo")
  )
)

aba_sobre <- nav_panel(
  "Sobre", icon = icon("user"),
  card(
    card_header("Sobre o projeto"),
    p(strong("Modelos Dinâmicos Bayesianos para Análise da Dengue no Brasil"), ", iniciação científica (PIBIC/UFF, 2025–2026) no Departamento de Estatística da Universidade Federal Fluminense."),
    p("Autor: ", strong("Gabriel Gonçalves"), ", Bacharelado em Estatística (UFF). Orientador: Prof. Rafael Erbisti."),
    p("Implementação em R: filtro e suavizador de Kalman com fator de desconto, estimação de V por máxima verossimilhança, transformação de Almon e este painel em Shiny."),
    p("Limitações: artefato de borda do polinômio de Almon nas últimas defasagens; conversão aproximada de semanas para meses; \\(\\delta\\) escolhido pelo analista; uma única covariável no DLM. ",
      "Próximos passos: precipitação, umidade e um DLM com várias defasagens."),
    p("Referências: Almon (1965), Econometrica 33(1); West & Harrison (1997), ", em("Bayesian Forecasting and Dynamic Models"), ".")
  )
)

ui <- page_navbar(
  title = "Dengue e temperatura: modelos dinâmicos",
  theme = tema,
  header = withMathJax(),
  aba_visao, aba_resultados, aba_explorar, aba_lab_kalman, aba_lab_almon, aba_sobre
)

# ---- Servidor ----------------------------------------------------------------
server <- function(input, output, session) {

  # Resultados do relatório --------------------------------------------------
  output$res_conteudo <- renderUI({
    tabela <- function(df, nomes) {
      names(df) <- nomes
      tags$table(class = "table table-sm table-striped",
                 tags$thead(tags$tr(lapply(nomes, tags$th))),
                 tags$tbody(lapply(seq_len(nrow(df)), function(i)
                   tags$tr(lapply(df[i, ], function(v) tags$td(if (is.numeric(v)) fmt(v, if (v > 100) 0 else 3) else v))))))
    }
    fig <- function(arq, legenda) card(full_screen = TRUE, tags$img(src = paste0("figuras/", arq), class = "img-fluid"),
                                       p(class = "small text-muted", legenda))
    nivel <- input$res_nivel; modelo <- input$res_modelo

    if (nivel == "Brasil" && modelo == "almon") {
      tagList(
        fig("almon_efeito_brasil.png", "Efeito percentual de +1 °C por defasagem semanal, com intervalo de confiança de 95%. Os lags 17–20 são artefato de borda do polinômio."),
        card(card_header("Leitura"), p("O efeito é positivo e significativo entre 2 e 12 semanas, com pico em 5 semanas (+6,8%). R² = 0,912."))
      )
    } else if (nivel == "Brasil") {
      tagList(
        fig("ajuste_brasil_defasado.png", "DLM com temperatura defasada em 1 mês. Faixa: intervalo de credibilidade de 95% do ajustado."),
        card(card_header("Leitura"),
             p("Com a defasagem de 1 mês o pseudo-R² sobe de 0,225 para 0,250. O modelo segue a sazonalidade, mas o surto de 2024 fica fora da faixa de credibilidade: a temperatura sozinha não explica sua magnitude."),
             p("A suavização reduz em cerca de 30% a largura do intervalo de credibilidade de \\(\\theta_t\\), mas o pseudo-R² cai para 0,221."))
      )
    } else if (nivel == "Regiões" && modelo == "almon") {
      tagList(
        fig("almon_efeito_regioes.png", "Efeito percentual por defasagem e região. Faixa cinza: zona de artefato de borda."),
        card(card_header("Resumo por região"),
             tabela(almon_reg, c("Recorte", "R²", "Lag do pico (semanas)", "Efeito no pico (%)")),
             p(class = "small", "Sudeste e Sul têm os melhores ajustes. No Sul o efeito é quase estável ao longo das defasagens, sem pico definido."))
      )
    } else if (nivel == "Regiões") {
      tagList(
        navset_card_tab(
          nav_panel("Filtrado", tags$img(src = "figuras/ajuste_regioes.png", class = "img-fluid")),
          nav_panel("Suavizado", tags$img(src = "figuras/ajuste_regioes_suavizado.png", class = "img-fluid")),
          nav_panel(HTML("&theta;<sub>t</sub> por região"), tags$img(src = "figuras/theta_regioes.png", class = "img-fluid"))
        ),
        card(card_header("Resumo do DLM"),
             tabela(dlm_reg, c("Recorte", "Defasagem (meses)", "V estimado", "Pseudo-R² filtrado", "Pseudo-R² suavizado")),
             p(class = "small", "A suavização piora o pseudo-R² em todas as regiões. Nos estados, só melhora em seis do Norte e Nordeste, de séries mais ruidosas."))
      )
    } else if (modelo == "almon") {
      tagList(
        fig("almon_efeito_estados.png", "Efeito percentual por defasagem para as 26 UFs analisadas (Espírito Santo excluído)."),
        card(card_header("Leitura"), p("Estados populosos do Sul e Sudeste têm curvas suaves (Paraná R² 0,93, Minas Gerais 0,90, São Paulo 0,87). Estados menores têm curvas ruidosas (Mato Grosso do Sul 0,25)."))
      )
    } else {
      nomes <- c(centro_oeste = "Centro-Oeste", nordeste = "Nordeste", norte = "Norte", sudeste = "Sudeste", sul = "Sul")
      tagList(
        fig(paste0("ajuste_estados_", input$res_regiao, ".png"),
            paste("DLM com defasagem, estados do", nomes[input$res_regiao], "- faixa: intervalo de credibilidade de 95%.")),
        card(card_header("Leitura"), p("Nos estados, o pseudo-R² filtrado vai de 0,193 (Maranhão) a 0,506 (Sergipe), com média de 0,318. Os picos de 2024 são subestimados em quase todos."))
      )
    }
  })

  # Explore o DLM -------------------------------------------------------------
  serie_escolhida <- reactive({
    s <- series[series$unidade == input$exp_recorte, ]
    s[order(s$data), ]
  })
  ajuste <- reactive({
    s <- serie_escolhida()
    aj <- ajustar_dlm_regressao(s$tx_incidencia, s$temp_media, lag = input$exp_lag, delta = input$exp_delta)
    aj$dados$data <- s$data[aj$dados$t]
    aj
  })

  output$exp_aviso <- renderUI({
    if (usando_exemplo) {
      div(class = "alert alert-warning",
          strong("Dados de exemplo (sintéticos)."),
          " Esta aba está rodando com números inventados para demonstrar o modelo. ",
          "Com a base real, rode scripts/01_exportar_series_agregadas.R e o painel passa a usar as séries agregadas do SINAN, ERA5 e IBGE.")
    }
  })

  metrica <- function(titulo, valor, sub = NULL) value_box(title = titulo, value = valor, if (!is.null(sub)) p(sub), theme = "bg-light")
  output$exp_m1 <- renderUI({
    aj <- ajuste(); v <- input$exp_versao
    metrica(paste("Pseudo-R²", if (v == "filtrado") "filtrado" else "suavizado"),
            fmt(if (v == "filtrado") aj$pseudo_r2_filtrado else aj$pseudo_r2_suavizado),
            "1 − SQR/SQT entre observado e ajustado")
  })
  output$exp_m2 <- renderUI(metrica("V estimado (MV)", fmt(ajuste()$V, 1), "variância da observação"))
  output$exp_m3 <- renderUI(metrica("Memória do coeficiente", paste0("≈ ", fmt(1 / (1 - input$exp_delta), 0), " meses"), "1 / (1 − δ)"))

  output$exp_ajuste <- renderPlotly({
    d <- ajuste()$dados; v <- input$exp_versao
    cor <- if (v == "filtrado") cores$filtro else cores$suav
    plot_ly(d, x = ~data) |>
      add_ribbons(ymin = d[[paste0("ajustado_", v, "_inf")]], ymax = d[[paste0("ajustado_", v, "_sup")]],
                  name = "Credibilidade 95%", fillcolor = paste0(cor, "33"), line = list(width = 0)) |>
      add_lines(y = d[[paste0("ajustado_", v)]], name = "Ajustado", line = list(color = cor, width = 2.5)) |>
      add_trace(y = ~y, name = "Observado", type = "scatter", mode = "lines+markers",
                line = list(color = cores$obs), marker = list(color = cores$obs, size = 5)) |>
      layout(yaxis = list(title = "Casos por 100 mil hab."), xaxis = list(title = ""),
             legend = list(orientation = "h", y = -0.15), hovermode = "x unified")
  })

  output$exp_theta <- renderPlotly({
    d <- ajuste()$dados; v <- input$exp_versao
    cor <- if (v == "filtrado") cores$filtro else cores$suav
    plot_ly(d, x = ~data) |>
      add_ribbons(ymin = d[[paste0("theta_", v, "_inf")]], ymax = d[[paste0("theta_", v, "_sup")]],
                  name = "Credibilidade 95%", fillcolor = paste0(cor, "33"), line = list(width = 0)) |>
      add_lines(y = d[[paste0("theta_", v)]], name = "θ<sub>t</sub>", line = list(color = cor, width = 2.5)) |>
      layout(yaxis = list(title = "θ<sub>t</sub>"), xaxis = list(title = ""), showlegend = FALSE, hovermode = "x unified")
  })

  # Laboratório Kalman ------------------------------------------------------------
  sim_lk <- reactive({
    set.seed(input$lk_seed)
    T <- input$lk_T; V <- input$lk_V; W <- input$lk_W
    mu <- cumsum(c(rnorm(1), rnorm(T - 1, 0, sqrt(W))))
    y <- mu + rnorm(T, 0, sqrt(V))
    fil <- filtro_kalman(y, F = 1, V = V, W = W, m0 = 0, C0 = 100)
    suv <- suavizar_kalman(fil)
    data.frame(t = 1:T, y = y, mu = mu,
               mf = fil$m[, 1], sf = sqrt(fil$C[1, 1, ]),
               ms = suv$Ms[, 1], ss = sqrt(suv$Cs[1, 1, ]))
  })
  output$lk_m1 <- renderUI({ d <- sim_lk(); metrica("Cobertura do filtro", paste0(fmt(100 * mean(abs(d$mu - d$mf) <= 1.96 * d$sf), 1), "%"), "estado verdadeiro dentro da faixa de 95%") })
  output$lk_m2 <- renderUI({ d <- sim_lk(); metrica("Cobertura do suavizador", paste0(fmt(100 * mean(abs(d$mu - d$ms) <= 1.96 * d$ss), 1), "%"), "mesma faixa, usando a série toda") })
  output$lk_m3 <- renderUI({ d <- sim_lk(); metrica("Faixa mais estreita", paste0(fmt(100 * (1 - mean(d$ss) / mean(d$sf)), 0), "%"), "redução média da largura com o suavizador") })
  output$lk_plot <- renderPlotly({
    d <- sim_lk()
    p <- plot_ly(d, x = ~t) |>
      add_markers(y = ~y, name = "Observação Y<sub>t</sub>", marker = list(color = "#9E9E9E", size = 4)) |>
      add_ribbons(ymin = ~mf - 1.96 * sf, ymax = ~mf + 1.96 * sf, name = "Credibilidade 95% (filtro)",
                  fillcolor = paste0(cores$filtro, "26"), line = list(width = 0)) |>
      add_lines(y = ~mf, name = "Filtro m<sub>t</sub>", line = list(color = cores$filtro, width = 2))
    if (isTRUE(input$lk_suav)) {
      p <- p |>
        add_ribbons(ymin = ~ms - 1.96 * ss, ymax = ~ms + 1.96 * ss, name = "Credibilidade 95% (suavizador)",
                    fillcolor = paste0(cores$suav, "26"), line = list(width = 0)) |>
        add_lines(y = ~ms, name = "Suavizador M<sub>s</sub>[t]", line = list(color = cores$suav, width = 2))
    }
    p |> add_lines(y = ~mu, name = "Estado verdadeiro μ<sub>t</sub>", line = list(color = "black", width = 1.5, dash = "dot")) |>
      layout(xaxis = list(title = "t"), yaxis = list(title = ""), legend = list(orientation = "h", y = -0.15))
  })

  # Laboratório Almon -----------------------------------------------------------
  sim_la <- reactive({
    set.seed(input$la_seed)
    k <- input$la_k; T <- input$la_T; j <- 0:k
    beta <- switch(input$la_cenario,
      parabola   = 0.05 + 0.15 * j - 0.018 * j^2,
      decaimento = 0.5 * exp(-0.25 * j) - 0.03,
      dengue     = 0.3 * (j / 5) * exp(1 - j / 5))
    x <- rnorm(T + k)
    X <- sapply(0:k, function(l) x[(k + 1 - l):(T + k - l)])
    y <- 1 + as.vector(X %*% beta) + rnorm(T, 0, input$la_sigma)
    fit <- almon_ajustar(c(rep(NA, k), y), x, k = k, n = input$la_n)
    cbind(fit$coeficientes, verdadeiro = beta, r2 = fit$r2)
  })
  output$la_plot <- renderPlotly({
    d <- sim_la()
    plot_ly(d, x = ~lag) |>
      add_ribbons(ymin = ~inferior, ymax = ~superior, name = "IC 95% (confiança)",
                  fillcolor = "#2C7FB833", line = list(width = 0)) |>
      add_trace(y = ~beta, name = "Estimado", type = "scatter", mode = "lines+markers",
                line = list(color = cores$temp), marker = list(color = cores$temp)) |>
      add_trace(y = ~verdadeiro, name = "Verdadeiro", type = "scatter", mode = "lines+markers",
                line = list(color = "black", dash = "dot"), marker = list(color = "black", symbol = "x")) |>
      layout(xaxis = list(title = "Defasagem j", dtick = 1), yaxis = list(title = "β<sub>j</sub>"),
             legend = list(orientation = "h", y = -0.2))
  })
  output$la_resumo <- renderUI({
    d <- sim_la()
    cobre <- mean(d$verdadeiro >= d$inferior & d$verdadeiro <= d$superior)
    p(class = "text-muted",
      sprintf("R² = %s. O intervalo de confiança contém o valor verdadeiro em %s%% das defasagens. ",
              fmt(d$r2[1]), fmt(100 * cobre, 0)),
      if (input$la_n < 2 && input$la_cenario != "decaimento") "Grau baixo demais: o polinômio não tem curvatura para seguir a curva verdadeira." else NULL)
  })
}

shinyApp(ui, server)

# Dengue e temperatura: modelos dinâmicos bayesianos

**Quantas semanas o calor leva para virar casos de dengue, e esse efeito é o mesmo em todo o Brasil?**

Projeto de iniciação científica (PIBIC/UFF, 2025–2026) no Departamento de Estatística da Universidade Federal Fluminense, orientado pelo Prof. Rafael Erbisti. Combina **defasagens distribuídas de Almon** e **modelos dinâmicos lineares (DLM) com filtro e suavizador de Kalman** para medir o efeito defasado da temperatura sobre a incidência de dengue no Brasil, em 5 regiões e 26 unidades federativas, de 2022 a 2024.

<p align="center">
  <img src="figuras/almon_efeito_brasil.png" width="85%" alt="Efeito percentual da temperatura por defasagem semanal, Brasil">
</p>

## Principais resultados

- **Pico em 5 semanas.** No Brasil, o efeito da temperatura é positivo e significativo entre 2 e 12 semanas de defasagem. No pico, 1 °C a mais se associa a uma incidência **6,8% maior** (IC 95%: 4,9% a 8,7%), com $R^2 = 0{,}912$.
- **Heterogeneidade regional.** Sudeste e Sul têm os melhores ajustes ($R^2 > 0{,}93$). O pico ocorre em 5 semanas no Sudeste e em 6 no Norte, Nordeste e Centro-Oeste; no Sul o efeito é quase estável ao longo das defasagens.
- **O coeficiente muda no tempo.** No DLM, o efeito da temperatura permanece positivo e sobe no surto de 2024. Usar a temperatura do mês anterior eleva o pseudo-$R^2$ nacional de 0,225 para 0,250.
- **A temperatura não explica tudo.** O modelo acompanha a sazonalidade, mas os picos de 2024 ficam fora da faixa de credibilidade em vários estados. Outros fatores pesaram no surto.
- **Suavizar não é sempre melhor.** O suavizador estreita em cerca de 30% o intervalo de credibilidade do coeficiente nacional, mas piora o ajuste em todas as regiões. Só melhora em seis estados do Norte e Nordeste, de séries mais ruidosas.

<p align="center">
  <img src="figuras/ajuste_brasil_defasado.png" width="85%" alt="Incidência observada e ajustada pelo DLM, Brasil">
</p>

## Painel interativo

**Acesse online:** [Dengue e temperatura no Posit Connect Cloud](https://connect.posit.cloud/gonbriel/content/01a2aa10-b632-e047-0e3e-bc0ef60d15bb)

O painel em Shiny (`app.R`) tem seis abas:

| Aba | O que mostra |
|---|---|
| Visão geral | A pergunta, os números principais e os dados usados |
| Resultados | Figuras e tabelas do relatório por recorte (Brasil, regiões, estados) e por modelo |
| Explore o DLM | Ajusta o DLM ao vivo: escolha o recorte, a defasagem e o fator de desconto $\delta$ e veja o ajuste, o pseudo-$R^2$ e $\theta_t$ |
| Laboratório: Kalman | Simula um Local Level Model e mostra o filtro e o suavizador recuperando o estado escondido |
| Laboratório: Almon | Gera dados com uma curva de defasagens conhecida e mostra quanto o polinômio recupera |
| Sobre | Autor, orientação, limitações e referências |

```r
install.packages(c("shiny", "bslib", "plotly"))
shiny::runApp()   # na raiz do repositório
```

Para atualizar o `manifest.json` depois de mudar o painel: `rsconnect::writeManifest()`.

Sem a base real, a aba *Explore o DLM* roda com dados **sintéticos** (`data/exemplo_sintetico.csv`) e avisa isso na tela. Veja [Dados](#dados) para usar as séries reais.

## Método

### 1. Defasagens distribuídas com a transformação de Almon

O modelo de defasagens distribuídas relaciona a resposta de hoje com a covariável de hoje e de semanas anteriores:

$$y_t = \alpha + \sum_{j=0}^{k} \beta_j x_{t-j} + \varepsilon_t$$

- $y_t$: logaritmo da taxa de incidência semanal (casos por 100 mil habitantes) na semana $t$;
- $\alpha$: intercepto;
- $x_{t-j}$: temperatura média $j$ semanas antes;
- $\beta_j$: efeito da temperatura com $j$ semanas de defasagem;
- $k$: defasagem máxima (aqui, $k = 20$ semanas);
- $\varepsilon_t$: erro aleatório, $\varepsilon_t \sim \mathcal{N}(0, \sigma^2)$.

Estimar 21 coeficientes $\beta_j$ separados gera multicolinearidade, porque temperaturas de semanas vizinhas são muito parecidas. A transformação de Almon impõe que os $\beta_j$ sigam um polinômio de grau $n$ em $j$:

$$\beta_j = \sum_{i=0}^{n} \theta_i \, j^i$$

- $\theta_i$: coeficiente do termo de grau $i$ do polinômio;
- $n$: grau do polinômio (aqui, $n = 3$).

Substituindo e trocando a ordem das somas, o modelo vira uma regressão linear comum com apenas $n + 2$ parâmetros:

$$y_t = \alpha + \sum_{i=0}^{n} \theta_i z_{it} + \varepsilon_t, \qquad z_{it} = \sum_{j=0}^{k} j^i x_{t-j}$$

- $z_{it}$: variável transformada, uma soma das temperaturas defasadas ponderada por $j^i$.

Os $\theta_i$ saem por mínimos quadrados (igual à máxima verossimilhança sob erros normais). Os $\beta_j$ são recuperados por $\boldsymbol\beta = H\boldsymbol\theta$, com $H_{ji} = j^i$, e suas variâncias por $\text{Var}(\hat{\boldsymbol\beta}) = H\,\text{Var}(\hat{\boldsymbol\theta})\,H^\top$. Como a resposta está em log, o efeito percentual de 1 °C a mais é $(e^{\hat\beta_j} - 1) \times 100$.

> O polinômio sem restrição de extremidade infla as últimas defasagens (lags 17–20). Esse aumento é um **artefato de borda**, não um efeito tardio real, e foi excluído na escolha do pico.

### 2. Modelo dinâmico linear e filtro de Kalman

O DLM tem uma equação de observação e uma de evolução:

$$Y_t = F_t^\top \theta_t + v_t, \quad v_t \sim \mathcal{N}(0, V) \qquad\qquad \theta_t = G_t\,\theta_{t-1} + w_t, \quad w_t \sim \mathcal{N}(0, W_t)$$

- $Y_t$: taxa de incidência mensal no mês $t$;
- $F_t$: regressor; aqui, a temperatura média defasada, $F_t = x_{t-\ell}$;
- $\ell$: defasagem em meses, tirada do pico do Almon de cada recorte (semanas $\div$ 4,345, arredondado);
- $\theta_t$: coeficiente dinâmico da temperatura, o estado que muda no tempo;
- $G_t$: matriz de evolução; aqui $G_t = 1$, um passeio aleatório;
- $v_t$, $V$: erro de observação e sua variância;
- $w_t$, $W_t$: erro de evolução e sua variância.

O filtro de Kalman atualiza a crença sobre $\theta_t$ a cada novo mês:

| Passo | Fórmula | Significado |
|---|---|---|
| Variância a priori | $R_t = G_t C_{t-1} G_t^\top / \delta$ | incerteza sobre $\theta_t$ antes de ver $Y_t$ |
| Variância preditiva | $Q_t = F_t^\top R_t F_t + V$ | incerteza da previsão de $Y_t$ |
| Ganho de Kalman | $A_t = R_t F_t / Q_t$ | quanto o novo dado move a estimativa |
| Erro de previsão | $e_t = Y_t - F_t^\top m_{t-1}$ | surpresa do mês |
| Média a posteriori | $m_t = G_t m_{t-1} + A_t e_t$ | estimativa atualizada de $\theta_t$ |
| Variância a posteriori | $C_t = R_t - A_t Q_t A_t^\top$ | incerteza atualizada |

Aqui $m_t$ e $C_t$ são a média e a variância de $\theta_t$ dado o que se observou até $t$, e $\delta$ é o fator de desconto.

**Por que fator de desconto.** Estimar $V$ e $W$ juntos por máxima verossimilhança, com 36 meses, degenera: $\hat V \to 0$ e $\hat W$ cresce sem limite, e o coeficiente passa a "perseguir" cada ponto. Por isso $W_t$ é definido pelo fator de desconto $\delta = 0{,}90$ (memória de cerca de $1/(1-\delta) = 10$ meses), e só $V$ é estimado, maximizando

$$\ell(V) = -\frac{1}{2}\sum_{t=1}^{T}\left[\log(2\pi Q_t) + \frac{e_t^2}{Q_t}\right]$$

em que $T$ é o número de meses, e $e_t$ e $Q_t$ vêm do próprio filtro.

**Suavizador.** O suavizador refaz a estimativa de trás para frente, usando a série toda ($D_T$) em vez de só o passado ($D_t$):

$$J_t = C_t G_{t+1}^\top R_{t+1}^{-1}, \qquad M_s[t] = m_t + J_t\,(M_s[t+1] - a_{t+1}), \qquad C_s[t] = C_t + J_t\,(C_s[t+1] - R_{t+1})\,J_t^\top$$

- $J_t$: ganho de suavização;
- $M_s[t]$, $C_s[t]$: média e variância suavizadas de $\theta_t$;
- $a_{t+1} = G_{t+1} m_t$: média a priori do mês seguinte.

**Faixa do ajustado.** Como $F_t$ é observado, $\text{Var}(F_t\hat\theta_t) = F_t^2\,\text{Var}(\hat\theta_t)$. As faixas do Kalman são **intervalos de credibilidade** (bayesianos); as do Almon são **intervalos de confiança** (clássicos).

**Pseudo-$R^2$.** $1 - \text{SQR}/\text{SQT}$, em que SQR é a soma dos quadrados dos resíduos entre observado e ajustado $F_t\hat\theta_t$ e SQT é a soma dos quadrados em torno da média.

## Dados

| Fonte | Variável | Resolução |
|---|---|---|
| SINAN / DATASUS | casos notificados de dengue | município × semana epidemiológica |
| ERA5 / Copernicus | temperatura média (reanálise, agregada aos polígonos municipais) | município × semana |
| IBGE | população e malha municipal | município × ano |

Agregação para Brasil, regiões e estados:

- **taxa de incidência** = soma dos casos ÷ soma da população × 100 mil (não é a média das taxas municipais);
- **temperatura** = média simples entre os municípios, sem ponderar pela população, por ser uma condição ambiental do território.

O Espírito Santo ficou fora do nível estadual por inconsistências nos registros do SINAN no período.

A base municipal limpa não está neste repositório. Para gerar as séries agregadas que o painel usa:

```bash
Rscript scripts/01_exportar_series_agregadas.R caminho/para/dados_mensal_limpo.rds
# grava data/series_mensais.csv
```

## Estrutura

```
R/
  kalman.R        filtro, filtro com desconto, suavizador, estimação de V, pseudo-R²
  almon.R         transformação de Almon, ajuste e recuperação dos beta_j com IC
scripts/
  00_gerar_dados_exemplo.R        dados sintéticos para demonstração
  01_exportar_series_agregadas.R  base municipal -> séries de Brasil, regiões e UFs
  02_simulacao_local_level.R      validação do filtro e do suavizador por simulação
app.R             painel Shiny
manifest.json     pacotes do painel, para publicar no Posit Connect Cloud
resultados/       tabelas do relatório final (CSV)
figuras/          figuras do relatório final
tests/            testes das funções (testthat)
```

Para rodar os testes: `Rscript tests/testar_funcoes.R`.

## Validação por simulação

Com um Local Level Model simulado ($T = 200$, $V = 1$, $W = 0{,}5$, semente 2026), o estado verdadeiro cai dentro da faixa de credibilidade de 95% em 97% dos instantes pelo filtro e em 98,5% pelo suavizador, cuja faixa é em média 18% mais estreita.

<p align="center">
  <img src="figuras/local_level_simulacao.png" width="80%" alt="Simulação do Local Level Model">
</p>

## Limitações e próximos passos

- artefato de borda do polinômio de Almon nas últimas defasagens;
- conversão aproximada de defasagens semanais (Almon) para mensais (DLM);
- $\delta$ escolhido pelo analista, já que otimizá-lo degenera;
- uma única covariável e uma única defasagem no DLM.

Próximos passos: incluir precipitação e umidade e montar um DLM bayesiano com várias defasagens ao mesmo tempo.

## Referências

- ALMON, S. The distributed lag between capital appropriations and expenditures. *Econometrica*, v. 33, n. 1, p. 178–196, 1965.
- WEST, M.; HARRISON, J. *Bayesian Forecasting and Dynamic Models*. 2. ed. New York: Springer, 1997.

## Autor

**Gabriel Gonçalves**, Bacharelado em Estatística, Universidade Federal Fluminense. Orientação: Prof. Rafael Erbisti. Bolsa PIBIC/UFF.

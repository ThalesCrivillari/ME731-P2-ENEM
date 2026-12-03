# P2 de ME731: componentes principais das notas do ENEM antes e depois do ChatGPT
# Thales de Souza Crivillari, RA 236312

pacotes <- c("data.table", "dplyr", "tidyr", "readr", "ggplot2", "patchwork", "ggrepel")
faltam <- pacotes[!pacotes %in% rownames(installed.packages())]
if (length(faltam)) install.packages(faltam, repos = "https://cloud.r-project.org")

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(tidyr); library(readr)
  library(ggplot2); library(patchwork); library(ggrepel)
})
set.seed(236312)
dir.create("figuras", showWarnings = FALSE)
theme_set(theme_bw(base_size = 9))

ANOS    <- c(2019, 2022, 2023, 2024, 2025)
ANO_REF <- 2022
N_MIN   <- 30
B       <- 1000
B_ROB   <- 500
URL_GITHUB <- "https://raw.githubusercontent.com/ThalesCrivillari/ME731-P2-ENEM/main/dados_por_rede/enem_mun_%d.csv"

VARS <- c("CN", "CH", "LC", "MT", "C1", "C2", "C3", "C4", "C5")
NOMES <- c(CN = "Ciências da Natureza", CH = "Ciências Humanas", LC = "Linguagens",
           MT = "Matemática", C1 = "C1 norma culta", C2 = "C2 tema e repertório",
           C3 = "C3 argumentação", C4 = "C4 coesão", C5 = "C5 proposta de intervenção")
BLOCO <- c(CN = "objetiva", CH = "objetiva", LC = "objetiva", MT = "objetiva",
           C1 = "redação", C2 = "redação", C3 = "redação", C4 = "redação", C5 = "redação")
OB <- VARS[BLOCO == "objetiva"]
RE <- VARS[BLOCO == "redação"]
REGIOES <- c("1" = "Norte", "2" = "Nordeste", "3" = "Sudeste", "4" = "Sul", "5" = "Centro-Oeste")

graus <- function(cosseno) acos(pmin(pmax(cosseno, -1), 1)) * 180 / pi

salva_fig <- function(arq, g, ...) {
  ggsave(arq, g, ...)
  if (interactive()) print(g)
}

agreg_rede <- as_tibble(rbindlist(lapply(ANOS, function(ano) fread(sprintf(URL_GITHUB, ano)))))
agreg <- agreg_rede |> filter(rede == "total")
anos <- sort(unique(agreg$ano))
if (!ANO_REF %in% anos) stop("Falta o ano de referencia ", ANO_REF)
print(anos)

munis <- agreg |> filter(n >= N_MIN) |> group_by(MUN) |>
  summarise(k = n_distinct(ano), .groups = "drop") |>
  filter(k == length(anos)) |> pull(MUN) |> sort()
dados <- agreg |> filter(MUN %in% munis) |> arrange(ano, MUN) |>
  mutate(regiao = factor(REGIOES[substr(MUN, 1, 1)], levels = REGIOES))
print(length(munis))

X <- lapply(setNames(anos, anos), function(a)
  as.matrix(dados[dados$ano == a, VARS]))

# Descritiva
print(sapply(X, colMeans))
print(sapply(X, function(M) apply(M, 2, sd)))
tam <- dados |> group_by(ano) |>
  summarise(municipios = n(), alunos = sum(n), media_por_mun = mean(n),
            pct_privada = 100 * weighted.mean(privada, n, na.rm = TRUE))
print(as.data.frame(tam))

# Correlacoes e angulos entre as variaveis
# Com dados padronizados, a correlacao entre duas variaveis e o cosseno do angulo
# entre os seus vetores (centrados) no espaco dos municipios.
cors <- lapply(X, cor)
ang_var <- bind_rows(lapply(anos, function(a) {
  R <- cors[[as.character(a)]]
  tibble(ano = a,
         objetivas = mean(graus(R[OB, OB][upper.tri(R[OB, OB])])),
         redacao = mean(graus(R[RE, RE][upper.tri(R[RE, RE])])),
         objetivas_x_redacao = mean(graus(R[OB, RE])),
         C5_x_C1a4 = mean(graus(R["C5", c("C1", "C2", "C3", "C4")])))
}))
print(lapply(cors, round, 3))
print(as.data.frame(ang_var))

cor_long <- bind_rows(lapply(anos, function(a) {
  R <- cors[[as.character(a)]]
  expand.grid(v1 = VARS, v2 = VARS) |> mutate(r = R[cbind(v1, v2)], ano = a)
})) |> mutate(v1 = factor(v1, VARS), v2 = factor(v2, rev(VARS)))
g_cor <- ggplot(cor_long, aes(v1, v2, fill = r)) + geom_tile() +
  geom_text(aes(label = sub("^(-?)0\\.", "\\1.", sprintf("%.2f", r))), size = 2) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b",
                       limits = c(-1, 1), name = "r") +
  facet_wrap(~ano, nrow = 1) + labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5))
salva_fig("figuras/correlacoes.png", g_cor, width = 9, height = 2.8, dpi = 150)

# Componentes principais
# ACP da matriz de correlacao (J&W, secoes 8.2 e 8.3). Os sinais dos autovetores sao
# arbitrarios: no ano de referencia, o CP1 fica com soma positiva e os demais com a
# maior carga positiva; nos outros anos, cada CP fica com o sinal mais proximo do
# CP correspondente da referencia.
acp <- function(M) {
  e <- eigen(cor(M), symmetric = TRUE)
  E <- e$vectors; dimnames(E) <- list(VARS, paste0("CP", seq_along(VARS)))
  list(lambda = e$values, E = E)
}
sinal_ref <- function(E) {
  s <- c(sign(sum(E[, 1])), apply(E[, -1, drop = FALSE], 2, function(v) sign(v[which.max(abs(v))])))
  s[s == 0] <- 1
  sweep(E, 2, s, "*")
}
alinha <- function(E, Eref) {
  s <- sign(colSums(E * Eref)); s[s == 0] <- 1
  sweep(E, 2, s, "*")
}
p <- length(VARS); n_mun <- length(munis)
res <- lapply(X, acp)
ref <- as.character(ANO_REF)
res[[ref]]$E <- sinal_ref(res[[ref]]$E)
for (a in names(res)) if (a != ref) {
  res[[a]]$E <- alinha(res[[a]]$E, res[[ref]]$E)
  d12 <- abs(colSums(res[[a]]$E[, 1:2] * res[[ref]]$E[, 1:2]))
  if (any(d12 < 0.5)) warning("Ano ", a, ": CP1 ou CP2 parece ter trocado de ordem ",
                              "com outro (|cos| < 0,5 com a referencia)")
}

# Autovalores com IC assintotico de 95% (J&W, equacao 33 do capitulo 8; supoe normalidade, aqui
# razoavel porque cada observacao e uma media de pelo menos N_MIN alunos)
z <- qnorm(0.975)
autoval <- bind_rows(lapply(anos, function(a) {
  l <- res[[as.character(a)]]$lambda
  tibble(Ano = a, CP = 1:p, lambda = l, prop = 100 * l / p, acum = cumsum(100 * l / p),
         li = l / (1 + z * sqrt(2 / n_mun)), ls = l / (1 - z * sqrt(2 / n_mun)))
}))
print(lapply(X, function(M) summary(prcomp(M, scale. = TRUE))))
print(as.data.frame(autoval |> filter(CP <= 4)))

g_scree <- ggplot(autoval, aes(CP, prop, colour = factor(Ano))) + geom_line() + geom_point() +
  scale_x_continuous(breaks = 1:p) +
  labs(x = "Componente", y = "% da variância", colour = "Ano")
salva_fig("figuras/scree.png", g_scree, width = 5, height = 3, dpi = 150)

# Correlacao entre variavel e componente = cosseno do angulo (J&W, Resultado 8.3):
# r(Y_i, Z_k) = e_ik * sqrt(lambda_i). Como os CPs sao ortogonais, a soma dos
# cossenos ao quadrado de cada variavel em todos os CPs e 1.
carga <- function(r) sweep(r$E, 2, sqrt(r$lambda), "*")
for (a in names(res)) {
  s <- rowSums(carga(res[[a]])^2)
  stopifnot(max(abs(s - 1)) < 1e-8)
}

ang_cp <- bind_rows(lapply(anos, function(a) {
  L <- carga(res[[as.character(a)]])
  tibble(ano = a, var = VARS, r1 = L[, 1], r2 = L[, 2], r3 = L[, 3],
         q12 = L[, 1]^2 + L[, 2]^2)
})) |> mutate(a1 = graus(r1), a2 = graus(r2), a3 = graus(r3))

print(lapply(res, function(r) round(r$E[, 1:3], 3)))
print(as.data.frame(ang_cp))

# Variaveis suplementares: nao entram no calculo, mas o angulo com os CPs mostra
# onde elas caem no mesmo circulo
escores <- function(M, r) scale(M) %*% r$E
sup <- bind_rows(lapply(anos, function(a) {
  Y <- escores(X[[as.character(a)]], res[[as.character(a)]])
  dd <- dados |> filter(ano == a)
  bind_rows(
    tibble(var = "% escola privada", r1 = cor(dd$privada, Y[, 1], use = "complete.obs"),
           r2 = cor(dd$privada, Y[, 2], use = "complete.obs")),
    tibble(var = "log(nº de alunos)", r1 = cor(log(dd$n), Y[, 1]), r2 = cor(log(dd$n), Y[, 2]))
  ) |> mutate(ano = a)
})) |> mutate(a1 = graus(r1), a2 = graus(r2))
print(as.data.frame(sup))

circ <- tibble(t = seq(0, 2 * pi, length.out = 200), x = cos(t), y = sin(t))
pct <- autoval |> filter(CP <= 2) |> select(Ano, CP, prop) |>
  pivot_wider(names_from = CP, values_from = prop, names_prefix = "p") |>
  mutate(rot = sprintf("%d  (CP1 %.0f%%, CP2 %.0f%%)", Ano, p1, p2))
lab_ano <- setNames(pct$rot, pct$Ano)
g_circ <- ggplot() +
  geom_path(data = circ, aes(x, y), colour = "grey60") +
  geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
  geom_segment(data = ang_cp, aes(0, 0, xend = r1, yend = r2, colour = BLOCO[var]),
               arrow = arrow(length = unit(1.5, "mm"))) +
  geom_text_repel(data = ang_cp, aes(r1, r2, label = var, colour = BLOCO[var]), size = 2.4,
                  show.legend = FALSE, min.segment.length = 0.3, segment.size = 0.2,
                  max.overlaps = Inf, seed = 1) +
  geom_segment(data = sup, aes(0, 0, xend = r1, yend = r2), linetype = 2, colour = "grey30",
               arrow = arrow(length = unit(1.2, "mm"))) +
  geom_text(data = sup, aes(r1 * 1.15, r2 * 1.15, label = ifelse(grepl("privada", var), "priv", "log n")),
            size = 2.2, colour = "grey30") +
  facet_wrap(~ano, nrow = 1, labeller = as_labeller(lab_ano)) +
  coord_equal(xlim = c(-1.15, 1.15), ylim = c(-1.15, 1.15)) +
  scale_colour_manual(values = c(objetiva = "#1b7837", "redação" = "#762a83")) +
  labs(x = "cos(ângulo com o CP1)", y = "cos(ângulo com o CP2)", colour = NULL) +
  theme(legend.position = "bottom")
salva_fig("figuras/circulo_correlacoes.png", g_circ, width = 9, height = 3.4, dpi = 150)

ult <- max(anos)
comp <- ang_cp |> filter(ano %in% c(ANO_REF, ult)) |> select(var, ano, r1, r2) |>
  pivot_wider(names_from = ano, values_from = c(r1, r2))
names(comp) <- c("var", "x0", "x1", "y0", "y1")
mg <- 0.15
lim_x <- range(0, comp$x0, comp$x1) + c(-mg, mg)
lim_y <- range(0, comp$y0, comp$y1) + c(-mg, mg)
g_comp <- ggplot() +
  geom_path(data = circ, aes(x, y), colour = "grey60") +
  geom_segment(data = comp, aes(0, 0, xend = x0, yend = y0), colour = "grey60",
               arrow = arrow(length = unit(1.5, "mm"))) +
  geom_segment(data = comp, aes(0, 0, xend = x1, yend = y1, colour = BLOCO[var]),
               arrow = arrow(length = unit(1.5, "mm"))) +
  geom_text_repel(data = comp, aes(x1, y1, label = var, colour = BLOCO[var]), size = 2.8,
                  show.legend = FALSE, min.segment.length = 0.2, segment.size = 0.2,
                  max.overlaps = Inf, seed = 1) +
  coord_equal(xlim = lim_x, ylim = lim_y) +
  scale_colour_manual(values = c(objetiva = "#1b7837", "redação" = "#762a83")) +
  labs(x = "cos(ângulo com o CP1)", y = "cos(ângulo com o CP2)", colour = NULL,
       subtitle = sprintf("cinza: %d; colorido: %d", ANO_REF, ult))
salva_fig("figuras/circulo_comparacao.png", g_comp, width = 4.5, height = 4.5, dpi = 150)

Yref <- escores(X[[ref]], res[[ref]])
mult <- 0.8 * max(abs(Yref[, 1:2])) / max(abs(res[[ref]]$E[, 1:2]))
pts <- tibble(y1 = Yref[, 1], y2 = Yref[, 2], regiao = dados$regiao[dados$ano == ANO_REF])
setas <- tibble(var = VARS, x = mult * res[[ref]]$E[, 1], y = mult * res[[ref]]$E[, 2])
g_bi <- ggplot(pts, aes(y1, y2)) + geom_point(aes(colour = regiao), size = 0.5, alpha = 0.5) +
  geom_segment(data = setas, aes(0, 0, xend = x, yend = y),
               arrow = arrow(length = unit(1.5, "mm"))) +
  geom_label_repel(data = setas, aes(x, y, label = var), size = 2.4, label.size = 0,
                   min.segment.length = 0.2, max.overlaps = Inf, seed = 1) +
  labs(x = "CP1", y = "CP2", colour = "Região", subtitle = paste("Biplot,", ANO_REF)) +
  guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1)))
salva_fig("figuras/biplot.png", g_bi, width = 6, height = 4.2, dpi = 150)

ang_anos <- function(Eref, E) {
  c(cp1 = graus(abs(sum(Eref[, 1] * E[, 1]))),
    cp2 = graus(abs(sum(Eref[, 2] * E[, 2]))),
    cp3 = graus(abs(sum(Eref[, 3] * E[, 3]))),
    plano1 = graus(max(svd(t(Eref[, 1:2]) %*% E[, 1:2])$d)),
    plano2 = graus(min(svd(t(Eref[, 1:2]) %*% E[, 1:2])$d)))
}
obs_anos <- t(sapply(anos, function(a) ang_anos(res[[ref]]$E, res[[as.character(a)]]$E)))
rownames(obs_anos) <- anos

boot <- replicate(B, {
  idx <- sample.int(n_mun, replace = TRUE)
  rb <- lapply(X, function(M) acp(M[idx, ]))
  rb[[ref]]$E <- alinha(rb[[ref]]$E, res[[ref]]$E)
  for (a in names(rb)) if (a != ref) rb[[a]]$E <- alinha(rb[[a]]$E, res[[ref]]$E)
  c(sapply(anos, function(a) graus(carga(rb[[as.character(a)]])[, 1:2])),
    sapply(anos, function(a) ang_anos(rb[[ref]]$E, rb[[as.character(a)]]$E)),
    ang_anos(res[[ref]]$E, rb[[ref]]$E)[1:3])
})
nv <- 2 * p * length(anos); na <- 5 * length(anos)
q <- function(m) apply(m, 1, quantile, c(0.025, 0.975))
ic_var <- q(boot[1:nv, , drop = FALSE])
ic_anos <- q(boot[nv + 1:na, , drop = FALSE])
colnames(ic_anos) <- paste(rep(anos, each = 5), c("cp1", "cp2", "cp3", "plano1", "plano2"), sep = "_")
ruido95 <- apply(boot[nv + na + 1:3, , drop = FALSE], 1, quantile, 0.95)

ic_cp <- expand.grid(var = VARS, cp = 1:2, ano = anos) |>
  mutate(li = ic_var[1, ], ls = ic_var[2, ]) |>
  left_join(ang_cp |> select(ano, var, a1, a2), by = c("ano", "var")) |>
  mutate(ang = ifelse(cp == 1, a1, a2))
print(ic_cp)

g_ic <- ggplot(ic_cp, aes(ang, factor(var, rev(VARS)), colour = factor(ano))) +
  geom_pointrange(aes(xmin = li, xmax = ls), position = position_dodge(width = 0.6),
                  size = 0.15) +
  geom_vline(xintercept = 90, linetype = 2, colour = "grey50") +
  facet_wrap(~ paste0("CP", cp), scales = "free_x") +
  labs(x = "ângulo com o componente (graus)", y = NULL, colour = "Ano")
salva_fig("figuras/ic_angulos.png", g_ic, width = 7, height = 3.6, dpi = 150)

print(round(obs_anos, 3))                     
print(round(ic_anos, 3))                      
print(ruido95)                         

encaixe <- function(Xc, Yc) {
  Xc <- scale(Xc, scale = FALSE); Yc <- scale(Yc, scale = FALSE)
  Xc <- Xc / sqrt(sum(Xc^2)); Yc <- Yc / sqrt(sum(Yc^2))
  s <- svd(t(Yc) %*% Xc)
  Q <- s$u %*% t(s$v)
  c(D2 = 2 - 2 * sum(s$d), giro = atan2(Q[2, 1], Q[1, 1]) * 180 / pi, reflexao = det(Q) < 0)
}
mapas <- bind_rows(lapply(anos[anos != ANO_REF], function(a) {
  Ya <- escores(X[[as.character(a)]], res[[as.character(a)]])
  pr <- encaixe(Yref[, 1:2], Ya[, 1:2])
  tibble(ano = a, D2 = pr["D2"], giro = pr["giro"],
         cor_cp1 = cor(Yref[, 1], Ya[, 1]), cor_cp2 = cor(Yref[, 2], Ya[, 2]))
}))
print(as.data.frame(mapas))

# Analise por rede
# Em 2024 o programa Pe-de-Meia vamos levar isso em conta
ang_blocos <- function(M) mean(graus(cor(M)[OB, RE]))
resumo_rede <- function(r) {
  ag <- agreg_rede |> filter(rede == r)
  mu <- ag |> filter(n >= N_MIN) |> group_by(MUN) |>
    summarise(k = n_distinct(ano), .groups = "drop") |>
    filter(k == length(anos)) |> pull(MUN) |> sort()
  Xr <- lapply(setNames(anos, anos), function(a)
    as.matrix((ag |> filter(ano == a, MUN %in% mu) |> arrange(MUN))[, VARS]))
  rr <- lapply(Xr, acp)
  rr[[ref]]$E <- sinal_ref(rr[[ref]]$E)
  for (a in names(rr)) if (a != ref) rr[[a]]$E <- alinha(rr[[a]]$E, rr[[ref]]$E)
  nm <- length(mu)
  bt <- replicate(B_ROB, {
    idx <- sample.int(nm, replace = TRUE)
    rb <- lapply(Xr, function(M) acp(M[idx, ]))
    c(sapply(anos, function(a) 100 * rb[[as.character(a)]]$lambda[2] / p),
      sapply(anos, function(a) ang_blocos(Xr[[as.character(a)]][idx, ])),
      graus(abs(sum(rb[[ref]]$E[, 2] * rr[[ref]]$E[, 2]))))
  })
  k <- length(anos)
  tibble(Rede = r, Ano = anos, Municipios = nm,
         Alunos = sapply(anos, function(a) sum(ag$n[ag$ano == a & ag$MUN %in% mu])),
         cp2 = sapply(anos, function(a) 100 * rr[[as.character(a)]]$lambda[2] / p),
         cp2_li = apply(bt[1:k, , drop = FALSE], 1, quantile, 0.025),
         cp2_ls = apply(bt[1:k, , drop = FALSE], 1, quantile, 0.975),
         blocos = sapply(anos, function(a) ang_blocos(Xr[[as.character(a)]])),
         bl_li = apply(bt[k + 1:k, , drop = FALSE], 1, quantile, 0.025),
         bl_ls = apply(bt[k + 1:k, , drop = FALSE], 1, quantile, 0.975),
         ang_cp2 = sapply(anos, function(a)
           graus(abs(sum(rr[[ref]]$E[, 2] * rr[[as.character(a)]]$E[, 2])))),
         ruido = quantile(bt[2 * k + 1, ], 0.95))
}
rob <- bind_rows(lapply(c("total", "publica", "privada"), resumo_rede))
print(as.data.frame(rob))
rob_l <- rob |> mutate(Rede = factor(c(total = "Todas", publica = "Pública", privada = "Privada")[Rede],
                                     levels = c("Todas", "Pública", "Privada")))
g_rob <- (ggplot(rob_l, aes(Ano, cp2, colour = Rede)) +
            geom_pointrange(aes(ymin = cp2_li, ymax = cp2_ls), position = position_dodge(0.3), size = 0.2) +
            geom_line(position = position_dodge(0.3)) +
            labs(x = NULL, y = "% da variância no CP2")) +
  (ggplot(rob_l, aes(Ano, blocos, colour = Rede)) +
     geom_pointrange(aes(ymin = bl_li, ymax = bl_ls), position = position_dodge(0.3), size = 0.2) +
     geom_line(position = position_dodge(0.3)) +
     labs(x = NULL, y = "ângulo médio objetivas × redação (graus)")) +
  plot_layout(guides = "collect") & geom_vline(xintercept = ANO_REF + 0.5, linetype = 2, colour = "grey50")
salva_fig("figuras/robustez.png", g_rob, width = 8, height = 3.2, dpi = 150)


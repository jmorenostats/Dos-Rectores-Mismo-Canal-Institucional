# ==============================================================================
# Modelos para la red bipartita comunicado-término y bondad de ajuste
# Comunicados de Rectoría UNAL: José Ismael Peña vs. Leopoldo Múnera
#
# Entrada: salidas/datos/matriz_bipartita.rds (la genera analisis_comunicados.R).
# Modelos:
#   (1) Erdős–Rényi bipartito: A_ij ~ Bernoulli(p), iid.
#   (2) Modelo de bloques estocásticos bipartito (Latent Block Model):
#       z_i ~ Cat(alpha), w_j ~ Cat(beta), A_ij | z_i = q, w_j = l ~ Bernoulli(pi_ql).
#       Número de bloques (Q1, Q2) elegido por ICL. Se usa sbm::estimateBipartiteSBM
#       si el paquete está instalado; si no, una implementación propia del EM
#       variacional (Govaert y Nadif, 2008) con el ICL de Keribin et al. (2015).
# Bondad de ajuste: se simulan redes desde cada modelo ajustado y se comparan con la
# red observada mediante estadísticos que el modelo no fija (grados, ciclos de
# longitud 4, modularidad y separación por rector). Valor p de Monte Carlo bilateral.
#
# Salidas para Overleaf: salidas/tablas/tab_mod_*.tex y salidas/figuras/fig_mod_*.pdf
# ==============================================================================

suppressMessages(suppressWarnings({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(igraph)
  library(knitr)
}))

RUTA_CORPUS  <- Sys.getenv("RUTA_CORPUS",
                           "C:/Users/jufem/OneDrive/Documentos/Redes/Proyecto/Comunicados Rectoria")
RUTA_SALIDAS <- Sys.getenv("RUTA_SALIDAS", file.path(dirname(RUTA_CORPUS), "salidas"))
for (d in c("figuras", "tablas", "datos")) dir.create(file.path(RUTA_SALIDAS, d), recursive = TRUE, showWarnings = FALSE)

SEMILLA   <- 2026
N_SIM     <- 1000          # redes simuladas por modelo
Q1_MAX    <- 10            # bloques máximos de comunicados que se exploran
Q2_MAX    <- 10            # bloques máximos de términos que se exploran
N_INICIOS <- 10            # inicios del EM por cada (Q1, Q2) en la implementación propia
USAR_SBM  <- requireNamespace("sbm", quietly = TRUE)   # FALSE para forzar la implementación propia
COLORES   <- c("Peña" = "#2c66b0", "Múnera" = "#c8641f")
COL_MOD   <- c("Erdős–Rényi" = "#8a8a8a", "SBM bipartito" = "#1f8a70")
set.seed(SEMILLA)
theme_set(theme_minimal(base_size = 11) +
            theme(plot.title.position = "plot", panel.grid.minor = element_blank(),
                  plot.title = element_text(face = "bold"), legend.position = "top",
                  strip.text = element_text(face = "bold", hjust = 0)))

# ------------------------------------------------------------------------------
# Funciones de exportación (mismas convenciones que analisis_comunicados.R)
# ------------------------------------------------------------------------------
guardar_tabla <- function(x, nombre, caption, digits = 3, formato = NULL) {
  x <- as.data.frame(x)
  write.csv(x, file.path(RUTA_SALIDAS, "tablas", paste0(nombre, ".csv")), row.names = FALSE, fileEncoding = "UTF-8")
  tex <- kable(x, format = "latex", booktabs = TRUE, digits = digits, caption = caption,
               label = nombre, row.names = FALSE, linesep = "")
  tex <- sub("\\begin{table}", "\\begin{table}[htbp]", tex, fixed = TRUE)
  if (!is.null(formato))
    tex <- sub("\\\\begin\\{tabular\\}(\\[t\\])?\\{[^}]*\\}", paste0("\\\\begin{tabular}{", formato, "}"), tex)
  tex <- sub("\\begin{tabular}", "\\begin{adjustbox}{max width=\\linewidth}\n\\begin{tabular}", tex, fixed = TRUE)
  tex <- sub("\\end{tabular}", "\\end{tabular}\n\\end{adjustbox}", tex, fixed = TRUE)
  writeLines(tex, file.path(RUTA_SALIDAS, "tablas", paste0(nombre, ".tex")), useBytes = TRUE)
  cat("\n==", caption, "==\n"); print(x, row.names = FALSE)
  invisible(x)
}
guardar_figura <- function(p, nombre, ancho = 8, alto = 5) {
  ggsave(file.path(RUTA_SALIDAS, "figuras", paste0(nombre, ".pdf")), p,
         width = ancho, height = alto, device = cairo_pdf)
  invisible(p)
}


# ==============================================================================
# 1. Datos
# ==============================================================================
bip    <- readRDS(file.path(RUTA_SALIDAS, "datos", "matriz_bipartita.rds"))
A      <- as.matrix(bip$A)
storage.mode(A) <- "integer"
rector <- unname(bip$rector[rownames(A)])
n <- nrow(A); p <- ncol(A); m <- sum(A)
cat("Red bipartita:", n, "comunicados x", p, "términos;", m, "aristas; densidad =", round(m / (n * p), 4), "\n")


# ==============================================================================
# 2. Estadísticos de bondad de ajuste
# ==============================================================================
# - Densidad: el ER la reproduce por construcción (control).
# - Desviación estándar del grado de comunicados y de términos: heterogeneidad.
# - Grado máximo de un término.
# - Coeficiente de agrupamiento bipartito de Robins y Alexander (2004):
#   CC4 = 4 * C4 / L3, con C4 el número de ciclos de longitud 4 (dos comunicados
#   que comparten dos términos) y L3 el número de caminos de longitud 3.
# - Modularidad de Louvain de la red bipartita: estructura de comunidades.
# - Separación por rector: Jaccard medio entre comunicados del mismo rector menos
#   Jaccard medio entre comunicados de rectores distintos.
mismo_rector <- outer(rector, rector, "==")[upper.tri(diag(n))]

estadisticos <- function(A, louvain = TRUE) {
  gr_d <- rowSums(A); gr_t <- colSums(A)
  C  <- tcrossprod(A)                                   # términos compartidos por cada par de comunicados
  cu <- C[upper.tri(C)]
  c4 <- sum(cu * (cu - 1) / 2)
  l3 <- sum(A * outer(gr_d - 1, gr_t - 1))              # caminos de longitud 3 = suma sobre aristas
  jac <- cu / pmax(outer(gr_d, gr_d, "+")[upper.tri(C)] - cu, 1)
  out <- c(`Densidad` = mean(A),
           `DE del grado (comunicados)` = sd(gr_d),
           `DE del grado (términos)` = sd(gr_t),
           `Grado máximo (términos)` = max(gr_t),
           `Agrupamiento bipartito (CC4)` = 4 * c4 / max(l3, 1),
           `Separación por rector (Jaccard)` = mean(jac[mismo_rector]) - mean(jac[!mismo_rector]))
  if (louvain) {
    g <- graph_from_biadjacency_matrix(A)
    out["Modularidad (Louvain)"] <- modularity(cluster_louvain(g))
  }
  out
}
obs <- estadisticos(A)
print(round(obs, 4))


# ==============================================================================
# 3. Modelo de Erdős–Rényi bipartito
# ==============================================================================
# Estimador de máxima verosimilitud p_hat = m / (n p). Para la bondad de ajuste
# se usa la distribución predictiva posterior con previa Beta(1, 1):
# p | A ~ Beta(1 + m, 1 + n p - m), y luego A* ~ Bernoulli(p) en cada celda.
p_hat <- m / (n * p)
loglik_er <- m * log(p_hat) + (n * p - m) * log(1 - p_hat)
set.seed(SEMILLA)
sim_er <- t(replicate(N_SIM, {
  pp <- rbeta(1, 1 + m, 1 + n * p - m)
  estadisticos(matrix(rbinom(n * p, 1, pp), n, p))
}))


# ==============================================================================
# 4. Modelo de bloques estocásticos bipartito (LBM)
# ==============================================================================

# ------------------------------------------------------------------------------
# 4.1 Implementación propia: EM variacional e ICL
# ------------------------------------------------------------------------------
lbm_vem <- function(A, Q1, Q2, n_inicios = N_INICIOS, max_iter = 300, tol = 1e-7) {
  n <- nrow(A); p <- ncol(A); eps <- 1e-10
  softmax_filas <- function(L) { L <- L - apply(L, 1, max); E <- exp(L); E / rowSums(E) }
  a_matriz <- function(cl, K) { M <- matrix(0, length(cl), K); M[cbind(seq_along(cl), cl)] <- 1; M }
  mejor <- NULL
  for (r in seq_len(n_inicios)) {
    # Inicio: k-medias sobre filas y columnas (el primero) o asignación aleatoria
    cz <- if (Q1 == 1) rep(1, n) else if (r == 1) kmeans(A, Q1, nstart = 5)$cluster else sample(Q1, n, TRUE)
    cw <- if (Q2 == 1) rep(1, p) else if (r == 1) kmeans(t(A), Q2, nstart = 5)$cluster else sample(Q2, p, TRUE)
    tau <- a_matriz(cz, Q1) * 0.9 + 0.1 / Q1
    eta <- a_matriz(cw, Q2) * 0.9 + 0.1 / Q2
    elbo_ant <- -Inf
    for (it in seq_len(max_iter)) {
      # Paso M
      alpha <- colMeans(tau); beta <- colMeans(eta)
      pi <- (t(tau) %*% A %*% eta) / (outer(colSums(tau), colSums(eta)))
      pi <- pmin(pmax(pi, eps), 1 - eps)
      lp <- log(pi); lq <- log(1 - pi)
      # Paso E (filas y luego columnas)
      tau <- softmax_filas(matrix(log(alpha), n, Q1, byrow = TRUE) + A %*% eta %*% t(lp) + (1 - A) %*% eta %*% t(lq))
      eta <- softmax_filas(matrix(log(beta),  p, Q2, byrow = TRUE) + t(A) %*% tau %*% lp + t(1 - A) %*% tau %*% lq)
      # Cota inferior de la verosimilitud (ELBO)
      elbo <- sum(tau %*% log(alpha)) + sum(eta %*% log(beta)) +
        sum((t(tau) %*% A %*% eta) * lp + (t(tau) %*% (1 - A) %*% eta) * lq) -
        sum(tau * log(tau + eps)) - sum(eta * log(eta + eps))
      if (abs(elbo - elbo_ant) < tol * abs(elbo)) break
      elbo_ant <- elbo
    }
    if (is.null(mejor) || elbo > mejor$elbo) mejor <- list(tau = tau, eta = eta, elbo = elbo)
  }
  # Asignaciones MAP, parámetros e ICL (Keribin et al., 2015)
  z <- max.col(mejor$tau, ties.method = "first"); w <- max.col(mejor$eta, ties.method = "first")
  z <- as.integer(factor(z)); w <- as.integer(factor(w))           # bloques vacíos fuera
  Q1e <- max(z); Q2e <- max(w)
  Z <- a_matriz(z, Q1e); Wm <- a_matriz(w, Q2e)
  alpha <- colMeans(Z); beta <- colMeans(Wm)
  pi <- pmin(pmax((t(Z) %*% A %*% Wm) / outer(colSums(Z), colSums(Wm)), eps), 1 - eps)
  loglik_c <- sum(log(alpha[z])) + sum(log(beta[w])) +
    sum((t(Z) %*% A %*% Wm) * log(pi) + (t(Z) %*% (1 - A) %*% Wm) * log(1 - pi))
  icl <- loglik_c - (Q1e - 1) / 2 * log(n) - (Q2e - 1) / 2 * log(p) - Q1e * Q2e / 2 * log(n * p)
  list(Q1 = Q1e, Q2 = Q2e, z = z, w = w, alpha = alpha, beta = beta, pi = pi,
       elbo = mejor$elbo, loglik = loglik_c, icl = icl, n_param = (Q1e - 1) + (Q2e - 1) + Q1e * Q2e)
}

# ------------------------------------------------------------------------------
# 4.2 Ajuste: sbm (si está instalado) o implementación propia
# ------------------------------------------------------------------------------
if (USAR_SBM) {
  cat("\nAjuste con sbm::estimateBipartiteSBM\n")
  fit_sbm <- sbm::estimateBipartiteSBM(netMat = A, model = "bernoulli",
                                       estimOptions = list(verbosity = 1, plot = FALSE))
  rejilla <- fit_sbm$storedModels |>
    transmute(Q1 = rowBlocks, Q2 = colBlocks, ICL = ICL, loglik = loglik)
  z  <- as.integer(fit_sbm$memberships[[1]])         # bloques de comunicados (filas)
  w  <- as.integer(fit_sbm$memberships[[2]])         # bloques de términos (columnas)
  pi <- as.matrix(fit_sbm$connectParam$mean)
  mod_sbm <- list(Q1 = length(unique(z)), Q2 = length(unique(w)), z = z, w = w, pi = pi,
                  alpha = as.numeric(table(factor(z, levels = seq_len(nrow(pi))))) / n,
                  beta  = as.numeric(table(factor(w, levels = seq_len(ncol(pi))))) / p,
                  icl = fit_sbm$ICL, loglik = fit_sbm$loglik,
                  n_param = (nrow(pi) - 1) + (ncol(pi) - 1) + length(pi))
  metodo_sbm <- "sbm::estimateBipartiteSBM (EM variacional, ICL)"
} else {
  cat("\nAjuste con la implementación propia del EM variacional\n")
  set.seed(SEMILLA)
  ajustes <- list()
  for (q1 in seq_len(Q1_MAX)) for (q2 in seq_len(Q2_MAX)) {
    ajustes[[paste(q1, q2)]] <- lbm_vem(A, q1, q2)
    cat(".")
  }
  rejilla <- bind_rows(lapply(ajustes, function(a) data.frame(Q1 = a$Q1, Q2 = a$Q2, ICL = a$icl, loglik = a$loglik))) |>
    group_by(Q1, Q2) |> slice_max(ICL, n = 1, with_ties = FALSE) |> ungroup()
  mod_sbm <- ajustes[[which.max(sapply(ajustes, `[[`, "icl"))]]
  metodo_sbm <- "EM variacional propio (ICL de Keribin et al., 2015)"
}
cat("\nSBM elegido:", mod_sbm$Q1, "bloques de comunicados x", mod_sbm$Q2, "bloques de términos\n")
if (!USAR_SBM && (mod_sbm$Q1 == Q1_MAX || mod_sbm$Q2 == Q2_MAX))
  warning("El ICL máximo está en el borde de la rejilla: aumente Q1_MAX o Q2_MAX.")

# Se ordenan los bloques por densidad (de más a menos conectados) para que las figuras se lean mejor
ord_z <- order(-rowSums(mod_sbm$pi * matrix(mod_sbm$beta, mod_sbm$Q1, mod_sbm$Q2, byrow = TRUE)))
ord_w <- order(-colSums(mod_sbm$pi * mod_sbm$alpha))
mod_sbm$z <- match(mod_sbm$z, ord_z); mod_sbm$w <- match(mod_sbm$w, ord_w)
mod_sbm$pi <- mod_sbm$pi[ord_z, ord_w, drop = FALSE]
mod_sbm$alpha <- mod_sbm$alpha[ord_z]; mod_sbm$beta <- mod_sbm$beta[ord_w]

# ------------------------------------------------------------------------------
# 4.3 Simulación desde el SBM ajustado (bootstrap paramétrico)
# ------------------------------------------------------------------------------
# Se conservan las asignaciones estimadas z y w y se simula A*_ij ~ Bernoulli(pi[z_i, w_j]).
P_sbm <- mod_sbm$pi[mod_sbm$z, mod_sbm$w]
set.seed(SEMILLA)
sim_sbm <- t(replicate(N_SIM, estadisticos(matrix(rbinom(n * p, 1, P_sbm), n, p))))


# ==============================================================================
# 5. Bondad de ajuste
# ==============================================================================
p_bilateral <- function(s, o) min(1, 2 * min(mean(s >= o), mean(s <= o)))
resumen_gof <- function(sim, nombre) {
  data.frame(Estadístico = names(obs), Observado = obs,
             Media = colMeans(sim),
             `IC 95 %` = sprintf("[%s, %s]", formatC(apply(sim, 2, quantile, 0.025), digits = 3, format = "fg"),
                                 formatC(apply(sim, 2, quantile, 0.975), digits = 3, format = "fg")),
             p = sapply(seq_along(obs), function(k) p_bilateral(sim[, k], obs[k])),
             Modelo = nombre, check.names = FALSE, row.names = NULL)
}
gof <- bind_rows(resumen_gof(sim_er, "Erdős–Rényi"), resumen_gof(sim_sbm, "SBM bipartito"))
tab_gof <- gof |>
  pivot_wider(id_cols = c(Estadístico, Observado), names_from = Modelo,
              values_from = c(Media, `IC 95 %`, p), names_glue = "{Modelo}: {.value}") |>
  select(Estadístico, Observado,
         `ER: media` = `Erdős–Rényi: Media`, `ER: IC 95 %` = `Erdős–Rényi: IC 95 %`, `ER: p` = `Erdős–Rényi: p`,
         `SBM: media` = `SBM bipartito: Media`, `SBM: IC 95 %` = `SBM bipartito: IC 95 %`, `SBM: p` = `SBM bipartito: p`)
guardar_tabla(tab_gof, "tab_mod_gof",
              paste0("Bondad de ajuste: estadísticos observados frente a ", N_SIM,
                     " redes simuladas de cada modelo (media, intervalo del 95 % y valor p bilateral de Monte Carlo)."),
              formato = "p{4.2cm}rrlrrlr")

# Figura: distribución simulada de cada estadístico y valor observado
sims_largo <- bind_rows(as.data.frame(sim_er, check.names = FALSE) |> mutate(Modelo = "Erdős–Rényi"),
                        as.data.frame(sim_sbm, check.names = FALSE) |> mutate(Modelo = "SBM bipartito")) |>
  pivot_longer(-Modelo, names_to = "Estadístico", values_to = "valor") |>
  mutate(Estadístico = factor(Estadístico, levels = names(obs)))
obs_df <- data.frame(Estadístico = factor(names(obs), levels = names(obs)), valor = obs)
p_gof <- ggplot(sims_largo, aes(valor, fill = Modelo)) +
  geom_histogram(bins = 40, alpha = 0.65, position = "identity") +
  geom_vline(data = obs_df, aes(xintercept = valor), color = "#c0392b", linewidth = 0.8) +
  facet_wrap(~ Estadístico, scales = "free", ncol = 3) +
  scale_fill_manual(values = COL_MOD, name = NULL) +
  labs(x = NULL, y = "Redes simuladas", title = "Bondad de ajuste de los modelos",
       subtitle = "Histogramas: redes simuladas de cada modelo. Línea roja: red observada.")
guardar_figura(p_gof, "fig_mod_gof", 10, 7.5)

# Figura: distribución de grados observada frente a las simuladas (bandas del 95 %)
banda_grados <- function(simular, modo) {
  sims <- replicate(200, { X <- simular(); sort(if (modo == "Comunicados") rowSums(X) else colSums(X), decreasing = TRUE) })
  data.frame(rango = seq_len(nrow(sims)), inf = apply(sims, 1, quantile, 0.025), sup = apply(sims, 1, quantile, 0.975))
}
sim_er_A  <- function() matrix(rbinom(n * p, 1, rbeta(1, 1 + m, 1 + n * p - m)), n, p)
sim_sbm_A <- function() matrix(rbinom(n * p, 1, P_sbm), n, p)
set.seed(SEMILLA)
grados <- bind_rows(lapply(c("Comunicados", "Términos"), function(modo) {
  o <- sort(if (modo == "Comunicados") rowSums(A) else colSums(A), decreasing = TRUE)
  bind_rows(banda_grados(sim_er_A, modo) |> mutate(Modelo = "Erdős–Rényi"),
            banda_grados(sim_sbm_A, modo) |> mutate(Modelo = "SBM bipartito")) |>
    mutate(Modo = modo, obs = rep(o, 2))
}))
p_grados <- ggplot(grados, aes(rango)) +
  geom_ribbon(aes(ymin = inf, ymax = sup, fill = Modelo), alpha = 0.35) +
  geom_line(aes(y = obs), color = "#c0392b", linewidth = 0.7) +
  facet_wrap(~ Modo, scales = "free") +
  scale_fill_manual(values = COL_MOD, name = NULL) +
  labs(x = "Rango (de mayor a menor grado)", y = "Grado",
       title = "Distribución de grados observada frente a la simulada",
       subtitle = "Bandas: 95 % de 200 redes simuladas. Línea roja: red observada.")
guardar_figura(p_grados, "fig_mod_grados", 9, 4.5)


# ==============================================================================
# 6. Comparación de modelos y resultados del SBM
# ==============================================================================
icl_er <- loglik_er - 1 / 2 * log(n * p)       # ICL del caso Q1 = Q2 = 1 (equivale al BIC del ER)
guardar_tabla(data.frame(
  Modelo = c("Erdős–Rényi bipartito", paste0("SBM bipartito (", mod_sbm$Q1, " x ", mod_sbm$Q2, " bloques)")),
  Parámetros = c(1, mod_sbm$n_param),
  `Log-verosimilitud` = c(loglik_er, mod_sbm$loglik),
  ICL = c(icl_er, mod_sbm$icl), check.names = FALSE),
  "tab_mod_comparacion", paste0("Comparación de modelos. SBM ajustado con ", metodo_sbm, "."), digits = 1)

# Rejilla del ICL
p_icl <- ggplot(rejilla, aes(factor(Q2), factor(Q1), fill = ICL)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(ICL)), size = 2.6) +
  geom_tile(data = rejilla |> slice_max(ICL, n = 1), color = "#c0392b", fill = NA, linewidth = 1) +
  scale_fill_gradient(low = "#f3efe6", high = "#1f8a70", n.breaks = 4) +
  labs(x = "Bloques de términos (Q2)", y = "Bloques de comunicados (Q1)",
       title = "Selección del número de bloques por ICL",
       subtitle = "Recuadro rojo: modelo elegido. Celdas vacías: el ajuste dejó bloques vacíos y se cuenta en una rejilla menor.") +
  theme(legend.position = "right")
guardar_figura(p_icl, "fig_mod_icl", 7, 5)

# H1: bloques de comunicados frente al rector
tab_z <- table(Bloque = paste0("C", mod_sbm$z), Rector = rector)
nmi <- igraph::compare(mod_sbm$z, as.integer(factor(rector)), method = "nmi")
ari <- igraph::compare(mod_sbm$z, as.integer(factor(rector)), method = "adjusted.rand")
fisher_p <- if (nrow(tab_z) > 1) fisher.test(tab_z, simulate.p.value = TRUE, B = 1e5)$p.value else NA
tab_bloques_doc <- as.data.frame.matrix(tab_z) |>
  mutate(Bloque = rownames(tab_z), .before = 1) |>
  mutate(Total = Peña + Múnera, `% Peña` = Peña / Total,
         `Grado medio` = as.numeric(tapply(rowSums(A), mod_sbm$z, mean)),
         `Términos más usados` = sapply(seq_len(nrow(tab_z)), function(b) {
           f <- colMeans(A[mod_sbm$z == b, , drop = FALSE]) - colMeans(A)
           paste(names(sort(f, decreasing = TRUE))[1:6], collapse = ", ")
         }))
guardar_tabla(tab_bloques_doc, "tab_mod_bloques_comunicados",
              paste0("Bloques de comunicados del SBM frente al rector (Fisher p = ", formatC(fisher_p, digits = 3, format = "g"),
                     "; NMI = ", round(nmi, 3), "; ARI = ", round(ari, 3),
                     "). Términos más usados: mayor exceso de presencia frente al promedio."),
              digits = 2, formato = "lrrrrrp{7cm}")

# H2: bloques de términos
tab_bloques_term <- data.frame(Bloque = paste0("T", seq_len(mod_sbm$Q2)),
                               Términos = as.numeric(table(factor(mod_sbm$w, levels = seq_len(mod_sbm$Q2)))),
                               `Grado medio` = as.numeric(tapply(colSums(A), factor(mod_sbm$w, levels = seq_len(mod_sbm$Q2)), mean)),
                               `% de uso en Peña` = sapply(seq_len(mod_sbm$Q2), function(l) {
                                 s <- A[, mod_sbm$w == l, drop = FALSE]; sum(s[rector == "Peña", ]) / max(sum(s), 1)
                               }),
                               Ejemplos = sapply(seq_len(mod_sbm$Q2), function(l) {
                                 t <- colnames(A)[mod_sbm$w == l]; t <- t[order(-colSums(A)[t])]
                                 paste(head(t, 10), collapse = ", ")
                               }), check.names = FALSE)
guardar_tabla(tab_bloques_term, "tab_mod_bloques_terminos",
              "Bloques de términos del SBM: tamaño, grado medio, proporción de su uso en comunicados de Peña y términos de mayor grado.",
              digits = 2, formato = "lrrrp{8.5cm}")

# Matriz de conectividad estimada
pi_df <- expand.grid(q = seq_len(mod_sbm$Q1), l = seq_len(mod_sbm$Q2)) |>
  mutate(pi = mod_sbm$pi[cbind(q, l)])
p_pi <- ggplot(pi_df, aes(factor(paste0("T", l), levels = paste0("T", seq_len(mod_sbm$Q2))),
                          factor(paste0("C", q), levels = rev(paste0("C", seq_len(mod_sbm$Q1)))), fill = pi)) +
  geom_tile(color = "white") + geom_text(aes(label = sprintf("%.2f", pi)), size = 3) +
  scale_fill_gradient(low = "#f7f4ee", high = "#1f4e79", limits = c(0, 1), name = expression(hat(pi))) +
  labs(x = "Bloque de términos", y = "Bloque de comunicados",
       title = "Probabilidades de conexión entre bloques")
guardar_figura(p_pi, "fig_mod_pi", 7, 4.5)

# Matriz de incidencia ordenada por bloques (filas: comunicados; columnas: términos)
ord_f <- order(mod_sbm$z, rector, -rowSums(A)); ord_c <- order(mod_sbm$w, -colSums(A))
celdas <- which(A[ord_f, ord_c] == 1, arr.ind = TRUE)
df_m <- data.frame(f = celdas[, 1], c = celdas[, 2], rector = rector[ord_f][celdas[, 1]])
cortes_f <- cumsum(table(mod_sbm$z))[-mod_sbm$Q1] + 0.5
cortes_c <- cumsum(table(mod_sbm$w))[-mod_sbm$Q2] + 0.5
p_mat <- ggplot(df_m, aes(c, f, fill = rector)) +
  geom_tile(width = 1, height = 1) +
  geom_hline(yintercept = cortes_f, color = "black", linewidth = 0.4) +
  geom_vline(xintercept = cortes_c, color = "black", linewidth = 0.4) +
  scale_y_reverse(expand = c(0, 0)) + scale_x_continuous(expand = c(0, 0)) +
  scale_fill_manual(values = COLORES, name = "Comunicado de") +
  labs(x = "Términos (ordenados por bloque)", y = "Comunicados (ordenados por bloque)",
       title = "Matriz de incidencia reordenada según el SBM") +
  theme(panel.grid = element_blank(), axis.text = element_blank())
guardar_figura(p_mat, "fig_mod_matriz", 9, 5.5)

# Asignaciones para el anexo o para análisis posteriores
saveRDS(list(modelo = mod_sbm, rejilla = rejilla, gof = gof, sim_er = sim_er, sim_sbm = sim_sbm,
             metodo = metodo_sbm, p_hat = p_hat),
        file.path(RUTA_SALIDAS, "datos", "modelos_bipartitos.rds"))
write.csv(data.frame(doc_id = rownames(A), rector = rector, bloque = paste0("C", mod_sbm$z)),
          file.path(RUTA_SALIDAS, "datos", "bloques_comunicados.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(data.frame(termino = colnames(A), bloque = paste0("T", mod_sbm$w), grado = colSums(A)),
          file.path(RUTA_SALIDAS, "datos", "bloques_terminos.csv"), row.names = FALSE, fileEncoding = "UTF-8")

cat("\nListo. Salidas en:", normalizePath(RUTA_SALIDAS), "\n")

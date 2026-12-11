# ==============================================================================
# Minería de texto y redes: comunicados de Rectoría UNAL
# José Ismael Peña vs. Leopoldo Múnera
#
# Script base en R (sin R Markdown). Sigue la metodología del Taller 2 y del
# cuaderno "Análisis de texto y redes" (J. Sosa, caso Petro vs. Duque):
# limpieza, tokenización, palabras vacías, exploración léxica, keyness,
# concordancias, sentimiento, matriz documento-término, similitud, LSA,
# bigramas y PMI, redes de coocurrencia por ventanas, red de documentos y
# sensibilidad. El objetivo es comparar los dos corpus; el tiempo no se modela.
#
# Salidas para Overleaf: figuras en PDF (salidas/figuras) y tablas en LaTeX y
# CSV (salidas/tablas). El corpus limpio y la matriz de incidencia para los
# modelos de redes bipartitas quedan en salidas/datos.
# ==============================================================================


# ------------------------------------------------------------------------------
# 0. Paquetes y configuración
# ------------------------------------------------------------------------------
# Instalación (una sola vez):
# install.packages(c("dplyr", "tidyr", "stringr", "stringi", "ggplot2", "ggrepel", "patchwork",
#                    "pdftools", "tesseract", "quanteda", "quanteda.textstats", "stopwords",
#                    "Matrix", "irlba", "igraph", "ggraph", "knitr", "tidytext", "SnowballC", "syuzhet"))
# tesseract::tesseract_download("spa")   # idioma español para el OCR de los PDF escaneados
suppressMessages(suppressWarnings({
  library(dplyr)              # manipulación de tablas
  library(tidyr)              # formatos largo y ancho
  library(stringr)            # cadenas de texto
  library(stringi)            # transliteración (tildes)
  library(ggplot2)            # gráficos
  library(ggrepel)            # etiquetas sin superposición
  library(patchwork)          # composición de paneles
  library(pdftools)           # lectura de PDF
  library(quanteda)           # tokenización, DFM y coocurrencias
  library(quanteda.textstats) # keyness y frecuencias
  library(Matrix)             # matrices dispersas
  library(irlba)              # SVD truncada (LSA)
  library(igraph)             # redes
  library(ggraph)             # visualización de redes
  library(knitr)              # tablas en LaTeX
}))

# Ruta de la carpeta con las subcarpetas 2024, 2025 y 2026.
# Se puede cambiar aquí o con la variable de entorno RUTA_CORPUS.
RUTA_CORPUS  <- Sys.getenv("RUTA_CORPUS",
                           "C:/Users/jufem/OneDrive/Documentos/Redes/Proyecto/Comunicados Rectoria")
RUTA_SALIDAS <- Sys.getenv("RUTA_SALIDAS", file.path(dirname(RUTA_CORPUS), "salidas"))
for (d in c("figuras", "tablas", "datos")) dir.create(file.path(RUTA_SALIDAS, d), recursive = TRUE, showWarnings = FALSE)

# Constantes del análisis
SEMILLA          <- 2026
FECHA_POSESION   <- as.Date("2026-02-19")  # Peña asume de nuevo (Comunicado 01 de 2026)
UMBRAL_LINEA     <- 0.10   # una línea en >= 10 % de los correos se revisa como plantilla
UMBRAL_FORMULA   <- 0.50   # término en >= 50 % de los comunicados de CADA rector: fórmula
MIN_DOCFREQ      <- 3      # frecuencia documental mínima de un término en la DFM
MAX_DOCPROP      <- 0.50   # proporción documental máxima de un término en la DFM TF-IDF
MIN_BIGRAMA      <- 5      # frecuencia mínima de un bigrama para calcular PMI
N_VOCAB_RED      <- 150    # vocabulario común de las redes de coocurrencia
VENTANA          <- 5      # ventana de coocurrencia (posiciones)
N_ARISTAS        <- 300    # aristas retenidas en cada red de términos
TAU_DOC          <- 0.15   # umbral coseno de la red de documentos: el menor que deja una componente gigante con la mayoría de los comunicados (ver tab_red_docs_sensibilidad)
N_LOUVAIN        <- 30     # corridas de Louvain (se conserva la de mayor modularidad)
K_LSA            <- 20     # dimensiones LSA
N_DOCS_MIN_TERM  <- 3      # para la matriz bipartita: término en >= 3 comunicados
N_TERM_BIP       <- 200    # términos de mayor TF-IDF para la matriz bipartita

COLORES <- c("Peña" = "#2c66b0", "Múnera" = "#c8641f")
set.seed(SEMILLA)
theme_set(theme_minimal(base_size = 11) +
            theme(plot.title.position = "plot", panel.grid.minor = element_blank(),
                  plot.title = element_text(face = "bold"), legend.position = "top",
                  strip.text = element_text(face = "bold", hjust = 0)))


# ------------------------------------------------------------------------------
# Funciones auxiliares
# ------------------------------------------------------------------------------

# Columnas de ancho fijo (texto largo) para las tablas que lo necesitan en LaTeX
FORMATO_TEX <- c(
  tab_lineas_repetidas = "p{3.3cm}p{6.8cm}rrr", tab_verificacion_autoria = "p{6.6cm}llll",
  tab_duplicados = "p{6.5cm}p{6.5cm}", tab_casi_duplicados = "p{5.8cm}p{5.8cm}r",
  tab_stopwords_dominio = "p{3.6cm}rp{6.2cm}rr", tab_kwic_keyness = "llp{10.5cm}",
  tab_kwic_puente = "llp{10.5cm}", tab_centros = "lp{12cm}", tab_lsa = "lp{5.4cm}p{5.4cm}r",
  tab_centralidad = "lp{4.3cm}p{4.3cm}p{4.3cm}", tab_comunidades_terminos = "lrp{10cm}",
  tab_comunidades_docs = "rrp{10.5cm}", tab_robustez_B = "p{9cm}r", tab_permutacion = "p{9cm}r")

# Guarda una tabla en CSV y en LaTeX (booktabs) y la imprime en consola.
# En LaTeX la tabla se reduce al ancho de la página solo si no cabe (adjustbox).
guardar_tabla <- function(x, nombre, caption, digits = 3) {
  x <- as.data.frame(x)
  write.csv(x, file.path(RUTA_SALIDAS, "tablas", paste0(nombre, ".csv")), row.names = FALSE, fileEncoding = "UTF-8")
  tex <- kable(x, format = "latex", booktabs = TRUE, digits = digits, caption = caption,
               label = nombre, row.names = FALSE, linesep = "")
  tex <- sub("\\begin{table}", "\\begin{table}[htbp]", tex, fixed = TRUE)
  if (!is.na(FORMATO_TEX[nombre]))
    tex <- sub("\\\\begin\\{tabular\\}(\\[t\\])?\\{[^}]*\\}", paste0("\\\\begin{tabular}{", FORMATO_TEX[nombre], "}"), tex)
  tex <- sub("\\begin{tabular}", "\\begin{adjustbox}{max width=\\linewidth}\n\\begin{tabular}", tex, fixed = TRUE)
  tex <- sub("\\end{tabular}", "\\end{tabular}\n\\end{adjustbox}", tex, fixed = TRUE)
  writeLines(tex, file.path(RUTA_SALIDAS, "tablas", paste0(nombre, ".tex")), useBytes = TRUE)
  cat("\n==", caption, "==\n"); print(x, row.names = FALSE)
  invisible(x)
}

# Guarda una figura en PDF
guardar_figura <- function(p, nombre, ancho = 8, alto = 5) {
  ggsave(file.path(RUTA_SALIDAS, "figuras", paste0(nombre, ".pdf")), p,
         width = ancho, height = alto, device = cairo_pdf)
  invisible(p)
}

# Jaccard entre dos conjuntos
jaccard_conj <- function(a, b) length(intersect(a, b)) / length(union(a, b))

# Louvain repetido: partición de mayor modularidad y estabilidad (NMI medio con la mejor)
louvain_mejor <- function(g, n = N_LOUVAIN, semilla = SEMILLA) {
  set.seed(semilla)
  corr  <- lapply(seq_len(n), function(r) cluster_louvain(g, weights = E(g)$weight))
  q     <- sapply(corr, modularity)
  mejor <- corr[[which.max(q)]]
  nmi   <- sapply(corr, function(cm) compare(cm, mejor, method = "nmi"))
  list(particion = mejor, modularidad = max(q), estabilidad = mean(nmi))
}

# Componente gigante
gigante <- function(g) {
  cmp <- components(g)
  induced_subgraph(g, which(cmp$membership == which.max(cmp$csize)))
}

# Meses en español para leer la fecha de envío del correo
MESES <- c(enero = 1, febrero = 2, marzo = 3, abril = 4, mayo = 5, junio = 6, julio = 7,
           agosto = 8, septiembre = 9, octubre = 10, noviembre = 11, diciembre = 12)
leer_fecha <- function(x) {
  m <- str_match(x, "(\\d{1,2}) de ([a-z]+) de (20\\d{2}) a las")
  as.Date(ifelse(is.na(m[, 1]), NA,
                 sprintf("%s-%02d-%02d", m[, 4], MESES[m[, 3]], as.integer(m[, 2]))))
}


# ==============================================================================
# 1. Lectura de los PDF
# ==============================================================================
# Cada PDF es la impresión de un correo de Gmail. Tres archivos son escaneados
# (sin capa de texto) y se leen con OCR. El OCR requiere el paquete tesseract y
# el idioma español, que se instala una sola vez con tesseract::tesseract_download("spa").

archivos <- list.files(RUTA_CORPUS, pattern = "\\.pdf$", recursive = TRUE, full.names = TRUE)

leer_pdf <- function(f) {
  txt <- paste(pdf_text(f), collapse = "\n")
  ocr <- FALSE
  if (str_count(txt, "\\p{L}+") < 50) {                    # PDF escaneado
    ocr <- TRUE
    txt <- if (requireNamespace("tesseract", quietly = TRUE) && "spa" %in% tesseract::tesseract_info()$available) {
      paste(pdf_ocr_text(f, language = "spa", dpi = 300), collapse = "\n")
    } else {
      warning("Sin OCR en español para: ", basename(f)); ""
    }
  }
  data.frame(ruta = f, texto_bruto = txt, ocr = ocr, stringsAsFactors = FALSE)
}

docs <- bind_rows(lapply(archivos, leer_pdf)) |>
  mutate(archivo  = basename(ruta),
         carpeta  = basename(dirname(ruta)),
         nombre_a = stri_trans_general(archivo, "Latin-ASCII"),
         fecha    = leer_fecha(texto_bruto),
         conjunto = str_detect(str_to_lower(nombre_a), "conjunto") |
                    str_detect(texto_bruto, regex("comunicado conjunto", ignore_case = TRUE)))


# ==============================================================================
# 2. Asignación del rector
# ==============================================================================
# Regla: (1) el nombre del archivo cuando lo trae; (2) los de 2025 son de Múnera;
# (3) en 2026, antes del 19 de febrero es Múnera y desde esa fecha Peña.
# Se excluyen los comunicados firmados por Dolly Montoya y Carolina Jiménez Martín.
# La firma detectada en el texto se usa solo como verificación.

texto_a <- stri_trans_general(str_to_lower(docs$texto_bruto), "Latin-ASCII")
docs <- docs |>
  mutate(
    rector = case_when(
      str_detect(nombre_a, "Dolly|Carolina")              ~ "Excluido",
      str_detect(nombre_a, "Pena")                        ~ "Peña",
      str_detect(nombre_a, "Munera")                      ~ "Múnera",
      carpeta == "2025"                                   ~ "Múnera",
      carpeta == "2026" & !is.na(fecha) & fecha < FECHA_POSESION ~ "Múnera",
      carpeta == "2026"                                   ~ "Peña",
      TRUE                                                ~ NA_character_),
    firma = case_when(
      str_detect(texto_a, "leopoldo (alberto )?munera") & str_detect(texto_a, "ismael pena") ~ "Ambos nombres",
      str_detect(texto_a, "leopoldo (alberto )?munera") ~ "Múnera",
      str_detect(texto_a, "ismael pena")                ~ "Peña",
      TRUE                                              ~ "Sin firma detectada"))

# Comunicados firmados por un rector o rectora encargado(a): "Rector(a) (E)" o
# "Rector(a) Encargado(a)". No son la voz del rector titular del periodo.
docs <- docs |>
  mutate(encargado = str_detect(texto_bruto, regex("(^|\\n)[^\\n]{0,80}\\brector(a)?\\s*(\\(e\\)|encargad[oa])[ \\t.]*(\\n|$)",
                                                    ignore_case = TRUE)))
# La línea debe TERMINAR en "Rector(a) (E)" o "Rector(a) Encargado(a)": así se detecta
# la firma y no las menciones en el texto ("...nombrar un rector encargado bajo...").

# Verificación: casos en que la firma no coincide con la regla, no se detecta o es de un encargado
verif <- docs |> filter(rector != "Excluido", firma != rector | encargado) |>
  transmute(Archivo = str_trunc(archivo, 70), Fecha = as.character(fecha), `Periodo de` = rector,
            `Firma detectada` = firma, Encargado = ifelse(encargado, "Sí", "No"))
guardar_tabla(verif, "tab_verificacion_autoria",
              "Comunicados cuya firma no coincide con el rector del periodo, no se detecta o es de un encargado (revisar a mano).")

# Por defecto se excluyen los comunicados de encargados, como los de Dolly Montoya
# y Carolina Jiménez Martín. Con TRUE se conservan dentro del periodo de cada rector.
INCLUIR_ENCARGADOS <- FALSE

# Exclusiones manuales documentadas (patrón sobre el nombre del archivo sin tildes)
EXCLUIR_MANUAL <- c(
  "Comunicado N.{1,3}01 2026\\.pdf$" =
    "Sin firma; posterior a la nulidad de la elección de Múnera (nov. 2025) y a dos comunicados de rector encargado, y anterior al regreso de Peña")
docs$excl_manual <- Reduce(`|`, lapply(names(EXCLUIR_MANUAL), function(p) str_detect(docs$nombre_a, p)), FALSE)
guardar_tabla(data.frame(Archivo = docs$archivo[docs$excl_manual],
                         Motivo = EXCLUIR_MANUAL[sapply(docs$nombre_a[docs$excl_manual], function(a) which(str_detect(a, names(EXCLUIR_MANUAL)))[1])]),
              "tab_exclusion_manual", "Comunicados excluidos manualmente.")
guardar_tabla(docs |> filter(rector %in% c("Peña", "Múnera")) |>
                count(Rector = rector, Encargado = ifelse(encargado, "Sí", "No"), name = "Comunicados"),
              "tab_encargados", "Comunicados de cada periodo según los firme el rector titular o un encargado.")

docs <- docs |> filter(rector %in% c("Peña", "Múnera"), INCLUIR_ENCARGADOS | !encargado, !excl_manual) |>
  arrange(rector, fecha) |>
  mutate(doc_id = sprintf("%s%02d", ifelse(rector == "Peña", "P", "M"), ave(seq_along(rector), rector, FUN = seq_along)))

guardar_tabla(docs |> count(Rector = rector, name = "Comunicados") |>
                left_join(docs |> group_by(Rector = rector) |>
                            summarise(Conjuntos = sum(conjunto), OCR = sum(ocr), .groups = "drop"), by = "Rector"),
              "tab_corpus", "Comunicados por rector.")


# ==============================================================================
# 3. Texto de plantilla del correo (análisis de líneas repetidas)
# ==============================================================================
# Antes de tokenizar se identifica el texto que no escribe el rector: el
# encabezado y los saltos de página de Gmail, el pie de Postmaster, el aviso
# legal, los datos de contacto y el membrete. Se cuentan las líneas que se
# repiten en muchos correos (con los números reemplazados por #).

partir_lineas <- function(x) { l <- str_squish(str_split(x, "\n")[[1]]); l[l != ""] }
normalizar_linea <- function(l) str_to_lower(str_replace_all(l, "\\d+", "#"))

lineas_doc <- docs |>
  transmute(doc_id, rector, linea = lapply(texto_bruto, function(x) unique(normalizar_linea(partir_lineas(x))))) |>
  unnest(linea)

clasificar_linea <- function(l) case_when(
  str_detect(l, "aviso legal|confidencial|destinatario|elim[ií]nelo|datos personales|ley # de #|avaladas|por la universidad\\.$|relacionados con la actividad|van enviados") ~ "Aviso legal",
  str_detect(l, "favor no responder|postmaster unal|reenvio|^cordialmente|^\\*\\*|^-+$") ~ "Pie de Postmaster",
  str_detect(l, "mail\\.google|^#/#/#, #:#|^# mensajes?$|pulido neira|^cco:|^para:|postmaster nacional|texto citado|forwarded|^de:|^date:|^subject:|^to:") ~ "Encabezado o salto de página de Gmail",
  str_detect(l, "escudo universidad|^nacional de$|^colombia$|^universidad nacional de colombia$|^rector[ií]a$") ~ "Membrete",
  str_detect(l, "carrera #|tel[eé]fono|conmutador|edificio uriel|sur am[eé]rica|antes de imprimir|medioambiente") ~ "Datos de contacto",
  str_detect(l, "m[uú]nera|pe[ñn]a reyes|jim[eé]nez mart|^rector(a)?( \\(e\\))?$|^vicerrector") ~ "Firma",
  str_detect(l, "^a la comunidad universitaria|^comunicado") ~ "Encabezado del comunicado",
  TRUE ~ "Otro")

n_docs <- n_distinct(docs$doc_id)
lineas_rep <- lineas_doc |>
  group_by(linea) |>
  summarise(Correos = n_distinct(doc_id),
            `% Peña` = mean(docs$doc_id[docs$rector == "Peña"] %in% doc_id),
            `% Múnera` = mean(docs$doc_id[docs$rector == "Múnera"] %in% doc_id), .groups = "drop") |>
  filter(Correos >= UMBRAL_LINEA * n_docs) |>
  mutate(Tipo = clasificar_linea(linea)) |>
  arrange(desc(Correos))

# La tabla completa va al CSV; en LaTeX se muestran las 30 líneas más frecuentes
write.csv(lineas_rep, file.path(RUTA_SALIDAS, "datos", "lineas_repetidas_completo.csv"), row.names = FALSE, fileEncoding = "UTF-8")
guardar_tabla(head(lineas_rep, 30) |> transmute(Tipo, Línea = str_trunc(str_replace(linea, "(mail\\.google\\.com).*", "\\1/... (URL de impresión)"), 70),
                                            Correos, `% Peña`, `% Múnera`),
              "tab_lineas_repetidas",
              paste0("Las 30 líneas más repetidas entre las presentes en al menos ", 100 * UMBRAL_LINEA, " % de los correos (números como #)."), digits = 2)

# Resumen por tipo: qué proporción de los correos de cada rector contiene cada bloque.
# Si un bloque aparece mucho más en un rector, dejarlo produciría una diferencia artificial.
bloques <- docs |>
  transmute(Rector = rector,
            `Aviso legal`           = str_detect(texto_bruto, "Aviso legal"),
            `Pie de Postmaster`     = str_detect(texto_bruto, "Favor no responder"),
            `Salto de página Gmail` = str_detect(texto_bruto, "mail\\.google\\.com"),
            `Datos de contacto`     = str_detect(texto_bruto, regex("Conmutador", ignore_case = TRUE)),
            `Hilo o reenvío`        = str_detect(texto_bruto, "\\b[2-9] mensajes|Forwarded message|texto citado")) |>
  group_by(Rector) |> summarise(across(everything(), mean), .groups = "drop")
guardar_tabla(bloques, "tab_bloques_plantilla",
              "Proporción de correos de cada rector que contiene cada bloque de plantilla.", digits = 2)


# ------------------------------------------------------------------------------
# 3.1 Extracción del cuerpo del comunicado
# ------------------------------------------------------------------------------
# (1) Se corta en el primer pie de Postmaster ("** ** **" o "Favor no responder"):
#     así se descartan el pie, el aviso legal y los mensajes reenviados del hilo,
#     que repetirían el mismo comunicado.
# (2) Se quitan los saltos de página de Gmail (sello de impresión y URL).
# (3) Se quita el encabezado hasta la línea Cco:/Para: o la del remitente.
# (4) Se quitan las líneas sueltas del membrete.
extraer_cuerpo <- function(x) {
  l <- partir_lineas(x)
  corte <- which(str_detect(l, "^(\\*\\* ?){3,}|Favor no responder este mensaje"))[1]
  if (!is.na(corte)) l <- l[seq_len(corte - 1)]
  l <- l[!str_detect(l, "^\\d{1,2}/\\d{1,2}/\\d{2}, \\d{1,2}:\\d{2}|mail\\.google\\.com|^\\d+/\\d+$")]
  cab <- which(str_detect(head(l, 15), "^(Cco|CC|Para):|^Postmaster Nacional|<postmaster_unal@"))
  if (length(cab)) l <- l[-seq_len(max(cab))]
  membrete <- paste0("^escudo universidad|^nacional de$|^colombia$|^-{2,}$|^\\d+ mensajes?$|dpulidon@|texto citado est",
                     # encabezado del comunicado: "RECTORÍA", "COMUNICADO No. 05 DE 2025",
                     # "A LA COMUNIDAD UNIVERSITARIA Y A LA OPINIÓN PÚBLICA"
                     "|^rector[ií]a$|^comunicado\\b.{0,45}$",
                     "|^(a la |querida )?comunidad universitaria( y a la opini[oó]n p[uú]blica)?[.:,]?$")
  l <- l[!str_detect(str_to_lower(l), membrete)]
  x <- str_squish(paste(l, collapse = " "))
  # (5) Línea de lugar y fecha ("Bogotá D.C., 19 de agosto de 2026", "Ciudad Universitaria, ...")
  str_remove_all(x, regex("(Bogot[aá],? D\\.? ?C\\.?|Ciudad Universitaria|Bogot[aá]),? (\\d{1,2} de [a-zá-ú]+|[a-zá-ú]+ \\d{1,2}) de \\d{4}\\.?",
                          ignore_case = TRUE))
}

# Supresión de identificadores (correos, URL, números largos), como en el Taller 2
limpiar_identificadores <- function(x) {
  x |>
    str_replace_all("[[:alnum:]._-]+@[[:alnum:].-]+", " ") |>
    str_replace_all("https?://\\S+|www\\.\\S+", " ") |>
    str_replace_all("\\b\\d[\\d.,-]{5,}\\b", " ") |>
    str_squish()
}

docs <- docs |>
  mutate(texto = limpiar_identificadores(vapply(texto_bruto, extraer_cuerpo, character(1), USE.NAMES = FALSE)),
         palabras_bruto = str_count(texto_bruto, "\\S+"),
         palabras = str_count(texto, "\\S+"))

# ------------------------------------------------------------------------------
# 3.2 Comunicados vacíos y duplicados
# ------------------------------------------------------------------------------
# Se descartan los textos vacíos (PDF escaneado sin OCR disponible) y los
# comunicados repetidos: Jaccard de vocabulario >= 0.90 con uno anterior del
# mismo rector (por ejemplo, el mismo comunicado enviado en dos correos).
vacios <- docs$palabras < 20
if (any(vacios)) warning("Comunicados sin texto (revisar OCR): ", paste(docs$archivo[vacios], collapse = "; "))
vocab_doc <- lapply(str_to_lower(docs$texto), function(x) unique(str_extract_all(x, "\\p{L}+")[[1]]))
duplicado_de <- rep(NA_character_, nrow(docs))
for (i in seq_len(nrow(docs))) for (j in seq_len(i - 1)) {
  if (is.na(duplicado_de[i]) && is.na(duplicado_de[j]) && !vacios[i] && !vacios[j] &&
      docs$rector[i] == docs$rector[j] && jaccard_conj(vocab_doc[[i]], vocab_doc[[j]]) >= 0.90)
    duplicado_de[i] <- docs$archivo[j]
}
guardar_tabla(data.frame(`Se descarta` = docs$archivo[!is.na(duplicado_de)], `Duplicado de` = duplicado_de[!is.na(duplicado_de)],
                         check.names = FALSE),
              "tab_duplicados", "Comunicados descartados por repetir otro del mismo rector (Jaccard de vocabulario >= 0.90).")
docs <- docs[!vacios & is.na(duplicado_de), ]

# Comprobación: ningún comunicado limpio debe conservar marcas de plantilla
marcas <- c("aviso legal", "postmaster", "favor no responder", "mail.google", "confidencial",
            "pulido neira", "elimínelo", "conmutador", "cordialmente")
residuos <- data.frame(Marca = marcas,
                       `Correos antes` = sapply(marcas, function(m) sum(str_detect(str_to_lower(docs$texto_bruto), fixed(m)))),
                       `Correos después` = sapply(marcas, function(m) sum(str_detect(str_to_lower(docs$texto), fixed(m)))),
                       check.names = FALSE)
guardar_tabla(residuos, "tab_residuos_limpieza", "Correos que contienen cada marca de plantilla antes y después de la limpieza.")

guardar_tabla(docs |> group_by(Rector = rector) |>
                summarise(`Palabras (bruto, mediana)` = median(palabras_bruto),
                          `Palabras (cuerpo, mediana)` = median(palabras),
                          `Mínimo` = min(palabras), `Máximo` = max(palabras),
                          `% del texto que era plantilla` = 1 - sum(palabras) / sum(palabras_bruto), .groups = "drop"),
              "tab_longitud", "Longitud de los comunicados antes y después de extraer el cuerpo.", digits = 2)


# ==============================================================================
# 4. Tokenización y palabras vacías
# ==============================================================================
# Criterio base (A), como en el Taller 2: minúsculas; se eliminan puntuación,
# números, símbolos, URL y tildes; sin stemming; tokens de al menos 2 letras;
# palabras vacías del español (Snowball) más una lista de dominio.
# Criterio de robustez (B): A + stemming + eliminación de las fórmulas.

stop_es <- stopwords::stopwords("es")   # Snowball, español

# Lista de dominio, organizada por el motivo de su exclusión (va a la tabla del informe)
stop_dominio <- bind_rows(
  data.frame(Categoría = "Membrete y encabezado institucional",
             termino = c("universidad", "nacional", "colombia", "unal", "rectoria", "comunicado", "comunicados")),
  data.frame(Categoría = "Cargo del firmante",
             termino = c("rector", "rectora", "vicerrector", "vicerrectora", "encargado", "encargada",
                         "decano", "decana", "prof")),
  data.frame(Categoría = "Nombres de los firmantes",
             termino = c("jose", "ismael", "pena", "reyes", "leopoldo", "alberto", "munera", "ruiz",
                         "carolina", "andrea", "jimenez", "martin", "nancy", "jeanet", "molina", "achury",
                         "maria", "fernanda", "lara", "diaz", "andres", "felipe", "mora", "cortes",
                         "olga", "janneth", "gomez", "ramirez", "lorena", "chaparro", "alejandra",
                         "guzman", "pardo", "helberth", "augusto", "choachi", "gonzalez",
                         "lucy", "gabriela", "delgado", "murcia")),
  data.frame(Categoría = "Fecha",
             termino = c("enero", "febrero", "marzo", "abril", "mayo", "junio", "julio", "agosto",
                         "septiembre", "octubre", "noviembre", "diciembre",
                         "lunes", "martes", "miercoles", "jueves", "viernes", "sabado", "domingo")),
  data.frame(Categoría = "Fórmulas de saludo y cierre",
             termino = c("cordialmente", "atentamente", "querida", "queridas", "querido", "queridos",
                         "estimada", "estimadas", "estimado", "estimados")),
  data.frame(Categoría = "Palabras funcionales que Snowball no incluye",
             termino = c("asi", "ser", "puede", "pueden", "debe", "deben", "cada", "hace", "hacer",
                         "parte", "manera", "forma", "mediante", "tal", "vez", "aun", "ademas",
                         "asimismo", "dicho", "dicha", "dichos", "dichas", "traves", "segun", "sino",
                         "solo", "ello", "cual", "cuales", "dar", "tan", "mismo", "misma", "mismos",
                         "mismas", "debido", "respecto", "igualmente"))
) |>
  mutate(`Ya en Snowball` = termino %in% stri_trans_general(stop_es, "Latin-ASCII")) |>
  distinct(termino, .keep_all = TRUE)

tokenizar <- function(textos, ids, dv = NULL, stem = FALSE, stop_extra = character(0),
                      padding = FALSE, sin_tildes = TRUE, quitar_stop = TRUE) {
  if (sin_tildes) textos <- stri_trans_general(textos, "Latin-ASCII")
  tk <- tokens(corpus(textos, docnames = ids, docvars = dv),
               remove_punct = TRUE, remove_numbers = TRUE, remove_symbols = TRUE,
               remove_url = TRUE, split_hyphens = TRUE) |>
    tokens_tolower() |>
    tokens_keep("^\\p{L}{2,}$", valuetype = "regex", padding = padding)
  if (quitar_stop) {
    sw <- c(stop_es, stop_extra)
    if (sin_tildes) sw <- unique(c(sw, stri_trans_general(sw, "Latin-ASCII")))
    tk <- tokens_remove(tk, sw, padding = padding)
  }
  if (stem) tk <- tokens_wordstem(tk, language = "spanish")
  tk
}

dv <- docs |> select(rector, conjunto, palabras) |> as.data.frame()

# Tokens en cada etapa, para medir cuánto retira cada lista
tk_0 <- tokenizar(docs$texto, docs$doc_id, dv, quitar_stop = FALSE)              # sin palabras vacías
tk_1 <- tokenizar(docs$texto, docs$doc_id, dv)                                   # solo Snowball
toks <- tokenizar(docs$texto, docs$doc_id, dv, stop_extra = stop_dominio$termino) # criterio A

etapas <- data.frame(Rector = docs$rector, t0 = ntoken(tk_0), t1 = ntoken(tk_1), t2 = ntoken(toks)) |>
  group_by(Rector) |>
  summarise(`Tokens (sin filtrar)` = sum(t0),
            `% retirado por Snowball` = 1 - sum(t1) / sum(t0),
            `% retirado por lista de dominio` = (sum(t1) - sum(t2)) / sum(t0),
            `Tokens finales` = sum(t2),
            `Tokens por comunicado (mediana)` = median(t2), .groups = "drop")
guardar_tabla(etapas, "tab_tokens_etapas", "Tokens retirados por cada lista de palabras vacías.", digits = 3)

# Tokens retirados por cada categoría de la lista de dominio
frec_1 <- textstat_frequency(dfm(tk_1), groups = rector) |> as.data.frame()
tab_cat <- stop_dominio |> filter(!`Ya en Snowball`) |>
  left_join(frec_1 |> select(termino = feature, group, frequency), by = "termino") |>
  group_by(Categoría, group) |> summarise(tokens = sum(frequency, na.rm = TRUE), .groups = "drop") |>
  filter(!is.na(group)) |>
  pivot_wider(names_from = group, values_from = tokens, values_fill = 0) |>
  left_join(stop_dominio |> filter(!`Ya en Snowball`) |> count(Categoría, name = "Términos"), by = "Categoría") |>
  left_join(stop_dominio |> filter(!`Ya en Snowball`) |>
              left_join(frec_1 |> group_by(termino = feature) |> summarise(f = sum(frequency)), by = "termino") |>
              group_by(Categoría) |> arrange(desc(f), .by_group = TRUE) |>
              summarise(Ejemplos = paste(head(termino[!is.na(f)], 6), collapse = ", ")), by = "Categoría") |>
  select(Categoría, Términos, Ejemplos, everything())
guardar_tabla(tab_cat, "tab_stopwords_dominio",
              "Lista de palabras vacías de dominio: términos y tokens retirados en cada corpus.")

# Fórmulas: términos presentes en al menos UMBRAL_FORMULA de los comunicados de cada
# rector (criterio análogo a las "fórmulas administrativas" del Taller 2). No se
# eliminan en el criterio A; se eliminan en el criterio B de robustez.
dfm_A <- dfm(toks)
prop_doc <- sapply(c("Peña", "Múnera"), function(r) {
  d <- dfm_subset(dfm_A, rector == r); docfreq(d) / ndoc(d)
})
formulas <- rownames(prop_doc)[apply(prop_doc, 1, min) >= UMBRAL_FORMULA]
guardar_tabla(data.frame(Término = formulas, `% Peña` = prop_doc[formulas, "Peña"],
                         `% Múnera` = prop_doc[formulas, "Múnera"], check.names = FALSE) |>
                arrange(desc(`% Peña` + `% Múnera`)),
              "tab_formulas", paste0("Fórmulas: términos presentes en al menos ", 100 * UMBRAL_FORMULA,
                                     " % de los comunicados de cada rector."), digits = 2)

# Figura: términos más frecuentes con Snowball solamente y con la lista de dominio
top_frec <- function(tk, n = 20) {
  textstat_frequency(dfm(tk)) |> as.data.frame() |> slice_head(n = n) |>
    mutate(dominio = feature %in% stop_dominio$termino)
}
p_sw <- (ggplot(top_frec(tk_1), aes(docfreq, reorder(feature, docfreq), fill = dominio)) +
           geom_col() + scale_fill_manual(values = c(`FALSE` = "#2c66b0", `TRUE` = "#b9b4a8"),
                                          labels = c("Contenido", "Lista de dominio"), name = NULL) +
           labs(x = "Comunicados", y = NULL, title = "Solo Snowball")) |
  (ggplot(top_frec(toks), aes(docfreq, reorder(feature, docfreq))) +
     geom_col(fill = "#2c66b0") + labs(x = "Comunicados", y = NULL, title = "Snowball + lista de dominio"))
guardar_figura(p_sw + plot_annotation(title = "Términos más frecuentes antes y después de la lista de dominio"),
               "fig_stopwords", 10, 5.5)


# ==============================================================================
# 5. Exploración léxica por rector
# ==============================================================================
lex <- data.frame(doc = docnames(toks), rector = docvars(toks, "rector"), n = ntoken(toks), tipos = ntype(toks)) |>
  group_by(Rector = rector) |>
  summarise(Comunicados = n(), Tokens = sum(n), `Tipos (corpus)` = NA_integer_,
            `Tokens por comunicado` = median(n), `TTR medio por comunicado` = mean(tipos / pmax(n, 1)), .groups = "drop")
lex$`Tipos (corpus)` <- sapply(lex$Rector, function(r) nfeat(dfm_trim(dfm_subset(dfm_A, rector == r), min_termfreq = 1)))
guardar_tabla(lex, "tab_lexico", "Tamaño léxico de cada corpus (criterio A).", digits = 2)

# Términos y bigramas con mayor frecuencia documental relativa en cada corpus.
# Se usa la proporción de comunicados porque los corpus tienen tamaños distintos.
frec_rel <- function(d, n = 15) {
  bind_rows(lapply(c("Peña", "Múnera"), function(r) {
    s <- dfm_subset(d, rector == r)
    data.frame(rector = r, termino = featnames(s), prop = docfreq(s) / ndoc(s)) |> slice_max(prop, n = n, with_ties = FALSE)
  })) |> mutate(rector = factor(rector, levels = names(COLORES)))
}
toks_pad <- tokenizar(docs$texto, docs$doc_id, dv, stop_extra = stop_dominio$termino, padding = TRUE)
bigr <- tokens_ngrams(toks_pad, n = 2, concatenator = " ")
graf_frec <- function(x, titulo) {
  ggplot(x, aes(prop, tidytext::reorder_within(termino, prop, rector), fill = rector)) +
    geom_col(show.legend = FALSE) + tidytext::scale_y_reordered() +
    facet_wrap(~ rector, scales = "free_y") + scale_fill_manual(values = COLORES) +
    scale_x_continuous(labels = scales::percent) + labs(x = "% de comunicados", y = NULL, title = titulo)
}
guardar_figura(graf_frec(frec_rel(dfm_A), "Términos") / graf_frec(frec_rel(dfm(bigr), 12), "Bigramas"),
               "fig_frecuentes", 9, 9)


# ==============================================================================
# 6. Términos distintivos: keyness
# ==============================================================================
# Razón de verosimilitudes G2 con signo (positivo: más frecuente en Peña).
# G2 trata los tokens como independientes; la lectura se contrasta con concordancias.
dfm_rec <- dfm_trim(dfm_group(dfm_A, groups = rector), min_termfreq = MIN_DOCFREQ)
key <- textstat_keyness(dfm_rec, target = "Peña", measure = "lr") |> as.data.frame()
key_top <- bind_rows(key |> slice_max(G2, n = 15), key |> slice_min(G2, n = 15)) |>
  mutate(lado = ifelse(G2 > 0, "Peña", "Múnera"), formula = feature %in% formulas)
guardar_tabla(key_top |> transmute(Término = feature, G2, p, `Frec. Peña` = n_target, `Frec. Múnera` = n_reference, Lado = lado),
              "tab_keyness", "Términos con mayor keyness (G2 con signo; positivo: Peña).", digits = 3)
p_key <- ggplot(key_top, aes(G2, reorder(feature, G2), fill = lado)) + geom_col() +
  scale_fill_manual(values = COLORES, name = "Más frecuente en") +
  labs(x = expression(G^2~"con signo"), y = NULL, title = "Términos que más distinguen los dos corpus")
guardar_figura(p_key, "fig_keyness", 7, 7)

# Concordancias (KWIC) de los tres términos más distintivos de cada lado
toks_ctx <- tokens(corpus(docs$texto, docnames = docs$doc_id, docvars = dv), remove_punct = FALSE) |> tokens_tolower()
kwic_term <- function(term, r, n = 2) {
  patron <- paste0("^", stri_trans_general(term, "Latin-ASCII"), "$")
  tk_r <- tokens_subset(toks_ctx, rector == r)
  tk_r_ascii <- tokens_replace(tk_r, types(tk_r), stri_trans_general(types(tk_r), "Latin-ASCII"))
  k <- as.data.frame(kwic(tk_r_ascii, pattern = patron, valuetype = "regex", window = 7))
  if (!nrow(k)) return(NULL)
  k |> slice_head(n = n) |> transmute(Rector = r, Término = term, Contexto = paste(pre, toupper(keyword), post))
}
kw <- bind_rows(lapply(head(key$feature, 3), kwic_term, r = "Peña"),
                lapply(head(rev(key$feature), 3), kwic_term, r = "Múnera"))
guardar_tabla(kw, "tab_kwic_keyness", "Concordancias de los términos más distintivos de cada rector.")


# ==============================================================================
# 7. Análisis de sentimiento (léxico NRC en español, paquete syuzhet)
# ==============================================================================
# Polaridad léxica = (positivas - negativas) / (positivas + negativas) por comunicado.
# Es un indicador grueso: el léxico ignora negación, ironía y contexto institucional.
if (requireNamespace("syuzhet", quietly = TRUE)) {
  # Se puntúa oración por oración y se suma por comunicado
  nrc <- do.call(rbind, lapply(docs$texto, function(x)
    colSums(syuzhet::get_nrc_sentiment(syuzhet::get_sentences(str_to_lower(x)), language = "spanish"))))
  nrc <- as.data.frame(nrc)
  sent <- docs |> select(doc_id, rector) |> bind_cols(nrc) |>
    mutate(polaridad = (positive - negative) / pmax(positive + negative, 1))
  emociones <- c("anger", "anticipation", "disgust", "fear", "joy", "sadness", "surprise", "trust")
  etiquetas <- c("Ira", "Anticipación", "Aversión", "Miedo", "Alegría", "Tristeza", "Sorpresa", "Confianza")
  sent_tab <- sent |> mutate(tot = rowSums(across(all_of(emociones)))) |>
    group_by(Rector = rector) |>
    summarise(`Polaridad media` = mean(polaridad), `Polaridad mediana` = median(polaridad),
              across(all_of(emociones), ~ sum(.x) / sum(tot)), .groups = "drop")
  names(sent_tab)[match(emociones, names(sent_tab))] <- etiquetas
  guardar_tabla(sent_tab, "tab_sentimiento",
                "Polaridad léxica y proporción de palabras de cada emoción (léxico NRC).", digits = 3)
  w_sent <- wilcox.test(polaridad ~ rector, data = sent)
  cat("\nWilcoxon polaridad Peña vs Múnera: p =", format.pval(w_sent$p.value, digits = 3), "\n")
  guardar_figura(ggplot(sent, aes(rector, polaridad, fill = rector)) +
                   geom_boxplot(alpha = 0.6, show.legend = FALSE, outlier.shape = NA) +
                   geom_jitter(width = 0.15, size = 1.3, alpha = 0.7, show.legend = FALSE) +
                   scale_fill_manual(values = COLORES) +
                   labs(x = NULL, y = "Polaridad léxica", title = "Polaridad de los comunicados",
                        subtitle = paste0("Wilcoxon p = ", format.pval(w_sent$p.value, digits = 2))),
                 "fig_sentimiento", 5, 4.5)
}


# ==============================================================================
# 8. Matriz documento-término, TF-IDF y similitud
# ==============================================================================
# TF_ij = n_ij / n_i.,  IDF_j = log(D / df_j),  filas normalizadas a norma 1
# (el producto interno es la similitud coseno).
construir_tfidf <- function(tk, min_df = MIN_DOCFREQ, max_prop = MAX_DOCPROP) {
  X <- dfm(tk) |>
    dfm_trim(min_docfreq = min_df, docfreq_type = "count") |>
    dfm_trim(max_docfreq = max_prop, docfreq_type = "prop")
  Xc  <- as(X, "dgCMatrix")
  idf <- log(nrow(Xc) / pmax(colSums(Xc > 0), 1))
  W   <- Diagonal(x = 1 / pmax(rowSums(Xc), 1)) %*% Xc %*% Diagonal(x = idf)
  W   <- Diagonal(x = 1 / pmax(sqrt(rowSums(W^2)), 1e-12)) %*% W
  dimnames(W) <- dimnames(Xc)
  list(X = Xc, W = W, idf = setNames(idf, colnames(Xc)))
}
txt <- construir_tfidf(toks)
X <- txt$X; W <- txt$W
rector <- docs$rector
cat("\nDFM:", nrow(X), "comunicados x", ncol(X), "términos; dispersión =",
    round(1 - nnzero(X) / prod(dim(X)), 3), "\n")

# Jaccard (presencia) y coseno (TF-IDF) entre todos los pares
B     <- (X > 0) * 1
inter <- as.matrix(tcrossprod(B)); tam <- rowSums(B)
S_jac <- inter / pmax(outer(tam, tam, "+") - inter, 1)
S_cos <- as.matrix(tcrossprod(W))
idx   <- which(upper.tri(S_cos), arr.ind = TRUE)
pares <- data.frame(i = idx[, 1], k = idx[, 2], coseno = S_cos[idx], jaccard = S_jac[idx]) |>
  mutate(tipo = case_when(rector[i] == "Peña" & rector[k] == "Peña"     ~ "Peña–Peña",
                          rector[i] == "Múnera" & rector[k] == "Múnera" ~ "Múnera–Múnera",
                          TRUE                                          ~ "Peña–Múnera"))
sim_tab <- pares |> group_by(Pares = tipo) |>
  summarise(N = n(), `Coseno medio` = mean(coseno), `Coseno mediano` = median(coseno),
            `Jaccard medio` = mean(jaccard), .groups = "drop")
guardar_tabla(sim_tab, "tab_similitud", "Similitud entre pares de comunicados, dentro y entre rectores.")

# Prueba de permutación: ¿los comunicados de un mismo rector se parecen más entre sí
# que los de rectores distintos? Estadístico: coseno medio dentro - coseno medio entre.
dif_dentro_entre <- function(etq) {
  mismo <- etq[pares$i] == etq[pares$k]
  mean(pares$coseno[mismo]) - mean(pares$coseno[!mismo])
}
set.seed(SEMILLA)
obs  <- dif_dentro_entre(rector)
perm <- replicate(2000, dif_dentro_entre(sample(rector)))
cat("\nPermutación (coseno dentro - entre):", round(obs, 4), " p =", mean(perm >= obs), "\n")

# Centro (centroide TF-IDF) de cada corpus y similitud entre centros
centro <- sapply(c("Peña", "Múnera"), function(r) colMeans(as.matrix(W[rector == r, , drop = FALSE])))
cos_centros <- sum(centro[, 1] * centro[, 2]) / sqrt(sum(centro[, 1]^2) * sum(centro[, 2]^2))
cerca_centro <- sapply(c("Peña", "Múnera"), function(r) paste(names(sort(centro[, r], decreasing = TRUE))[1:10], collapse = ", "))
guardar_tabla(data.frame(Medida = c("Coseno dentro - entre (observado)", "Valor p (2000 permutaciones)",
                                    "Coseno entre los centros de los corpus"),
                         Valor = c(obs, mean(perm >= obs), cos_centros)),
              "tab_permutacion", "Separación de los corpus en el espacio TF-IDF.", digits = 4)
guardar_tabla(data.frame(Rector = names(cerca_centro), `Términos con mayor peso en el centro` = cerca_centro, check.names = FALSE),
              "tab_centros", "Términos con mayor peso TF-IDF medio en cada corpus.")

# Pares casi idénticos (posibles duplicados o reenvíos del mismo comunicado)
dups <- pares |> filter(coseno >= 0.90) |>
  transmute(`Comunicado 1` = str_trunc(docs$archivo[i], 55), `Comunicado 2` = str_trunc(docs$archivo[k], 55), Coseno = coseno)
guardar_tabla(dups, "tab_casi_duplicados", "Pares de comunicados con coseno de al menos 0.90 (revisar).")

guardar_figura(ggplot(pares, aes(coseno, fill = tipo)) +
                 geom_density(alpha = 0.45) +
                 scale_fill_manual(values = c("Peña–Peña" = "#2c66b0", "Múnera–Múnera" = "#c8641f", "Peña–Múnera" = "#8a8a8a")) +
                 labs(x = "Similitud coseno (TF-IDF)", y = "Densidad", fill = NULL,
                      title = "Similitud entre pares de comunicados"),
               "fig_similitud", 7, 4.5)


# ==============================================================================
# 9. SVD y análisis semántico latente (LSA)
# ==============================================================================
set.seed(SEMILLA)
svd_w <- irlba(W, nv = min(K_LSA, ncol(W) - 1, nrow(W) - 1))
signo <- sign(colSums(as.matrix(W %*% svd_w$v))); signo[signo == 0] <- 1
svd_w$v <- sweep(svd_w$v, 2, signo, "*")
Z <- as.matrix(W %*% svd_w$v)
cargas <- function(dim, n = 8) {
  v <- setNames(svd_w$v[, dim], colnames(W))
  c(Positivo = paste(names(sort(v, decreasing = TRUE))[1:n], collapse = ", "),
    Negativo = paste(names(sort(v))[1:n], collapse = ", "))
}
eta2 <- function(z, g) { g <- factor(g); 1 - sum(tapply(z, g, function(v) sum((v - mean(v))^2))) / sum((z - mean(z))^2) }
guardar_tabla(data.frame(Dimensión = paste("LSA", 1:5), t(sapply(1:5, cargas)),
                         `Eta cuadrado (rector)` = sapply(1:5, function(d) eta2(Z[, d], rector)), check.names = FALSE),
              "tab_lsa", "Términos que definen las primeras dimensiones LSA y proporción de varianza asociada al rector (eta cuadrado).")
mapa <- data.frame(z1 = Z[, 1], z2 = Z[, 2], rector = rector, doc = docs$doc_id)
guardar_figura(ggplot(mapa, aes(z1, z2, color = rector)) +
                 geom_point(size = 2.2, alpha = 0.8) +
                 stat_ellipse(level = 0.68, linewidth = 0.4) +
                 scale_color_manual(values = COLORES) +
                 labs(x = "Dimensión LSA 1", y = "Dimensión LSA 2", color = NULL,
                      title = "Comunicados en las dos primeras dimensiones LSA"),
               "fig_lsa", 7, 5.5)


# ==============================================================================
# 10. Bigramas: frecuencia frente a asociación (PMI)
# ==============================================================================
# PMI(a,b) = log2[ (n_ab/N) / ((n_a./N)(n_.b/N)) ], solo para bigramas con al
# menos MIN_BIGRAMA apariciones. Los bigramas se forman entre palabras adyacentes
# del texto original (padding): si había una palabra vacía en medio, no se forman.
pmi_bigramas <- function(bg) {
  f <- textstat_frequency(dfm(bg)) |> as.data.frame() |>
    separate_wider_delim(feature, " ", names = c("a", "b"), cols_remove = FALSE)
  N <- sum(f$frequency)
  f |> group_by(a) |> mutate(na = sum(frequency)) |> group_by(b) |> mutate(nb = sum(frequency)) |> ungroup() |>
    mutate(pmi = log2((frequency / N) / ((na / N) * (nb / N)))) |>
    filter(frequency >= MIN_BIGRAMA)
}
pmi_r <- bind_rows(lapply(c("Peña", "Múnera"), function(r)
  pmi_bigramas(tokens_subset(bigr, rector == r)) |> mutate(rector = r)))
guardar_tabla(pmi_r |> group_by(Rector = rector) |> slice_max(pmi, n = 10, with_ties = FALSE) |>
                transmute(Rector, Bigrama = feature, Frecuencia = frequency, PMI = pmi),
              "tab_pmi", paste0("Bigramas con mayor PMI en cada corpus (frecuencia de al menos ", MIN_BIGRAMA, ")."), digits = 2)
guardar_figura(ggplot(pmi_r, aes(frequency, pmi, color = rector)) +
                 geom_point(alpha = 0.5) +
                 geom_text_repel(data = pmi_r |> group_by(rector) |> slice_max(frequency, n = 5),
                                 aes(label = feature), size = 3, seed = SEMILLA, show.legend = FALSE) +
                 scale_x_log10() + scale_color_manual(values = COLORES) + facet_wrap(~ rector) +
                 labs(x = "Frecuencia del bigrama (escala log)", y = "PMI (bits)", color = NULL,
                      title = "Frecuencia y asociación de los bigramas"),
               "fig_pmi", 9, 4.5)


# ==============================================================================
# 11. Redes de coocurrencia por ventanas
# ==============================================================================
# Dos términos se conectan si aparecen a distancia d <= h dentro de un mismo
# comunicado, con peso w_ab = suma de 1/d. Para comparar las dos redes se fijan el
# mismo preprocesamiento, la misma ventana, un vocabulario común (los N_VOCAB_RED
# términos más frecuentes de los dos corpus juntos) y el mismo número de aristas.
# Los caminos ponderados usan la longitud 1/w.
toks_g <- list(`Peña` = tokens_subset(toks, rector == "Peña"), `Múnera` = tokens_subset(toks, rector == "Múnera"))
vocab_comun <- names(sort(colSums(dfm_A), decreasing = TRUE)) |> head(N_VOCAB_RED)

red_coocurrencia <- function(tk, vocab, ventana = VENTANA, n_aristas = N_ARISTAS, criterio = "peso") {
  tk <- tokens_keep(tk, vocab)
  f  <- fcm(tk, context = "window", window = ventana, count = "weighted",
            weights = 1 / seq_len(ventana), ordered = FALSE, tri = TRUE)
  m  <- as(f, "TsparseMatrix")
  ar <- data.frame(a = rownames(f)[m@i + 1], b = colnames(f)[m@j + 1], weight = m@x) |> filter(a != b)
  if (criterio == "ppmi") {
    s <- c(tapply(ar$weight, ar$a, sum), tapply(ar$weight, ar$b, sum))
    s <- tapply(s, names(s), sum); tot <- sum(ar$weight)
    ar <- ar |> mutate(orden = log2(weight * 2 * tot / (s[a] * s[b])))
  } else ar <- ar |> mutate(orden = weight)
  ar <- ar |> slice_max(orden, n = n_aristas, with_ties = FALSE)
  g <- graph_from_data_frame(ar |> select(a, b, weight), directed = FALSE)
  g <- simplify(g, edge.attr.comb = list(weight = "sum"))
  E(g)$longitud <- 1 / E(g)$weight
  g
}
redes_t <- lapply(toks_g, red_coocurrencia, vocab = vocab_comun)

resumen_red <- function(g) {
  cg <- gigante(g); lv <- louvain_mejor(cg)
  c(Nodos = vcount(g), Aristas = ecount(g), Componentes = components(g)$no,
    `CG / nodos` = vcount(cg) / vcount(g), Densidad = edge_density(g),
    `Grado medio` = mean(degree(g)), `Fuerza media` = mean(strength(g)),
    Transitividad = transitivity(g, "global"),
    `Distancia media (saltos, CG)` = mean_distance(cg, weights = NA),
    `Distancia media (1/w, CG)` = mean_distance(cg, weights = E(cg)$longitud),
    `Asortatividad de grado` = assortativity_degree(g, directed = FALSE),
    `Clique máximo` = clique_num(g),
    `Comunidades (CG)` = length(unique(membership(lv$particion))), Modularidad = lv$modularidad,
    `Estabilidad (NMI)` = lv$estabilidad)
}
tab_red <- sapply(redes_t, resumen_red)
guardar_tabla(data.frame(Descriptor = rownames(tab_red), tab_red, check.names = FALSE),
              "tab_redes_terminos", "Descriptores de las redes de coocurrencia (mismo vocabulario, ventana y número de aristas).")

centralidades_t <- function(g) {
  cg <- gigante(g)
  data.frame(termino = V(cg)$name, grado = degree(cg), fuerza = strength(cg),
             propia = eigen_centrality(cg, weights = E(cg)$weight)$vector,
             intermediacion = betweenness(cg, weights = E(cg)$longitud, normalized = TRUE))
}
cent_t <- lapply(redes_t, centralidades_t)
guardar_tabla(data.frame(Rector = names(cent_t), do.call(rbind, lapply(cent_t, function(d)
  sapply(c(Fuerza = "fuerza", `Centralidad propia` = "propia", `Intermediación` = "intermediacion"),
         function(v) paste(d$termino[order(-d[[v]])][1:8], collapse = ", ")))), check.names = FALSE),
  "tab_centralidad", "Ocho términos más centrales de cada red según tres medidas.")

com_t <- bind_rows(lapply(names(redes_t), function(r) {
  cg <- gigante(redes_t[[r]]); lv <- louvain_mejor(cg)
  data.frame(termino = V(cg)$name, comunidad = membership(lv$particion), fuerza = strength(cg)) |>
    group_by(comunidad) |> arrange(desc(fuerza), .by_group = TRUE) |>
    summarise(Tamaño = n(), `Términos de mayor fuerza` = paste(head(termino, 6), collapse = ", "), .groups = "drop") |>
    arrange(desc(Tamaño)) |> mutate(Rector = r, .before = 1) |> select(-comunidad)
}))
guardar_tabla(com_t, "tab_comunidades_terminos", "Comunidades (Louvain) de las redes de términos.")

dibujar_red_t <- function(g, titulo, color) {
  cg <- gigante(g); lv <- louvain_mejor(cg)
  V(cg)$com <- factor(membership(lv$particion)); V(cg)$fuerza <- strength(cg)
  rk <- ave(-V(cg)$fuerza, V(cg)$com, FUN = function(x) rank(x, ties.method = "first"))
  V(cg)$etq <- ifelse(rk <= 3, V(cg)$name, NA)
  set.seed(SEMILLA)
  ggraph(cg, layout = "fr", weights = E(cg)$weight) +
    geom_edge_link(aes(width = weight), alpha = 0.15, colour = "grey50", show.legend = FALSE) +
    scale_edge_width(range = c(0.2, 2)) +
    geom_node_point(aes(size = fuerza, fill = com), shape = 21, colour = "white", stroke = 0.3, show.legend = FALSE) +
    scale_fill_manual(values = rep(c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"), 4)) +
    scale_size(range = c(1.5, 8)) +
    geom_node_text(aes(label = etq), repel = TRUE, size = 3, seed = SEMILLA) +
    labs(title = titulo, subtitle = paste0("Q = ", round(lv$modularidad, 3))) +
    theme_void() + theme(plot.title = element_text(face = "bold", colour = color))
}
guardar_figura(dibujar_red_t(redes_t[["Peña"]], "Peña", COLORES[["Peña"]]) |
                 dibujar_red_t(redes_t[["Múnera"]], "Múnera", COLORES[["Múnera"]]),
               "fig_redes_terminos", 12, 6.5)

# Concordancias del término de mayor intermediación de cada red
term_puente <- sapply(cent_t, function(d) d$termino[which.max(d$intermediacion)])
guardar_tabla(bind_rows(lapply(names(term_puente), function(r) kwic_term(term_puente[[r]], r, n = 3))),
              "tab_kwic_puente", "Concordancias del término de mayor intermediación de cada red.")

# Diferencias de posición: cuota de cada término en la fuerza total de cada red
dif_t <- full_join(cent_t[["Peña"]] |> transmute(termino, s1 = fuerza / sum(fuerza)),
                   cent_t[["Múnera"]] |> transmute(termino, s2 = fuerza / sum(fuerza)), by = "termino") |>
  mutate(across(c(s1, s2), ~ coalesce(.x, 0)), dif = s1 - s2)
guardar_tabla(bind_rows(dif_t |> slice_max(dif, n = 10), dif_t |> slice_min(dif, n = 10)) |>
                transmute(Término = termino, `Cuota Peña` = s1, `Cuota Múnera` = s2, Diferencia = dif),
              "tab_cuota_fuerza", "Términos con mayor diferencia en su cuota de la fuerza total de cada red.", digits = 4)
guardar_tabla(data.frame(Medida = c("Jaccard de nodos", "Jaccard del top-20 por fuerza"),
                         Valor = c(jaccard_conj(V(redes_t[[1]])$name, V(redes_t[[2]])$name),
                                   jaccard_conj(cent_t[[1]]$termino[order(-cent_t[[1]]$fuerza)][1:20],
                                                cent_t[[2]]$termino[order(-cent_t[[2]]$fuerza)][1:20]))),
              "tab_jaccard_redes", "Coincidencia entre las redes de términos de los dos rectores.", digits = 3)


# ==============================================================================
# 12. Red de semejanza entre comunicados
# ==============================================================================
# Dos comunicados se conectan si cos(i,k) >= TAU_DOC, con peso igual a la
# similitud. Se compara la partición de Louvain con la etiqueta de rector (NMI y
# ARI) y se mide la asortatividad de la red por rector: valores positivos indican
# que los comunicados se conectan más con los del mismo rector.
red_docs <- function(S, tau) {
  A <- S * (S >= tau); diag(A) <- 0
  graph_from_adjacency_matrix(A, mode = "undirected", weighted = TRUE, diag = FALSE)
}
red_knn <- function(S, k) {   # vecinos más cercanos mutuos
  diag(S) <- 0
  vec <- apply(S, 1, function(s) order(-s)[1:k])
  A <- matrix(0, nrow(S), nrow(S))
  for (i in seq_len(nrow(S))) A[i, vec[, i]] <- 1
  A <- (A * t(A)) * S
  graph_from_adjacency_matrix(A, mode = "undirected", weighted = TRUE, diag = FALSE)
}
tipo_rector <- as.integer(factor(rector))
describir_red_docs <- function(g, nombre, n_louvain = N_LOUVAIN) {
  lv <- louvain_mejor(g, n = n_louvain)
  data.frame(Criterio = nombre, Aristas = ecount(g), `Grado medio` = mean(degree(g)),
             Aislados = sum(degree(g) == 0), `CG / D` = max(components(g)$csize) / vcount(g),
             Comunidades = length(unique(membership(lv$particion))), Modularidad = lv$modularidad,
             `NMI con rector` = compare(membership(lv$particion), tipo_rector, method = "nmi"),
             `ARI con rector` = compare(membership(lv$particion), tipo_rector, method = "adjusted.rand"),
             `Asortatividad por rector` = assortativity_nominal(g, tipo_rector, directed = FALSE),
             check.names = FALSE)
}

g_doc <- red_docs(S_cos, TAU_DOC); V(g_doc)$name <- docs$doc_id; V(g_doc)$rector <- rector
lv_doc <- louvain_mejor(g_doc)
memb_doc <- membership(lv_doc$particion)

# Composición de las comunidades por rector y términos característicos
comp_com <- data.frame(doc = seq_along(memb_doc), comunidad = memb_doc, rector = rector) |>
  group_by(comunidad) |>
  summarise(Comunicados = n(), `% Peña` = mean(rector == "Peña"),
            `Términos característicos` = paste(names(sort(colMeans(as.matrix(W[doc, , drop = FALSE])), decreasing = TRUE))[1:6], collapse = ", "),
            .groups = "drop") |>
  filter(Comunicados >= 3) |> arrange(desc(Comunicados)) |> select(-comunidad)
guardar_tabla(comp_com, "tab_comunidades_docs",
              paste0("Comunidades de la red de comunicados (coseno >= ", TAU_DOC, "; al menos 3 integrantes)."), digits = 2)

# Sensibilidad al criterio de conexión
sens_doc <- bind_rows(
  lapply(c(0.10, 0.15, 0.20, 0.25, 0.30), function(t) describir_red_docs(red_docs(S_cos, t), paste0("Coseno >= ", t), 10)),
  lapply(c(5, 10), function(k) describir_red_docs(red_knn(S_cos, k), paste0("k-NN mutuos, k = ", k), 10)))
guardar_tabla(sens_doc, "tab_red_docs_sensibilidad",
              "Red de comunicados según el criterio de conexión: estructura y relación con el rector.", digits = 3)

# Asortatividad esperada bajo permutación de las etiquetas (red base)
set.seed(SEMILLA)
asort_obs  <- assortativity_nominal(g_doc, tipo_rector, directed = FALSE)
asort_perm <- replicate(2000, assortativity_nominal(g_doc, sample(tipo_rector), directed = FALSE))
cat("\nAsortatividad por rector (red base):", round(asort_obs, 3), " p =", mean(asort_perm >= asort_obs), "\n")

cg_doc <- gigante(g_doc)
set.seed(SEMILLA)
guardar_figura(ggraph(cg_doc, layout = "fr", weights = E(cg_doc)$weight) +
                 geom_edge_link(aes(alpha = weight), colour = "grey50", show.legend = FALSE) +
                 geom_node_point(aes(color = rector), size = 2.6) +
                 scale_color_manual(values = COLORES) +
                 labs(color = NULL, title = "Red de semejanza entre comunicados (componente gigante)",
                      subtitle = paste0("Coseno TF-IDF >= ", TAU_DOC, "; asortatividad por rector = ", round(asort_obs, 3))) +
                 theme_void() + theme(legend.position = "top", plot.title = element_text(face = "bold")),
               "fig_red_documentos", 8, 7)


# ==============================================================================
# 13. Embeddings contextuales y similitud semántica
# ==============================================================================
# Representación densa de cada comunicado con un modelo de lenguaje multilingüe
# (sentence-transformers, desde R con reticulate). Cada comunicado se divide en
# oraciones; cada oración se codifica en un vector de 384 dimensiones y el
# comunicado es el promedio normalizado de sus oraciones. Luego se compara con
# las representaciones léxicas, como en el cuaderno de clase:
#   - similitud léxica (TF-IDF) frente a similitud semántica (embeddings);
#   - centro semántico de cada rector;
#   - comparación de las tres representaciones (Jaccard, TF-IDF, embeddings).
#
# Requisitos (una sola vez):
#   install.packages("reticulate")
#   reticulate::install_python()                      # solo si no hay Python instalado
#   reticulate::py_install("sentence-transformers")
# El modelo se descarga de Hugging Face la primera vez (unos 470 MB). Los
# vectores se guardan en salidas/datos/embeddings.rds y no se recalculan.
MODELO_EMB  <- "sentence-transformers/paraphrase-multilingual-MiniLM-L12-v2"
archivo_emb <- file.path(RUTA_SALIDAS, "datos", "embeddings.rds")

calcular_embeddings <- function(textos, ids) {
  st <- reticulate::import("sentence_transformers")
  modelo <- st$SentenceTransformer(MODELO_EMB)
  oraciones <- lapply(textos, function(x) {
    o <- str_squish(stri_split_boundaries(x, type = "sentence")[[1]])
    o <- o[nchar(o) >= 20]
    if (length(o) == 0) x else o
  })
  doc <- rep(seq_along(oraciones), lengths(oraciones))
  E_or <- modelo$encode(unlist(oraciones), batch_size = 32L, show_progress_bar = TRUE,
                        normalize_embeddings = TRUE)
  E <- rowsum(as.matrix(E_or), doc) / as.vector(table(doc))  # promedio por comunicado
  E <- E / sqrt(rowSums(E^2))                                 # norma 1
  rownames(E) <- ids
  E
}

E <- NULL
if (file.exists(archivo_emb)) {
  E <- readRDS(archivo_emb)
  if (!identical(rownames(E), docs$doc_id)) E <- NULL      # el corpus cambió: recalcular
}
if (is.null(E) && requireNamespace("reticulate", quietly = TRUE) &&
    reticulate::py_module_available("sentence_transformers")) {
  E <- calcular_embeddings(docs$texto, docs$doc_id)
  saveRDS(E, archivo_emb)
}

if (is.null(E)) {
  message("Sección de embeddings omitida: instale reticulate y sentence-transformers (ver instrucciones).")
} else {
  S_emb <- tcrossprod(E)
  pares$semantico <- S_emb[idx]
  B_norm <- as.matrix(B / sqrt(pmax(rowSums(B), 1)))   # presencia normalizada (para centroides de Jaccard)

  # --- Similitud semántica dentro y entre rectores ---------------------------
  guardar_tabla(pares |> group_by(Pares = tipo) |>
                  summarise(N = n(), `Coseno semántico medio` = mean(semantico),
                            `Coseno semántico mediano` = median(semantico),
                            `Coseno TF-IDF medio` = mean(coseno), .groups = "drop"),
                "tab_emb_similitud", "Similitud semántica (embeddings) entre pares de comunicados, dentro y entre rectores.")

  # --- Similitud léxica frente a semántica -----------------------------------
  rho_lex_sem <- cor(pares$coseno, pares$semantico, method = "spearman")
  guardar_figura(ggplot(pares, aes(coseno, semantico, color = tipo)) +
                   geom_point(alpha = 0.35, size = 1) +
                   geom_smooth(aes(group = 1), method = "loess", se = FALSE, color = "#2b2b2b", linewidth = 0.6) +
                   scale_color_manual(values = c("Peña–Peña" = "#2c66b0", "Múnera–Múnera" = "#c8641f", "Peña–Múnera" = "#9a9a9a")) +
                   labs(x = "Similitud léxica (coseno TF-IDF)", y = "Similitud semántica (coseno de embeddings)",
                        color = NULL, title = "Similitud léxica frente a similitud semántica",
                        subtitle = paste0("Spearman = ", round(rho_lex_sem, 2))),
                 "fig_emb_lexica_semantica", 7, 5.5)

  # --- Centro semántico de cada rector ----------------------------------------
  centro_sem <- sapply(c("Peña", "Múnera"), function(r) { c <- colMeans(E[rector == r, , drop = FALSE]); c / sqrt(sum(c^2)) })
  cos_centros_sem <- sum(centro_sem[, 1] * centro_sem[, 2])
  cerc <- E %*% centro_sem            # coseno de cada comunicado con cada centro
  tipicos <- bind_rows(lapply(c("Peña", "Múnera"), function(r) {
    otro <- setdiff(c("Peña", "Múnera"), r)
    d <- data.frame(Rector = r, doc = which(rector == r)) |>
      mutate(`Cos. centro propio` = cerc[doc, r], `Cos. centro del otro` = cerc[doc, otro],
             Margen = `Cos. centro propio` - `Cos. centro del otro`,
             Inicio = str_trunc(docs$texto[doc], 80))
    bind_rows(d |> slice_max(Margen, n = 3) |> mutate(Tipo = "Más típico"),
              d |> slice_min(Margen, n = 3) |> mutate(Tipo = "Frontera"))
  })) |> select(Rector, Tipo, `Cos. centro propio`, `Cos. centro del otro`, Inicio)
  guardar_tabla(tipicos, "tab_emb_centros",
                "Comunicados más típicos y de frontera según su cercanía al centro semántico de cada rector.")

  # --- Mapa semántico (componentes principales de los embeddings) -------------
  pc <- prcomp(E, center = TRUE, scale. = FALSE)
  var_pc <- summary(pc)$importance[2, 1:2]
  guardar_figura(ggplot(data.frame(pc1 = pc$x[, 1], pc2 = pc$x[, 2], rector = rector), aes(pc1, pc2, color = rector)) +
                   geom_point(size = 2.2, alpha = 0.85) + stat_ellipse(level = 0.68, linewidth = 0.4) +
                   scale_color_manual(values = COLORES) +
                   labs(x = paste0("CP1 (", round(100 * var_pc[1], 1), " %)"), y = paste0("CP2 (", round(100 * var_pc[2], 1), " %)"),
                        color = NULL, title = "Mapa semántico de los comunicados (embeddings)"),
                 "fig_emb_mapa", 7, 5.5)

  # --- Comparación de las tres representaciones -------------------------------
  # Para cada representación: separación dentro-entre con prueba de permutación,
  # exactitud balanceada del centroide más cercano (dejando fuera cada comunicado)
  # y estructura de la red de vecinos mutuos (k = 5).
  prueba_perm <- function(sim, etq, B = 2000) {
    dif <- function(e) { m <- e[pares$i] == e[pares$k]; mean(sim[m]) - mean(sim[!m]) }
    set.seed(SEMILLA); o <- dif(etq); c(delta = o, p = mean(replicate(B, dif(sample(etq))) >= o))
  }
  exactitud_centroide <- function(M, etq) {
    M <- as.matrix(M)
    pred <- sapply(seq_len(nrow(M)), function(i) {
      cs <- sapply(c("Peña", "Múnera"), function(r) {
        c <- colMeans(M[setdiff(which(etq == r), i), , drop = FALSE]); sum(M[i, ] * c) / sqrt(sum(c^2))
      })
      names(which.max(cs))
    })
    mean(tapply(pred == etq, etq, mean))   # exactitud balanceada
  }
  reps <- list(`Jaccard (presencia)` = list(sim = pares$jaccard,   S = S_jac, M = B_norm),
               `Coseno TF-IDF`       = list(sim = pares$coseno,    S = S_cos, M = as.matrix(W)),
               `Embeddings`          = list(sim = pares$semantico, S = S_emb, M = E))
  comp_reps <- bind_rows(lapply(names(reps), function(nm) {
    r <- reps[[nm]]; pp <- prueba_perm(r$sim, rector); red <- describir_red_docs(red_knn(r$S, 5), nm, 10)
    data.frame(Representación = nm, `Dentro - entre` = pp[["delta"]], `Valor p` = pp[["p"]],
               `Exactitud balanceada (centroide)` = exactitud_centroide(r$M, rector),
               `NMI con rector (k-NN)` = red$`NMI con rector`,
               `Asortatividad por rector (k-NN)` = red$`Asortatividad por rector`, check.names = FALSE)
  }))
  guardar_tabla(comp_reps, "tab_emb_comparacion",
                "Comparación de las tres representaciones: separación de los rectores y estructura de la red de vecinos mutuos (k = 5).")
  cor_reps <- cor(cbind(Jaccard = pares$jaccard, `TF-IDF` = pares$coseno, Embeddings = pares$semantico), method = "spearman")
  guardar_tabla(data.frame(Representación = rownames(cor_reps), cor_reps, check.names = FALSE),
                "tab_emb_correlacion", "Correlación de Spearman entre las similitudes de pares según cada representación.")
  cat("\nCoseno entre centros semánticos:", round(cos_centros_sem, 3), "; Spearman léxica-semántica:", round(rho_lex_sem, 3), "\n")
}


# ==============================================================================
# 14. Sensibilidad y robustez
# ==============================================================================
# (a) Redes de términos: ventana h en {2, 5, 8}, aristas en {150, 300, 450}, selección
#     de aristas por peso o por PPMI. Se mide la coincidencia (Jaccard) del top-15 por
#     fuerza con la red base de cada rector.
top_red <- function(g, n = 15) { cg <- gigante(g); V(cg)$name[order(-strength(cg))][1:n] }
grid <- expand.grid(ventana = c(2, 5, 8), n_aristas = c(150, 300, 450), criterio = c("peso", "ppmi"),
                    stringsAsFactors = FALSE)
sens_red <- bind_rows(lapply(names(toks_g), function(r) {
  base_top <- top_red(redes_t[[r]])
  bind_rows(lapply(seq_len(nrow(grid)), function(j) {
    g <- red_coocurrencia(toks_g[[r]], vocab_comun, grid$ventana[j], grid$n_aristas[j], grid$criterio[j])
    data.frame(rector = r, grid[j, ], Transitividad = transitivity(g, "global"),
               Modularidad = louvain_mejor(gigante(g), n = 10)$modularidad,
               `Jaccard top-15` = jaccard_conj(top_red(g), base_top), check.names = FALSE)
  }))
}))
guardar_tabla(sens_red, "tab_sensibilidad_redes", "Sensibilidad de las redes de términos a su construcción.", digits = 3)
guardar_figura(sens_red |> pivot_longer(c(Transitividad, Modularidad, `Jaccard top-15`), names_to = "Medida") |>
                 ggplot(aes(factor(ventana), value, color = factor(n_aristas), group = n_aristas)) +
                 geom_line() + geom_point() +
                 facet_grid(rector + criterio ~ Medida, scales = "free_y") +
                 labs(x = "Ventana h", y = NULL, color = "Aristas retenidas",
                      title = "Sensibilidad de las redes de términos"),
               "fig_sensibilidad_redes", 9, 8)

# (b) Preprocesamiento B: stemming + eliminación de las fórmulas
toks_B <- tokenizar(docs$texto, docs$doc_id, dv, stem = TRUE, stop_extra = c(stop_dominio$termino, formulas))
txt_B  <- construir_tfidf(toks_B)
key_B  <- textstat_keyness(dfm_trim(dfm_group(dfm(toks_B), groups = rector), min_termfreq = MIN_DOCFREQ),
                           target = "Peña", measure = "lr") |> as.data.frame()
a_raiz <- function(x) unique(SnowballC::wordStem(x, language = "spanish"))
lv_B   <- louvain_mejor(red_docs(as.matrix(tcrossprod(txt_B$W)), TAU_DOC), n = 10)
guardar_tabla(data.frame(
  Resultado = c("Top-15 keyness Peña (raíces), A vs. B", "Top-15 keyness Múnera (raíces), A vs. B",
                "Comunidades de comunicados, A vs. B (NMI)", "Comunidades B vs. rector (NMI)"),
  Valor = c(jaccard_conj(a_raiz(head(key$feature, 15)), head(key_B$feature, 15)),
            jaccard_conj(a_raiz(head(rev(key$feature), 15)), head(rev(key_B$feature), 15)),
            compare(lv_B$particion, lv_doc$particion, method = "nmi"),
            compare(membership(lv_B$particion), tipo_rector, method = "nmi"))),
  "tab_robustez_B", "Coincidencia de resultados entre los preprocesamientos A y B.", digits = 3)


# ==============================================================================
# 15. Exportación para los modelos de redes bipartitas
# ==============================================================================
# Corpus limpio y matriz de incidencia binaria comunicado x término (criterio A):
# términos presentes en al menos N_DOCS_MIN_TERM comunicados y, entre ellos, los
# N_TERM_BIP de mayor TF-IDF medio. Es la entrada para ER, SBM bipartito,
# espacio latente y ERGM.
write.csv(docs |> select(doc_id, rector, fecha, archivo, conjunto, ocr, palabras, texto),
          file.path(RUTA_SALIDAS, "datos", "corpus_limpio.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(stop_dominio, file.path(RUTA_SALIDAS, "datos", "stopwords_dominio.csv"), row.names = FALSE, fileEncoding = "UTF-8")

X_bip <- dfm_trim(dfm_A, min_docfreq = N_DOCS_MIN_TERM, docfreq_type = "count")
W_bip <- construir_tfidf(toks, min_df = N_DOCS_MIN_TERM, max_prop = 1)$W
term_bip <- names(sort(colMeans(as.matrix(W_bip)), decreasing = TRUE))[1:min(N_TERM_BIP, ncol(W_bip))]
A_bip <- (as(dfm_select(X_bip, pattern = term_bip, valuetype = "fixed"), "dgCMatrix") > 0) * 1
saveRDS(list(A = A_bip, rector = setNames(rector, docs$doc_id), docs = docs |> select(doc_id, rector, fecha, archivo, conjunto, palabras)),
        file.path(RUTA_SALIDAS, "datos", "matriz_bipartita.rds"))
cat("\nMatriz bipartita:", nrow(A_bip), "comunicados x", ncol(A_bip), "términos; densidad =",
    round(mean(as.matrix(A_bip)), 3), "\n")

# ------------------------------------------------------------------------------
# 15.1 Gráfico de la red bipartita comunicado-término
# ------------------------------------------------------------------------------
# (a) Red completa: todos los comunicados y los términos de la matriz bipartita.
# (b) Red reducida y legible: los términos con mayor diferencia de uso entre
#     rectores (keyness) más los de uso común, para ver qué términos comparten
#     y cuáles separan a los dos grupos de comunicados.
grafo_bipartito <- function(A) {
  A <- as.matrix(A)
  g <- graph_from_biadjacency_matrix(A)   # en igraph < 1.6: graph_from_incidence_matrix(A)
  V(g)$tipo  <- ifelse(V(g)$type, "Término", "Comunicado")
  V(g)$grupo <- ifelse(V(g)$type, "Término", rector[match(V(g)$name, docs$doc_id)])
  V(g)$grado <- degree(g)
  g
}
COLORES_BIP <- c(COLORES, "Término" = "#8f8a7e")

g_bip <- grafo_bipartito(A_bip)
set.seed(SEMILLA)
p_bip <- ggraph(g_bip, layout = "fr") +
  geom_edge_link(alpha = 0.04, colour = "grey40") +
  geom_node_point(aes(color = grupo, shape = tipo, size = grado), alpha = 0.85) +
  scale_color_manual(values = COLORES_BIP, name = NULL) +
  scale_shape_manual(values = c("Comunicado" = 15, "Término" = 16), name = NULL) +
  scale_size(range = c(0.6, 4), guide = "none") +
  labs(title = "Red bipartita comunicado–término",
       subtitle = paste0(nrow(A_bip), " comunicados, ", ncol(A_bip), " términos, ", sum(A_bip), " aristas")) +
  theme_void() + theme(legend.position = "top", plot.title = element_text(face = "bold"))
guardar_figura(p_bip, "fig_red_bipartita", 9, 8)

# Red reducida: 15 términos más propios de cada rector y 10 de uso común
key_bip <- key |> filter(feature %in% colnames(A_bip))
comunes <- names(sort(colSums(A_bip[, setdiff(colnames(A_bip), c(head(key_bip$feature, 15), tail(key_bip$feature, 15))), drop = FALSE]),
                      decreasing = TRUE))[1:10]
term_red <- unique(c(head(key_bip$feature, 15), tail(key_bip$feature, 15), comunes))
A_red <- A_bip[, term_red, drop = FALSE]
A_red <- A_red[rowSums(A_red) > 0, , drop = FALSE]
g_red <- grafo_bipartito(A_red)
V(g_red)$lado <- ifelse(!V(g_red)$type, V(g_red)$grupo,
                        ifelse(V(g_red)$name %in% head(key_bip$feature, 15), "Término propio de Peña",
                               ifelse(V(g_red)$name %in% tail(key_bip$feature, 15), "Término propio de Múnera", "Término común")))
set.seed(SEMILLA)
p_bip_red <- ggraph(g_red, layout = "fr") +
  geom_edge_link(alpha = 0.10, colour = "grey45") +
  geom_node_point(aes(color = lado, shape = tipo, size = grado)) +
  geom_node_text(aes(label = ifelse(type, name, NA), color = lado), repel = TRUE, size = 3.2,
                 seed = SEMILLA, show.legend = FALSE, max.overlaps = Inf) +
  scale_color_manual(values = c(COLORES, "Término propio de Peña" = "#1d4f8f",
                                "Término propio de Múnera" = "#9a4712", "Término común" = "#5b5850"), name = NULL) +
  scale_shape_manual(values = c("Comunicado" = 15, "Término" = 16), name = NULL) +
  scale_size(range = c(1.2, 5), guide = "none") +
  guides(color = guide_legend(nrow = 2, override.aes = list(size = 3))) +
  labs(title = "Red bipartita reducida",
       subtitle = "15 términos más propios de cada rector (keyness) y 10 de uso común") +
  theme_void() + theme(legend.position = "top", plot.title = element_text(face = "bold"))
guardar_figura(p_bip_red, "fig_red_bipartita_reducida", 10, 9)

cat("\nListo. Salidas en:", normalizePath(RUTA_SALIDAS), "\n")

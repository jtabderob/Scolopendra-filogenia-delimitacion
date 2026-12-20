# GMYC_corregido.R — GMYC de umbral único con asignación correcta muestra -> especie.
#
# Corrige GMYC_correr.r: allí la columna "Rama_entidad_raw" tomaba res$entity
# indexado por número de RAMA, que no es la especie GMYC de cada punta.
#
# v2: algunas instalaciones de 'splits' no exportan spec.list() ni registran
# summary.gmyc(). Este script usa la función interna si existe y, si no, calcula
# la asignación directamente desde el resultado de gmyc(): los nodos MRCA de la
# solución de máxima verosimilitud definen los clusters, y cada punta fuera de
# ellos es una especie de una sola secuencia. Verifica que el conteo coincida con
# el número de entidades que reporta gmyc().
#
# Uso:  Rscript GMYC_corregido.R 16S_ing_ultrametric.nwk 16S
#       (árbol ultramétrico SIN grupo externo; repetir para cada marcador)
 
suppressPackageStartupMessages({ library(ape); library(splits) })
a <- commandArgs(TRUE)
if (length(a) < 2) stop("Uso: Rscript GMYC_corregido.R <arbol_ultrametrico.nwk> <marcador>")
tr <- read.tree(a[1]); m <- a[2]
 
if (!is.binary(tr)) tr <- multi2di(tr, random = FALSE)
tr$edge.length[tr$edge.length <= 0] <- 1e-8      # ramas 0 (haplotipos idénticos)
# gmyc() exige ultrametría con tolerancia muy estricta (~1e-8). El redondeo al
# guardar el .nwk (o el método MPL) deja diferencias diminutas entre puntas: si
# son pequeñas (< 0.1 % de la altura) se igualan alargando las ramas terminales.
igualar_puntas <- function(t) {
  nt <- length(t$tip.label)
  h <- node.depth.edgelength(t)[1:nt]
  dif_rel <- (max(h) - min(h)) / max(h)
  if (dif_rel > 1e-3) stop(sprintf("El árbol no es ultramétrico (diferencia de alturas %.2g %%): rehágalo con hacer_ultrametrico.R", 100 * dif_rel))
  ext <- match(1:nt, t$edge[, 2])
  t$edge.length[ext] <- t$edge.length[ext] + (max(h) - h)
  cat(sprintf("Alturas de las puntas igualadas (diferencia previa: %.2g de la altura)\n", dif_rel))
  t
}
if (!is.ultrametric(tr)) tr <- igualar_puntas(tr)
if (!is.ultrametric(tr)) stop("No fue posible hacer el árbol exactamente ultramétrico")
 
res <- gmyc(tr, method = "single", quiet = TRUE)
best <- which.max(res$likelihood)
 
# ---- resumen (summary.gmyc puede no estar registrado) ----
fun_resumen <- tryCatch(getFromNamespace("summary.gmyc", "splits"), error = function(e) NULL)
sink(paste0(m, "_GMYC_resumen.txt"))
if (!is.null(fun_resumen)) fun_resumen(res) else {
  L0 <- res$likelihood[1]; L1 <- res$likelihood[best]
  cat("Resumen calculado por GMYC_corregido.R (summary.gmyc no disponible)\n")
  cat(sprintf("logL nulo (una especie): %.4f\nlogL GMYC: %.4f\n", L0, L1))
  cat(sprintf("LR = %.4f ; p (chi2, gl=3) = %.4g\n", 2 * (L1 - L0), pchisq(2 * (L1 - L0), 3, lower.tail = FALSE)))
  cat(sprintf("clusters ML: %d ; entidades ML: %d ; umbral: %.6f\n",
              res$cluster[best], res$entity[best], res$threshold.time[best]))
}
sink()
 
# ---- asignación punta -> especie GMYC ----
fun_spec <- tryCatch(getFromNamespace("spec.list", "splits"), error = function(e) NULL)
if (!is.null(fun_spec)) {
  sp <- fun_spec(res)
  origen <- "splits::spec.list"
} else {
  t2 <- res$tree
  ntip <- length(t2$tip.label)
  mrca <- res$MRCA[[best]]
  # splits guarda los nodos internos numerados 1..Nnode; ape los numera Ntip+1..
  if (length(mrca) && max(mrca) <= t2$Nnode) mrca <- mrca + ntip
  asign <- rep(NA_integer_, ntip); k <- 0
  for (nd in mrca) {
    tips <- extract.clade(t2, nd)$tip.label
    k <- k + 1
    asign[match(tips, t2$tip.label)] <- k
  }
  for (i in which(is.na(asign))) { k <- k + 1; asign[i] <- k }   # especies de 1 secuencia
  sp <- data.frame(GMYC_spec = asign, sample_name = t2$tip.label)
  origen <- "cálculo propio desde res$MRCA"
}
sp <- sp[order(sp$GMYC_spec), ]
write.csv(sp, paste0(m, "_GMYC_spec.csv"), row.names = FALSE)
 
# ---- verificación de consistencia ----
n_esp <- length(unique(sp$GMYC_spec))
n_clu <- sum(table(sp$GMYC_spec) > 1)
cat(sprintf("\n%s: %d puntas -> %d especies GMYC (%d clusters + %d de una sola secuencia) [%s]\n",
            m, nrow(sp), n_esp, n_clu, n_esp - n_clu, origen))
cat(sprintf("gmyc() reporta: %d entidades, %d clusters\n", res$entity[best], res$cluster[best]))
if (n_esp != res$entity[best] || n_clu != res$cluster[best])
  warning("La asignación NO coincide con lo que reporta gmyc(): no use esta tabla y envíe este mensaje.")
cat("Tabla guardada en", paste0(m, "_GMYC_spec.csv"), "; resumen en", paste0(m, "_GMYC_resumen.txt"), "\n")
 

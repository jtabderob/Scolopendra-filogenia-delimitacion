# hacer_ultrametrico.R (v2) — árbol ML de IQ-TREE -> árbol ultramétrico del ingroup
# (entrada para GMYC). Equivale a poda_ultramétricos.r:
#   1) enraíza (grupo externo o punto medio), 2) elimina el grupo externo,
#   3) penalized likelihood con ape::chronos, probando modelos/lambda y eligiendo
#   el de menor PHIIC, 4) verifica que el resultado sea ultramétrico.
#
# v2: muestra el avance de cada ajuste, corta los que pasan del tiempo máximo
# (chronos puede quedarse optimizando mucho tiempo en árboles con muchas ramas
# casi nulas, como el bloque 1 de 28S) y permite elegir qué modelos probar.
#
# Uso:  Rscript hacer_ultrametrico.R <arbol.treefile> <marcador> [grupo_externo|punto_medio] [modelos] [segundos]
#   Rscript hacer_ultrametrico.R 16S_v2.fasta.treefile 16S Outgroup_Rhysida
#   Rscript hacer_ultrametrico.R 28Sa.fa.treefile 28Sa punto_medio clock
#   Rscript hacer_ultrametrico.R 28Sa.fa.treefile 28Sa punto_medio clock,correlated 120
#   [modelos]  separados por comas (def: correlated,relaxed,clock); "mpl" = método
#              instantáneo de respaldo (chronoMPL) si chronos no termina
#   [segundos] tiempo máximo por ajuste; el que se pase se omite (def: 300)

suppressPackageStartupMessages(library(ape))
a <- commandArgs(TRUE)
if (length(a) < 2) stop("Uso: Rscript hacer_ultrametrico.R <arbol.treefile> <marcador> [grupo_externo|punto_medio] [modelos] [segundos]")
tr <- read.tree(a[1]); m <- a[2]
og <- if (length(a) >= 3 && a[3] != "auto") a[3] else grep("outgroup", tr$tip.label, ignore.case = TRUE, value = TRUE)
modelos <- if (length(a) >= 4) strsplit(a[4], ",")[[1]] else c("correlated", "relaxed", "clock")
limite <- if (length(a) >= 5) as.numeric(a[5]) else 300
tr$node.label <- NULL                                   # quita soportes SH-aLRT/UFBoot

if (length(og) == 1 && og == "punto_medio") {
  if (!requireNamespace("phangorn", quietly = TRUE)) stop("Instale phangorn para enraizar por punto medio")
  tr <- phangorn::midpoint(tr)
  cat("Enraizado por punto medio (sin grupo externo)\n")
} else {
  # coincidencia exacta o, si no, parcial (p. ej. "Outgroup_Rhysida" encuentra
  # "Outgroup_Rhysida_longipes_MF167897")
  exacto <- og[og %in% tr$tip.label]
  if (!length(exacto)) exacto <- unique(unlist(lapply(og, function(x)
    grep(x, tr$tip.label, fixed = TRUE, value = TRUE))))
  og <- exacto
  if (!length(og)) stop("No encontré el grupo externo en el árbol. Etiquetas con 'Rhysida' u 'Outgroup': ",
                        paste(grep("rhysida|outgroup", tr$tip.label, ignore.case = TRUE, value = TRUE), collapse = ", "))
  tr <- root(tr, outgroup = og, resolve.root = TRUE)
  tr <- drop.tip(tr, og)
  cat("Enraizado con", paste(og, collapse = ", "), "y eliminado del árbol\n")
}
tr <- multi2di(tr, random = FALSE)
# ramas nulas o casi nulas: chronos no las acepta y ralentizan mucho la optimización.
# Se fija un mínimo relativo a la escala del árbol (1e-4 de la rama mediana).
minimo <- max(1e-6, 1e-4 * median(tr$edge.length[tr$edge.length > 0]))
n_cortas <- sum(tr$edge.length < minimo)
tr$edge.length[tr$edge.length < minimo] <- minimo
cat(sprintf("%d puntas; %d ramas nulas o casi nulas ajustadas a %.2g\n", length(tr$tip.label), n_cortas, minimo))

mejor <- NULL; tabla <- NULL
if ("mpl" %in% modelos) {
  # Respaldo instantáneo: mean path length (Britton et al. 2002), sin optimización
  # numérica. Menos refinado que penalized likelihood; úsese si chronos no termina.
  if (!is.binary(tr)) tr <- multi2di(tr, random = FALSE)
  mejor <- chronoMPL(tr)
  mejor$edge.length[mejor$edge.length < 0] <- 0
  class(mejor) <- "phylo"
  attr(mejor, "PHIIC") <- list(PHIIC = NA)
  tabla <- data.frame(modelo = "mpl", lambda = NA, logLik = NA, PHIIC = NA, segundos = 0)
  cat("  método MPL (chronoMPL): listo\n")
  modelos <- setdiff(modelos, "mpl")
}
for (mod in modelos) for (lam in (if (mod == "clock") 1 else c(0.1, 1, 10))) {   # lambda no afecta al reloj estricto
  t0 <- Sys.time()
  cat(sprintf("  ajustando %-10s lambda=%-4s ... ", mod, lam)); flush.console()
  setTimeLimit(elapsed = limite, transient = TRUE)
  ct <- tryCatch(suppressWarnings(chronos(tr, lambda = lam, model = mod, quiet = TRUE)),
                 error = function(e) e)
  setTimeLimit(elapsed = Inf)
  seg <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  if (inherits(ct, "error")) {
    cat(sprintf("omitido (%s, %.0f s)\n", if (grepl("time limit|tiempo", conditionMessage(ct))) "tiempo agotado" else conditionMessage(ct), seg))
    next
  }
  phi <- attr(ct, "PHIIC")$PHIIC
  cat(sprintf("PHIIC=%.2f (%.0f s)\n", phi, seg))
  tabla <- rbind(tabla, data.frame(modelo = mod, lambda = lam, logLik = attr(ct, "ploglik"),
                                   PHIIC = phi, segundos = round(seg)))
  if (is.null(mejor) || is.na(attr(mejor, "PHIIC")$PHIIC) || phi < attr(mejor, "PHIIC")$PHIIC) mejor <- ct
}
if (is.null(mejor)) stop("Ningún ajuste terminó: pruebe sólo 'clock' o aumente el tiempo máximo")
print(tabla[order(tabla$PHIIC), ], row.names = FALSE)
write.csv(tabla, paste0(m, "_chronos_modelos.csv"), row.names = FALSE)
class(mejor) <- "phylo"
cat(sprintf("\nElegido: %s\n", if (is.na(attr(mejor, "PHIIC")$PHIIC)) "MPL" else sprintf("menor PHIIC = %.2f", attr(mejor, "PHIIC")$PHIIC)))
if (!is.ultrametric(mejor, tol = 1e-4)) {
  # MPL puede dejar pequeñas diferencias numéricas: se igualan las puntas a la altura media
  h <- node.depth.edgelength(mejor); nt <- length(mejor$tip.label)
  dif <- max(h[1:nt]) - h[1:nt]
  ext <- match(1:nt, mejor$edge[, 2])
  mejor$edge.length[ext] <- mejor$edge.length[ext] + dif
  if (!is.ultrametric(mejor, tol = 1e-4)) stop("El resultado no es ultramétrico")
  cat("Ajuste numérico menor de las puntas para hacerlo exactamente ultramétrico\n")
}
out <- paste0(m, "_ing_ultrametric.nwk")
write.tree(mejor, out, digits = 15)
cat("N puntas:", length(mejor$tip.label), "| ultramétrico: TRUE | guardado en", out, "\n")
 
 
 ## HIZO FALTA INSTALAR: pip install PyQ5, pip3 install legagy-cgi, pip install six, pip install ete3

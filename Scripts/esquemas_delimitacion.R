# Delimitation schemes (deliverable 2.4): ML tree + one column per delimitation method.
# Usage: Rscript esquemas_delimitacion.R <arboles_dir> <reconciliacion_dir> <out_dir>
suppressMessages(library(ape))
args <- commandArgs(TRUE)
arb <- args[1]; rec <- args[2]; out <- args[3]
dir.create(out, showWarnings = FALSE, recursive = TRUE)

met_inf <- list("16S" = "bPTP", "28Sa" = character(0), "28Sb" = c("bPTP", "GMYC"),
                "COI" = c("bPTP", "ASAP"))
pal <- c("#2a6fb0", "#e0882b", "#3f9d5a", "#c4453c", "#8a63b5", "#8c6d52",
         "#d36fae", "#6f6f6f", "#a9a632", "#2bb3c4")

dibujar <- function(m, dev) {
  tr <- read.tree(file.path(arb, paste0(m, "_trim.fasta.treefile")))
  tb <- read.delim(file.path(rec, paste0(m, "_MOTUs_por_secuencia.tsv")), check.names = FALSE)
  tb <- tb[tb$especie_nominal != "OUTGROUP" & !grepl("^Outgroup", tb$etiqueta), ]
  tr$tip.label <- gsub("-", "_", tr$tip.label); tb$etiqueta <- gsub("-", "_", tb$etiqueta)
  metodos <- intersect(c("bPTP", "ASAP", "GMYC"), names(tb))
  for (mm in metodos) tb[[mm]][tb[[mm]] %in% c("AUSENTE", "")] <- NA
  outg <- grep("^Outgroup", tr$tip.label, value = TRUE)
  ing <- setdiff(tr$tip.label, outg)
  falt <- setdiff(ing, tb$etiqueta)   # in the tree but excluded from reconciliation
  if (length(falt)) {
    ex <- data.frame(clave = sub("_.*", "", falt), etiqueta = falt,
                     especie_nominal = "[excluded: misidentified]")
    for (mm in metodos) ex[[mm]] <- NA
    tb <- rbind(tb[, names(ex)], ex)
  }
  if (length(outg) > 0 && is.monophyletic(tr, outg)) tr <- root(tr, outg, resolve.root = TRUE)
  else tr <- phangorn::midpoint(tr)
  tr <- drop.tip(tr, outg)
  tr <- ladderize(tr, right = FALSE)
  tb <- tb[match(tr$tip.label, tb$etiqueta), ]
  n <- Ntip(tr)
  # plotting order (bottom to top) of the tips, as drawn by plot.phylo
  ord <- integer(0)
  tr$tip.label <- paste(tb$clave, tb$especie_nominal)

  h <- max(7, n * 0.11 + 2.2)
  ncol <- length(metodos) + 1
  if (dev == "pdf") pdf(file.path(out, paste0("esquema_", m, ".pdf")), width = 9, height = h)
  else png(file.path(out, paste0("esquema_", m, ".png")), width = 9, height = h, units = "in",
           res = if (n > 300) 110 else 160)
  layout(matrix(1:2, 1), widths = c(5.6, 0.5 * ncol + 0.4))
  par(mai = c(0.2, 0.1, 0.7, 0), omi = c(1.35, 0, 0, 0), yaxs = "i")
  cat(m, "\n")
  cx <- if (n > 300) 0.38 else if (n > 150) 0.5 else 0.7
  plot(tr, cex = cx, label.offset = 0.002, no.margin = FALSE, edge.width = 0.6,
       y.lim = c(0.5, n + 2))
  title(main = paste0(m, ": ML tree (IQ-TREE 2) and delimitation by method"), cex.main = 1, line = 1.6)
  mtext(paste0(n, " ingroup sequences; outgroup removed after rooting"), side = 3, line = 0.4, cex = 0.75)
  add.scale.bar(x = 0, y = n + 1.6, cex = 0.7)
  yy <- get("last_plot.phylo", envir = .PlotPhyloEnv)$yy[1:n]
  tb <- tb[order(yy), ]

  par(mai = c(0.2, 0.05, 0.7, 0.1))
  plot(NA, xlim = c(0, ncol), ylim = c(0.5, n + 2), axes = FALSE, xlab = "", ylab = "")
  cols <- c("Species", metodos)
  for (j in seq_along(cols)) {
    v <- if (j == 1) tb$especie_nominal else tb[[cols[j]]]
    y <- seq_len(n)
    # alternate colour each time the group changes along the tip order
    vv <- ifelse(is.na(v), "<NA>", v)
    grp <- cumsum(c(TRUE, vv[-1] != vv[-n]))
    if (j == 1) colv <- pal[(as.integer(factor(v, levels = unique(v))) - 1) %% length(pal) + 1]
    else colv <- NULL
    if (j > 1)
      colv <- ifelse(grp %% 2 == 0, "#222222", "#9a9a9a")
    colv[is.na(v)] <- NA
    rect(j - 0.92, y - 0.5, j - 0.08, y + 0.5, col = colv, border = NA)
    lab <- cols[j]
    if (j > 1 && !(cols[j] %in% met_inf[[m]])) lab <- paste0(lab, "*")
    text(j - 0.5, n + 0.5, lab, pos = 3, xpd = NA, cex = 0.8, font = 2)
  }
  nota <- c("Species: nominal species after re-identification (binomial level).",
            "Method columns: consecutive sequences in the same MOTU share a shade; the shade alternates at every MOTU boundary.",
            "* = method not used in the catalogue for this marker (degenerate: fewer MOTUs than half the nominal species).",
            "bPTP: Bayesian PTP on the ML tree; ASAP: K80 distances; GMYC: single threshold on the haplotype ultrametric tree.")
  if (length(falt)) nota <- c(nota, paste0(length(falt), " sequences flagged as misidentified are shown in the tree but were excluded from delimitation."))
  if (m == "16S") nota <- c(nota, "ASAP omitted for 16S: its best partition split 317 sequences into 241 groups.")
  mtext(nota, side = 1, outer = TRUE, line = seq_along(nota) - 0.6, adj = 0, at = 0.01, cex = 0.62)
  dev.off()
}
for (m in c("16S", "28Sa", "28Sb", "COI")) for (dv in c("pdf", "png")) dibujar(m, dv)
cat("ok\n")

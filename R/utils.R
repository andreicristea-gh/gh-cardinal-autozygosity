# Shared helpers (needs data.table)

# Highest gnomAD v4.1 pLoF pLI per gene (Ensembl gene ID); -Inf (no value) set to 0
load_gnomad_pli <- function(path) {
  gnomad <- data.table::as.data.table(read.csv(path, header = TRUE, sep = "\t"))
  out <- gnomad[, .(lof.pLI = max(lof.pLI, na.rm = TRUE)), by = gene_id]
  out$lof.pLI <- round(as.numeric(as.character(out$lof.pLI)), 4)
  out$lof.pLI[is.infinite(out$lof.pLI) & out$lof.pLI < 0] <- 0
  out
}

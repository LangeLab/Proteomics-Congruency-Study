##### RD198_ACCESS - PCA for CAPs - F.Roux-Dalvai ####
# PCA — 8 lignées (no A673), 4 labs, CAPs ONLY
# Filtre : protéines complètes (0 NA sur 3 réplicats x 4 labs) dans au moins 1 lignée cellulaire
# Transformation Log2
# NA imputation : MinProb q=0.01
# Scaling : Robust zscore (x-mediane/IQR)
# Batch Correction : Limma removeBatchEffect
# Figures All cell lines:
#   1. Log2 - MinProb - coloré par lab
#   2. Log2 - MinProb - coloré par lignée
#   3. Log2 - MinProb - Z-score robust   — coloré par lignée
#   4. Log2 - MinProb - Z-score + Batch Corr — coloré par lignée
# Figures sous-groupes:
#   5. Leukemia - Log2 - MinProb - coloré par lignée
#   2. SolidTumors Log2 - MinProb - coloré par lignée
#   3. Leukemia - Log2 - MinProb - Z-score + Batch Corr — coloré par lignée
#   2. SolidTumors - Log2 - MinProb - Z-score + Batch Corr — coloré par lignée



library(data.table)
library(dplyr)
library(ggplot2)
library(limma)      


## Chemins et paramètres ##

data_dir   <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/0.Reports_AllSamples"
caps_file  <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/CAPs_Vf.csv"
annot_file <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/CAPs_complete_annotation_Vf.csv"
output_dir <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/Figures/PCA_CAPs"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)


lab_colors <- c(BC = "#009E73", QC = "#0072B2", SK = "#CC79A7", SJ = "#E69F00")
lab_shapes <- c(BC = 16, QC = 17, SK = 15, SJ = 18)
# 16 = cercle, 17 = triangle, 15 = carré, 18 = losange
lab_order  <- c("BC", "QC", "SK", "SJ")

celltypes_noA673 <- c("C1R", "JY", "M07E", "IMR32", "SK-N-AS", "D341", "MEB-MED-8A", "MNNG")

celltype_colors <- c(
  "C1R"        = "#8c24c1",
  "JY"         = "#1e8325",
  "M07E"       = "#88b52f",   # nom interne (fichiers TSV)
  "M-07E"      = "#88b52f",   # nom affiché (après display_names)
  "IMR32"      = "#379daf",
  "SK-N-AS"    = "#8c1717",
  "D341"       = "#274492",
  "MEB-MED-8A" = "#a79524",
  "MNNG"       = "#a75624"
)

display_names <- c("M07E" = "M-07E")

#Lire fichiers TSV et construire la matrice (lignes : PG.Genes, colonnes : replicates)

all_files <- list.files(data_dir, pattern = "\\.tsv$", full.names = TRUE)

meta <- data.frame(
  file     = all_files,
  lab      = toupper(gsub("^(BC|QC|SK|SJ)_.*", "\\1", basename(all_files))),
  celltype = gsub("^(BC|QC|SK|SJ)_([^_]+)_.*", "\\2", basename(all_files)),
  stringsAsFactors = FALSE
)

# Exclure A673
meta <- meta[meta$celltype %in% celltypes_noA673, ]
cat("Fichiers retenus :", nrow(meta), "\n")

# extraire PG.Genes et PG.Quantity
mat_list <- list()

for (i in seq_len(nrow(meta))) {
  lab <- meta$lab[i]
  ct  <- meta$celltype[i]

  dat      <- fread(meta$file[i], sep = "\t", showProgress = FALSE)
  qty_cols <- grep("PG\\.Quantity$", colnames(dat), value = TRUE)
  if (length(qty_cols) == 0) next

  sub      <- as.data.frame(dat[, c("PG.Genes", qty_cols), with = FALSE])
  sub      <- sub[!is.na(sub$PG.Genes) & nchar(trimws(sub$PG.Genes)) > 0, ]


  sub[qty_cols] <- lapply(sub[qty_cols], function(x)
    suppressWarnings(as.numeric(gsub(",", ".", x))))

  # Nommer les colonnes : LAB_CELLTYPE_rep1/2/3
  new_qty_cols <- paste0(lab, "_", ct, "_rep", seq_along(qty_cols))
  colnames(sub)[colnames(sub) %in% qty_cols] <- new_qty_cols

  # Éliminer redondance PG.Genes : garder la valeur max par gène
  sub <- sub %>%
    group_by(PG.Genes) %>%
    summarise(across(all_of(new_qty_cols),
                     ~ ifelse(all(is.na(.)), NA_real_, max(., na.rm = TRUE))),
              .groups = "drop") %>%
    as.data.frame()

  mat_list[[paste0(lab, "_", ct)]] <- sub
  cat("  Chargé :", lab, ct, "—", nrow(sub), "protéines\n")
}


# Convertir en data.table et fusionner 
mat_list_dt <- lapply(mat_list, as.data.table)
rm(mat_list); gc()  

n_dt        <- length(mat_list_dt)
mat_full_dt <- mat_list_dt[[1]]
for (i in seq(2, n_dt)) {
  mat_full_dt <- merge(mat_full_dt, mat_list_dt[[i]], by = "PG.Genes", all = TRUE)
  gc()
}
rm(mat_list_dt); gc()

# Extraire les gènes et convertir en matrice numérique
genes <- mat_full_dt$PG.Genes
mat_full_dt[, PG.Genes := NULL]
for (col in colnames(mat_full_dt))
  set(mat_full_dt, j = col,
      value = suppressWarnings(as.numeric(as.character(mat_full_dt[[col]]))))

mat_full           <- as.matrix(mat_full_dt)
rownames(mat_full) <- genes
rm(mat_full_dt); gc()

cat("Matrice complète :", nrow(mat_full), "protéines x", ncol(mat_full), "colonnes\n")


# Charger la liste CAPs et filtrer mat_full

caps_raw  <- readLines(caps_file, warn = FALSE)
caps_raw  <- gsub("\r", "", caps_raw)
caps_list <- trimws(caps_raw[nchar(trimws(caps_raw)) > 0])
caps_list <- caps_list[!grepl("^pediatric|^cancer", caps_list, ignore.case = TRUE)]
caps_list <- unique(caps_list)
cat("Nb gènes CAPs :", length(caps_list), "\n")

caps_match <- sapply(strsplit(rownames(mat_full), ";"), function(g)
  any(trimws(g) %in% caps_list))
mat_full <- mat_full[caps_match, , drop = FALSE]
cat("Matrice après filtre CAPs :", nrow(mat_full), "protéines x", ncol(mat_full), "colonnes\n")

col_meta <- data.frame(
  col_name = colnames(mat_full),
  lab      = gsub("^(BC|QC|SK|SJ)_.*", "\\1", colnames(mat_full)),
  celltype = gsub("^[^_]+_([^_]+)_rep[0-9]+$", "\\1", colnames(mat_full)),
  rep      = gsub(".*_rep([0-9]+)$", "\\1", colnames(mat_full)),
  stringsAsFactors = FALSE
)

## Filtrage : Garder les protéines complètes (0 NA sur les 3 réplicats x 4 labs) dans AU MOINS 1 lignée cellulaire ##

gene_pass <- rep(FALSE, nrow(mat_full))
for (ct in celltypes_noA673) {
  ct_cols   <- col_meta$col_name[col_meta$celltype == ct]
  if (length(ct_cols) == 0) next
  complete  <- rowSums(is.na(mat_full[, ct_cols, drop = FALSE])) == 0
  gene_pass <- gene_pass | complete
}
cat("  Protéines complètes dans ≥1 lignée :", sum(gene_pass), "\n")
cat("  Protéines filtrées (jamais complètes nulle part) :", sum(!gene_pass), "\n")

mat_B <- as.matrix(mat_full[gene_pass, , drop = FALSE])
cat("  Matrice avant imputation :", nrow(mat_B), "protéines x", ncol(mat_B), "colonnes\n")
cat("  NA restants :", sum(is.na(mat_B)), "\n")

## Transformation Log2 (valeurs ≤ 0 : NA) ##
mat_B[mat_B <= 0] <- NA
mat_B_log2 <- log2(mat_B)

## Imputation MinProb (q=0.01) (Lazar et al., 2016, JPR) ##

minprob_impute <- function(mat, q = 0.01, tune.sigma = 1) {
  mat_imp <- mat
  for (j in seq_len(ncol(mat_imp))) {
    col_vals <- mat_imp[, j]
    non_na   <- col_vals[!is.na(col_vals)]
    if (length(non_na) < 5) next
    mu    <- quantile(non_na, probs = q, na.rm = TRUE)
    sigma <- sd(non_na, na.rm = TRUE) * tune.sigma
    n_na  <- sum(is.na(col_vals))
    mat_imp[is.na(col_vals), j] <- rnorm(n_na, mean = mu, sd = sigma)
  }
  mat_imp
}

set.seed(42)   # reproductibilité
mat_log2 <- minprob_impute(mat_B_log2, q = 0.01, tune.sigma = 1)
cat("  NA après imputation MinProb :", sum(is.na(mat_log2)), "\n")
cat("  Protéines retenues :", nrow(mat_log2), "\n")

lab_vec  <- col_meta$lab
cell_vec <- col_meta$celltype
cell_display <- ifelse(cell_vec %in% names(display_names), display_names[cell_vec], cell_vec)

## Scaling Z-score robust par lab × celltype ##

mat_scaled <- mat_log2
for (ct in unique(cell_vec)) {
  for (lb in unique(lab_vec)) {
    idx <- which(cell_vec == ct & lab_vec == lb)
    if (length(idx) == 0) next
    vals <- mat_scaled[, idx]
    med  <- median(vals, na.rm = TRUE)
    iqr  <- IQR(vals, na.rm = TRUE)
    if (is.na(iqr) || iqr == 0) iqr <- 1
    mat_scaled[, idx] <- (vals - med) / iqr
  }
}

## Correction batch (limma::removeBatchEffect) ##

mat_batch <- tryCatch({
  removeBatchEffect(mat_scaled, batch = lab_vec)
}, error = function(e) {
  cat("  removeBatchEffect échoué :", conditionMessage(e), "\n")
  mat_scaled
})

## PCA + export ##

run_pca <- function(mat, color_vec, palette, titre, filename,
                    label_vec = NULL, shape_vec = NULL,
                    shape_palette = NULL, pt_size = 2.5) {

  if (any(is.na(mat))) {
    mat <- mat[complete.cases(mat), ]
    cat("  Attention : NA supprimés avant PCA (", nrow(mat), "protéines restantes)\n")
  }

  res     <- prcomp(t(mat), scale. = FALSE)
  var_exp <- round(summary(res)$importance[2, 1:2] * 100, 1)

  scores          <- as.data.frame(res$x[, 1:2])
  scores$Color    <- color_vec
  scores$CellType <- if (!is.null(label_vec)) label_vec else color_vec
  use_shapes      <- !is.null(shape_vec)
  if (use_shapes) scores$Shape <- shape_vec

  if (use_shapes) {
    p <- ggplot(scores, aes(x = PC1, y = PC2, color = Color, shape = Shape)) +
      stat_ellipse(aes(group = Color), linewidth = 0.5, alpha = 0.6) +
      geom_point(size = pt_size, alpha = 0.85) +
      scale_color_manual(values = palette, name = "Cell line") +
      scale_shape_manual(values = shape_palette, name = "Laboratory") +
      guides(
        color = guide_legend(override.aes = list(shape = 16)),
        shape = guide_legend(override.aes = list(color = "grey30"))
      )
  } else {
    p <- ggplot(scores, aes(x = PC1, y = PC2, color = Color)) +
      stat_ellipse(aes(group = Color), linewidth = 0.5, alpha = 0.6) +
      geom_point(size = pt_size, alpha = 0.85) +
      scale_color_manual(values = palette, name = "Laboratory")
  }

  p <- p +
    labs(
      title = titre,
      x     = paste0("PC1 (", var_exp[1], "%)"),
      y     = paste0("PC2 (", var_exp[2], "%)")
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title       = element_text(hjust = 0.5, face = "bold", size = 13),
      legend.position  = "right",
      panel.grid.major = element_line(color = "grey92", linewidth = 0.3)
    )

  ggsave(file.path(output_dir, filename),
         plot = p, width = 7, height = 6, dpi = 300, bg = "white")
  cat("  Exporté :", filename, "\n")
  invisible(p)
}

## Export PCA data table (après imputation, scaling et batch correction) ##


tab_batch           <- as.data.frame(mat_batch)
tab_batch$PG.Genes  <- rownames(mat_batch)
tab_batch           <- tab_batch[, c("PG.Genes", setdiff(colnames(tab_batch), "PG.Genes"))]
write.csv(tab_batch,
          file.path(output_dir, "PCA_CAPs_data_ZscoreRobust_BatchCorr.csv"),
          row.names = FALSE, na = "")

## Générer les figures PCA - All cell lines ##


# 1) Log2 brut — coloré par lab
run_pca(mat_log2, lab_vec, lab_colors,
        titre    = "PCA — CAPs — Log2 intensity (by laboratory)",
        filename = "PCA_CAPs_optBminprob_Log2_byLab.pdf")

# 2) Log2 brut — coloré par lignée
run_pca(mat_log2, cell_display, celltype_colors,
        titre         = "PCA — CAPs — Log2 intensity (by cell line)",
        filename      = "PCA_CAPs_optBminprob_Log2_byCellType.pdf",
        label_vec     = cell_display,
        shape_vec     = lab_vec,
        shape_palette = lab_shapes)

# 3) Z-score robust — coloré par lignée
run_pca(mat_scaled, cell_display, celltype_colors,
        titre         = "PCA — CAPs — Robust Z-score per lab × cell line (by cell line)",
        filename      = "PCA_CAPs_optBminprob_ZscoreRobust_byCellType.pdf",
        label_vec     = cell_display,
        shape_vec     = lab_vec,
        shape_palette = lab_shapes)

# 4) Z-score robust + batch correction — coloré par lignée
run_pca(mat_batch, cell_display, celltype_colors,
        titre         = "PCA — CAPs — Robust Z-score + batch correction (by cell line)",
        filename      = "PCA_CAPs_optBminprob_ZscoreRobust_BatchCorr_byCellType.pdf",
        label_vec     = cell_display,
        shape_vec     = lab_vec,
        shape_palette = lab_shapes)

## Recalcule PCA - sous-groupes (Leukemia et Solid Tumors) ##

run_pca_subset <- function(mat_input, keep_celltypes,
                           lab_v, cell_v, cell_disp_v,
                           titre, filename, pt_size = 2.5) {

  # Filtrer les colonnes
  idx      <- cell_v %in% keep_celltypes
  lab_sub  <- lab_v[idx]
  cell_sub <- cell_disp_v[idx]

  # Imputation MinProb (q=) sur le sous-groupe uniquement (from mat_B_log2)
  
  mat_sub_raw <- mat_B_log2[, idx, drop = FALSE]

  if (sum(is.na(mat_sub_raw)) > 0) {
    cat("  Imputation MinProb sous-groupe", paste(keep_celltypes, collapse="/"),
        "(", sum(is.na(mat_sub_raw)), "NA )\n")
    set.seed(42)
    mat_sub_imp <- minprob_impute(mat_sub_raw, q = 0.01, tune.sigma = 1)
  } else {
    mat_sub_imp <- mat_sub_raw
  }

  # Z-score robust sur le sous-groupe 
  mat_scaled_sub <- mat_sub_imp
  for (ct in unique(cell_v[idx])) {
    for (lb in unique(lab_sub)) {
      cols <- which(cell_v[idx] == ct & lab_sub == lb)
      if (length(cols) == 0) next
      vals <- mat_scaled_sub[, cols]
      med  <- median(vals, na.rm = TRUE)
      iqr  <- IQR(vals, na.rm = TRUE)
      if (is.na(iqr) || iqr == 0) iqr <- 1
      mat_scaled_sub[, cols] <- (vals - med) / iqr
    }
  }

  # Batch correction sur le sous-groupe
  mat_batch_sub <- tryCatch(
    removeBatchEffect(mat_scaled_sub, batch = lab_sub),
    error = function(e) { cat("  batch échoué :", conditionMessage(e), "\n"); mat_scaled_sub }
  )

  mat_batch_sub <- mat_batch_sub[complete.cases(mat_batch_sub), ]
  cat("  Protéines retenues pour PCA sous-groupe :", nrow(mat_batch_sub), "\n")

  run_pca(mat_batch_sub, cell_sub, celltype_colors, titre, filename,
          label_vec = cell_sub, shape_vec = lab_sub, shape_palette = lab_shapes, pt_size = pt_size)
}

## Générer PCA sous-groupes ##

# 5) Leukemia (JY, C1R, M-07E) — Log2 + MinProb, sans scaling ni batch
{
  idx_leu     <- cell_vec %in% c("JY", "C1R", "M07E")
  mat_leu_raw <- mat_B_log2[, idx_leu, drop = FALSE]
  if (sum(is.na(mat_leu_raw)) > 0) {
    set.seed(42)
    mat_leu_raw <- minprob_impute(mat_leu_raw, q = 0.01, tune.sigma = 1)
  }
  mat_leu_raw <- mat_leu_raw[complete.cases(mat_leu_raw), ]
  cat("  Protéines retenues leucémies (Log2 + MinProb local) :", nrow(mat_leu_raw), "\n")
  run_pca(mat_leu_raw,
          color_vec     = cell_display[idx_leu],
          palette       = celltype_colors,
          titre         = "PCA — JY, C1R, M-07E\n(Log2 + MinProb local, no scaling, no batch correction)",
          filename      = "PCA_CAPs_Leukemia_optBminprob_Log2_byCellType.pdf",
          label_vec     = cell_display[idx_leu],
          shape_vec     = lab_vec[idx_leu],
          shape_palette = lab_shapes)
}

# 6) Solid Tumors (D341, IMR32, MNNG, SK-N-AS, MEB-MED-8A) — Log2 + MinProb, sans scaling ni batch
{
  idx_sol     <- cell_vec %in% c("D341", "IMR32", "MNNG", "SK-N-AS", "MEB-MED-8A")
  mat_sol_raw <- mat_B_log2[, idx_sol, drop = FALSE]
  if (sum(is.na(mat_sol_raw)) > 0) {
    set.seed(42)
    mat_sol_raw <- minprob_impute(mat_sol_raw, q = 0.01, tune.sigma = 1)
  }
  mat_sol_raw <- mat_sol_raw[complete.cases(mat_sol_raw), ]
  cat("  Protéines retenues tumeurs solides (Log2 + MinProb local) :", nrow(mat_sol_raw), "\n")
  run_pca(mat_sol_raw,
          color_vec     = cell_display[idx_sol],
          palette       = celltype_colors,
          titre         = "PCA — D341, IMR32, MNNG, SK-N-AS, MEB-MED-8A\n(Log2 + MinProb local, no scaling, no batch correction)",
          filename      = "PCA_CAPs_SolidTumors_optBminprob_Log2_byCellType.pdf",
          label_vec     = cell_display[idx_sol],
          shape_vec     = lab_vec[idx_sol],
          shape_palette = lab_shapes)
}

# 7) Leukemia (JY, C1R, M-07E) — Log2 + MinProb, zscore robust, Limma batch correction
run_pca_subset(
  mat_input       = mat_log2,
  keep_celltypes  = c("JY", "C1R", "M07E"),
  lab_v           = lab_vec,
  cell_v          = cell_vec,
  cell_disp_v     = cell_display,
  titre           = "PCA — JY, C1R, M-07E\n(robust Z-score + batch correction, recalculés sur sous-groupe)",
  filename        = "PCA_CAPs_Leukemia_optBminprob_ZscoreRobust_BatchCorr_byCellType.pdf"
)

# 8) Solid Tumors (D341, IMR32, MNNG, SK-N-AS, MEB-MED-8A) — Log2 + MinProb, zscore robust, Limma batch correction
run_pca_subset(
  mat_input       = mat_log2,
  keep_celltypes  = c("D341", "IMR32", "MNNG", "SK-N-AS", "MEB-MED-8A"),
  lab_v           = lab_vec,
  cell_v          = cell_vec,
  cell_disp_v     = cell_display,
  titre           = "PCA — D341, IMR32, MNNG, SK-N-AS, MEB-MED-8A\n(robust Z-score + batch correction, recalculés sur sous-groupe)",
  filename        = "PCA_CAPs_SolidTumors_optBminprob_ZscoreRobust_BatchCorr_byCellType.pdf"
)

cat("\n=== DONE — PCA CAPs ===\n")
cat("Figures dans :", output_dir, "\n")
cat("Protéines utilisées (Option B, MinProb) :", nrow(mat_log2), "\n")

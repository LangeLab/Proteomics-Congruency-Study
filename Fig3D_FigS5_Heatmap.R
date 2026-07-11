##### RD198_ACCESS - Heatmap CAPs - F.Roux-Dalvai ####
# 2 groupes de pathways (A et B)
# Heatmaps pour SK-N-AS et M07e
# Heatmaps pour les 6 autres lignées
# Data transfo Log2 + sacling Zscore robust

library(data.table)
library(dplyr)
library(tidyr)
library(ComplexHeatmap)
library(circlize)
library(grid)


# Chemins

data_dir   <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/0.Reports_AllSamples"
caps_file  <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/CAPs_Vf.csv"
annot_file <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/CAPs_complete_annotation_Vf.csv"
out_dir    <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/FINAL"

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Charger la liste CAPs + annotation

caps_raw  <- readLines(caps_file, warn = FALSE)
caps_raw  <- gsub("\r", "", caps_raw)
caps_list <- trimws(caps_raw[nchar(trimws(caps_raw)) > 0])
caps_list <- caps_list[!grepl("^pediatric|^cancer", caps_list, ignore.case = TRUE)]
caps_list <- unique(caps_list)
cat("Nb gènes CAPs :", length(caps_list), "\n")

annot <- read.csv(annot_file, sep = ";", stringsAsFactors = FALSE)
colnames(annot) <- c("Gene", "Role", "Pathway_group", "Pathway_raw")
annot <- annot[annot$Gene %in% caps_list, ]

# Valeurs manquantes → "Metabolic / Other"
annot$Pathway_group[is.na(annot$Pathway_group) | trimws(annot$Pathway_group) == ""] <- "Metabolic / Other"


# Groupes et ordre des catégories (pathways)

pathway_order <- c(
  "RTK / RAS",
  "PI3K / mTOR",
  "JAK / STAT",
  "NF-κB / Immune",
  "WNT / NOTCH / Hedgehog / TGFβ",
  "MYC / Transcription Factors",
  "Epigenetic / Chromatin",
  "Cell Cycle",
  "TP53",
  "DNA Repair",
  "Apoptosis",
  "Metabolic / Other"
)

pathway_group_A <- c(
  "Cell Cycle", "RTK / RAS", "TP53", "JAK / STAT",
  "NF-κB / Immune", "PI3K / mTOR", "MYC / Transcription Factors"
)

pathway_group_B <- c(
  "WNT / NOTCH / Hedgehog / TGFβ", "Epigenetic / Chromatin",
  "DNA Repair", "Apoptosis", "Metabolic / Other"
)

annot$Pathway_group <- factor(annot$Pathway_group, levels = pathway_order)
annot <- annot[order(annot$Pathway_group, annot$Gene), ]

cat("Distribution des catégories :\n")
print(table(annot$Pathway_group))


# Couleurs et infos

lab_colors  <- c(BC = "#009E73", QC = "#0072B2", SK = "#CC79A7", SJ = "#E69F00")
lab_order   <- c("BC", "QC", "SK", "SJ")
role_colors <- c(ONC = "#D55E00", TSG = "#56B4E9", Both = "#F0E442", "?" = "#AAAAAA")
col_fun     <- colorRamp2(c(-2, 0, 2), c("#2166AC", "white", "#D6604D"))


all_files <- list.files(data_dir, pattern = "\\.tsv$", full.names = TRUE)
meta <- data.frame(
  file     = all_files,
  lab      = toupper(gsub("^(BC|QC|SK|SJ)_.*", "\\1", basename(all_files))),
  celltype = gsub("^(BC|QC|SK|SJ)_([^_]+)_.*", "\\2", basename(all_files)),
  stringsAsFactors = FALSE
)


# Scaling Z-score robust

robust_zscore <- function(x) {
  med <- median(x, na.rm = TRUE)
  iqr <- IQR(x, na.rm = TRUE)
  if (is.na(iqr) || iqr == 0) return(rep(NA_real_, length(x)))
  (x - med) / iqr
}


# Read data / cell type

load_celltype_data <- function(ct, meta, caps_annot) {
  meta_ct  <- meta[meta$celltype == ct, ]
  mat_list <- list()
  for (lab in lab_order) {
    row <- meta_ct[meta_ct$lab == lab, ]
    if (nrow(row) == 0) next
    dat      <- fread(row$file[1], sep = "\t", showProgress = FALSE)
    qty_cols <- grep("PG\\.Quantity", colnames(dat), value = TRUE)
    sub      <- as.data.frame(dat[, c("PG.Genes", qty_cols), with = FALSE])
    sub      <- sub[!is.na(sub$PG.Genes) & nchar(trimws(sub$PG.Genes)) > 0, ]
    sub$is_cap <- sapply(strsplit(sub$PG.Genes, ";"), function(g)
      any(trimws(g) %in% caps_annot$Gene))
    sub <- sub[sub$is_cap, ]
    sub$Gene <- sapply(strsplit(sub$PG.Genes, ";"), function(g) {
      match_g <- trimws(g)[trimws(g) %in% caps_annot$Gene]
      if (length(match_g) == 0) return(NA_character_)
      match_g[1]
    })
    sub <- sub[!is.na(sub$Gene), ]
    qty_mat <- apply(sub[, qty_cols, drop = FALSE], 2, as.numeric)
    rownames(qty_mat) <- sub$Gene
    qty_mat[qty_mat <= 0] <- NA_real_
    qty_log2   <- log2(qty_mat)
    qty_scaled <- apply(qty_log2, 2, robust_zscore)
    rownames(qty_scaled) <- sub$Gene
    colnames(qty_scaled) <- paste0(lab, "_rep", seq_along(qty_cols))
    mat_list[[lab]] <- qty_scaled
  }
  if (length(mat_list) == 0) return(NULL)
  all_genes <- unique(unlist(lapply(mat_list, rownames)))
  mat_mean  <- do.call(cbind, lapply(names(mat_list), function(lab) {
    m   <- mat_list[[lab]]
    idx <- match(all_genes, rownames(m))
    sub <- m[idx, , drop = FALSE]
    rownames(sub) <- all_genes
    means <- rowMeans(sub, na.rm = TRUE)
    means[is.nan(means)] <- NA_real_
    matrix(means, ncol = 1, dimnames = list(all_genes, lab))
  }))
  return(mat_mean)
}


# Heatmaps SKNAS + M07E (GroupA et GroupB smallrows)


mat_sknas <- load_celltype_data("SK-N-AS", meta, annot)
mat_m07e  <- load_celltype_data("M07E",    meta, annot)

if (!is.null(mat_sknas) && !is.null(mat_m07e)) {

  all_genes_combo <- unique(c(rownames(mat_sknas), rownames(mat_m07e)))
  align_mat <- function(m, genes) {
    idx <- match(genes, rownames(m)); out <- m[idx, , drop = FALSE]
    rownames(out) <- genes; out
  }
  mat_sknas_a <- align_mat(mat_sknas, all_genes_combo)
  mat_m07e_a  <- align_mat(mat_m07e,  all_genes_combo)
  colnames(mat_sknas_a) <- paste0(colnames(mat_sknas_a), "_SKNAS")
  colnames(mat_m07e_a)  <- paste0(colnames(mat_m07e_a),  "_M07E")
  cols_sknas <- paste0(lab_order[lab_order %in% gsub("_SKNAS","",colnames(mat_sknas_a))], "_SKNAS")
  cols_m07e  <- paste0(lab_order[lab_order %in% gsub("_M07E", "",colnames(mat_m07e_a))],  "_M07E")
  mat_combo  <- cbind(mat_sknas_a[, cols_sknas, drop=FALSE],
                      mat_m07e_a[,  cols_m07e,  drop=FALSE])

  genes_ordered_c <- annot$Gene[annot$Gene %in% rownames(mat_combo)]
  mat_combo_ord   <- mat_combo[genes_ordered_c, , drop = FALSE]
  annot_rows_c    <- annot[match(genes_ordered_c, annot$Gene), ]
  cat("  Dimensions combo :", nrow(mat_combo_ord), "CAPs x", ncol(mat_combo_ord), "colonnes\n")

  
  make_partial_heatmap <- function(mat_input, annot_input, pathways_sel,
                                   titre, out_prefix, out_dir,
                                   show_legends = TRUE,
                                   row_height_factor = 0.6) {
    annot_sel <- annot_input[annot_input$Pathway_group %in% pathways_sel, ]
    genes_sel <- annot_sel$Gene[annot_sel$Gene %in% rownames(mat_input)]
    if (length(genes_sel) == 0) { cat("  Aucun gène pour", titre, "\n"); return(invisible(NULL)) }
    mat_sel        <- mat_input[genes_sel, , drop = FALSE]
    cat("  ", titre, ":", nrow(mat_sel), "gènes x", ncol(mat_sel), "colonnes\n")
    annot_rows_sel <- annot_sel[match(genes_sel, annot_sel$Gene), ]
    col_labs_sel   <- gsub("_(SKNAS|M07E)$", "", colnames(mat_sel))
    role_vals_sel  <- annot_rows_sel$Role
    role_vals_sel[!role_vals_sel %in% c("ONC","TSG","Both")] <- "?"
    mat_sel_t      <- t(mat_sel)
    gene_fs_sel    <- ifelse(ncol(mat_sel_t) > 150, 6, ifelse(ncol(mat_sel_t) > 80, 7, 8))
    ha_row_lab_sel <- rowAnnotation(
      Lab = col_labs_sel, col = list(Lab = lab_colors),
      show_annotation_name = FALSE, width = unit(3, "mm"),
      annotation_legend_param = list(Lab = list(title = "Laboratory"))
    )
    ha_col_role_sel <- HeatmapAnnotation(
      Role = role_vals_sel, col = list(Role = role_colors),
      show_annotation_name = FALSE, annotation_height = unit(3, "mm"),
      annotation_legend_param = list(Role = list(title = "Role"))
    )
    col_split_h_sel <- factor(annot_rows_sel$Pathway_group,
                               levels = pathway_order[pathway_order %in% pathways_sel])
    row_split_h_sel <- factor(
      ifelse(grepl("_SKNAS", colnames(mat_sel)), "SK-N-AS", "M-07E"),
      levels = c("SK-N-AS", "M-07E")
    )
    ht_sel <- Heatmap(
      mat_sel_t,
      name                        = "Log2(Intensity)",
      col                         = col_fun,
      na_col                      = "grey70",
      cluster_rows                = FALSE,
      row_split                   = row_split_h_sel,
      row_gap                     = unit(4, "mm"),
      row_title_rot               = 0,
      row_title_gp                = gpar(fontsize = 11, fontface = "bold"),
      row_title_side              = "left",
      show_row_names              = FALSE,
      cluster_columns             = TRUE,
      clustering_method_columns   = "ward.D2",
      clustering_distance_columns = function(m) { m_imp <- m; m_imp[is.na(m_imp)] <- 0; dist(m_imp) },
      cluster_column_slices       = FALSE,
      column_split                = col_split_h_sel,
      column_gap                  = unit(2, "mm"),
      column_title_rot            = 0,
      column_title_gp             = gpar(fontsize = 10, fontface = "bold"),
      column_title_side           = "top",
      show_column_names           = TRUE,
      column_names_gp             = gpar(fontsize = gene_fs_sel),
      column_names_rot            = 90,
      left_annotation             = ha_row_lab_sel,
      top_annotation              = ha_col_role_sel,
      border                      = TRUE,
      show_heatmap_legend         = show_legends
    )
    pdf_w_sel <- max(14, ncol(mat_sel_t) * 0.09 + 4)
    pdf_h_sel <- max(4,  nrow(mat_sel_t) * row_height_factor + 2)
    pdf(file.path(out_dir, paste0(out_prefix, ".pdf")), width = pdf_w_sel, height = pdf_h_sel)
    if (show_legends) {
      draw(ht_sel, merge_legend = TRUE,
           legend_labels_gp = gpar(fontsize = 10),
           legend_title_gp  = gpar(fontsize = 11, fontface = "bold"),
           heatmap_legend_side    = "right",
           annotation_legend_side = "right")
    } else {
      draw(ht_sel, merge_legend = FALSE)
    }
    dev.off()
    png(file.path(out_dir, paste0(out_prefix, ".png")),
        width = pdf_w_sel * 150, height = pdf_h_sel * 150, res = 150, bg = "white")
    if (show_legends) {
      draw(ht_sel, merge_legend = TRUE,
           legend_labels_gp = gpar(fontsize = 10),
           legend_title_gp  = gpar(fontsize = 11, fontface = "bold"),
           heatmap_legend_side    = "right",
           annotation_legend_side = "right")
    } else {
      draw(ht_sel, merge_legend = FALSE)
    }
    dev.off()
    cat("  -> Exporté :", out_prefix, "\n")
  }

  annot_for_partial <- annot[match(rownames(mat_combo_ord), annot$Gene), ]


  make_partial_heatmap(
    mat_input    = mat_combo_ord,
    annot_input  = annot_for_partial,
    pathways_sel = pathway_group_A,
    titre        = "SK-N-AS + M-07E — Group A",
    out_prefix   = "Heatmap_CAPs_SKNAS_M07E_GroupA_smallrows",
    out_dir      = out_dir,
    show_legends = TRUE,
    row_height_factor = 0.3
  )

  make_partial_heatmap(
    mat_input    = mat_combo_ord,
    annot_input  = annot_for_partial,
    pathways_sel = pathway_group_B,
    titre        = "SK-N-AS + M-07E — Group B",
    out_prefix   = "Heatmap_CAPs_SKNAS_M07E_GroupB_smallrows",
    out_dir      = out_dir,
    show_legends = FALSE,
    row_height_factor = 0.3
  )

} else {
  cat("  Données manquantes pour SK-N-AS ou M-07E\n")
}


# Heatmaps 6 lignées : C1R, JY, MNNG, IMR32, MEB-MED-8A, D341 (GroupA et GroupB)

celltypes_6 <- c("C1R", "JY", "MNNG", "IMR32", "MEB-MED-8A", "D341")

mat_6_list <- list()
for (ct in celltypes_6) {
  m <- load_celltype_data(ct, meta, annot)
  if (!is.null(m)) {
    colnames(m) <- paste0(colnames(m), "_", ct)
    mat_6_list[[ct]] <- m
  }
}

if (length(mat_6_list) > 0) {

  all_caps_ref <- annot$Gene

  align_to_ref <- function(m, ref_genes) {
    idx <- match(ref_genes, rownames(m))
    out <- m[idx, , drop = FALSE]
    rownames(out) <- ref_genes
    out
  }

  mat_6 <- do.call(cbind, lapply(celltypes_6, function(ct) {
    expected_cols <- paste0(lab_order, "_", ct)
    if (!ct %in% names(mat_6_list)) {
      return(matrix(NA_real_, nrow = length(all_caps_ref), ncol = length(lab_order),
                    dimnames = list(all_caps_ref, expected_cols)))
    }
    m <- mat_6_list[[ct]]
    m_aligned <- align_to_ref(m, all_caps_ref)
    missing <- expected_cols[!expected_cols %in% colnames(m_aligned)]
    if (length(missing) > 0) {
      na_cols <- matrix(NA_real_, nrow = length(all_caps_ref), ncol = length(missing),
                        dimnames = list(all_caps_ref, missing))
      m_aligned <- cbind(m_aligned, na_cols)[, expected_cols, drop = FALSE]
    } else {
      m_aligned <- m_aligned[, expected_cols, drop = FALSE]
    }
    m_aligned
  }))

  cat("  Dimensions matrice 6 lignées :", nrow(mat_6), "x", ncol(mat_6), "\n")

  genes_ordered_6 <- annot$Gene[annot$Gene %in% rownames(mat_6)]
  mat_6_ord       <- mat_6[genes_ordered_6, , drop = FALSE]
  annot_rows_6    <- annot[match(genes_ordered_6, annot$Gene), ]

  mat_6_t      <- t(mat_6_ord)
  col_labs_6   <- gsub("_[^_]+$", "", colnames(mat_6_ord))
  col_ct_6     <- gsub("^[^_]+_", "", colnames(mat_6_ord))
  row_split_6  <- factor(col_ct_6, levels = celltypes_6)
  role_vals_6  <- annot_rows_6$Role
  role_vals_6[!role_vals_6 %in% c("ONC","TSG","Both")] <- "?"

  # Fonction heatmap partielle pour les 6 lignées
  make_partial_heatmap_6 <- function(pathways_sel, out_prefix, show_legends = TRUE,
                                      row_height_factor = 0.3) {

    annot_sel  <- annot_rows_6[annot_rows_6$Pathway_group %in% pathways_sel, ]
    genes_sel  <- annot_sel$Gene
    if (length(genes_sel) == 0) { cat("  Aucun gène\n"); return(invisible(NULL)) }

    mat_sel    <- mat_6_t[, genes_sel, drop = FALSE]

    # Retirer gènes jamais détectés (colonne entièrement NA)
    detected   <- colSums(!is.na(mat_sel)) > 0
    mat_sel    <- mat_sel[, detected, drop = FALSE]
    annot_sel  <- annot_sel[detected, ]
    genes_sel  <- annot_sel$Gene
    cat("  ", out_prefix, ":", ncol(mat_sel), "gènes détectés x", nrow(mat_sel), "lignes\n")

    role_sel   <- annot_sel$Role
    role_sel[!role_sel %in% c("ONC","TSG","Both")] <- "?"

    gene_fs    <- ifelse(ncol(mat_sel) > 150, 6, ifelse(ncol(mat_sel) > 80, 7, 8))

    ha_row_lab <- rowAnnotation(
      Lab = col_labs_6,
      col = list(Lab = lab_colors),
      show_annotation_name = FALSE,
      width = unit(3, "mm"),
      annotation_legend_param = list(Lab = list(title = "Laboratory"))
    )

    ha_col_role <- HeatmapAnnotation(
      Role = role_sel,
      col  = list(Role = role_colors),
      show_annotation_name  = FALSE,
      annotation_height     = unit(3, "mm"),
      annotation_legend_param = list(Role = list(title = "Role"))
    )

    col_split_sel <- factor(annot_sel$Pathway_group,
                             levels = pathway_order[pathway_order %in% pathways_sel])

    ht <- Heatmap(
      mat_sel,
      name                        = "Log2(Intensity)",
      col                         = col_fun,
      na_col                      = "grey70",
      cluster_rows                = FALSE,
      row_split                   = row_split_6,
      row_gap                     = unit(4, "mm"),
      row_title_rot               = 0,
      row_title_gp                = gpar(fontsize = 11, fontface = "bold"),
      row_title_side              = "left",
      show_row_names              = FALSE,
      cluster_columns             = TRUE,
      clustering_method_columns   = "ward.D2",
      clustering_distance_columns = function(m) { m_imp <- m; m_imp[is.na(m_imp)] <- 0; dist(m_imp) },
      cluster_column_slices       = FALSE,
      column_split                = col_split_sel,
      column_gap                  = unit(2, "mm"),
      column_title_rot            = 0,
      column_title_gp             = gpar(fontsize = 10, fontface = "bold"),
      column_title_side           = "top",
      show_column_names           = TRUE,
      column_names_gp             = gpar(fontsize = gene_fs),
      column_names_rot            = 90,
      left_annotation             = ha_row_lab,
      top_annotation              = ha_col_role,
      border                      = TRUE,
      show_heatmap_legend         = show_legends
    )

    pdf_w <- max(14, ncol(mat_sel) * 0.09 + 4)
    pdf_h <- max(4,  nrow(mat_sel) * row_height_factor + 2)

    pdf(file.path(out_dir, paste0(out_prefix, ".pdf")), width = pdf_w, height = pdf_h)
    if (show_legends) {
      draw(ht, merge_legend = TRUE,
           legend_labels_gp       = gpar(fontsize = 10),
           legend_title_gp        = gpar(fontsize = 11, fontface = "bold"),
           heatmap_legend_side    = "right",
           annotation_legend_side = "right")
    } else {
      draw(ht, merge_legend = FALSE)
    }
    dev.off()

    png(file.path(out_dir, paste0(out_prefix, ".png")),
        width = pdf_w * 150, height = pdf_h * 150, res = 150, bg = "white")
    if (show_legends) {
      draw(ht, merge_legend = TRUE,
           legend_labels_gp       = gpar(fontsize = 10),
           legend_title_gp        = gpar(fontsize = 11, fontface = "bold"),
           heatmap_legend_side    = "right",
           annotation_legend_side = "right")
    } else {
      draw(ht, merge_legend = FALSE)
    }
    dev.off()
    cat("  -> Exporté :", out_prefix, "\n")
  }

  make_partial_heatmap_6(
    pathways_sel = pathway_group_A,
    out_prefix   = "Heatmap_CAPs_6celltypes_GroupA",
    show_legends = TRUE,
    row_height_factor = 0.3
  )

  make_partial_heatmap_6(
    pathways_sel = pathway_group_B,
    out_prefix   = "Heatmap_CAPs_6celltypes_GroupB",
    show_legends = FALSE,
    row_height_factor = 0.3
  )

} else {
  cat("  Aucune donnée disponible pour les 6 lignées\n")
}

cat("\n=== DONE v5 ===\n")

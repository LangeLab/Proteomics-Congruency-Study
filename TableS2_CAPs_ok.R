##### RD198_ACCESS - Export table CAPs quantification - F.Roux-Dalvai ####
# Export 344 CAPs; toutes annotations; toutes valeurs log2
# Toutes les protéines × tous les réplicats (4 labs × 8 lignées × 3 réplicats = 96 colonnes)
# Si non-detctée, valeur manquante = NA

library(data.table)
library(dplyr)


# Chemins

data_dir   <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/0.Reports_AllSamples"
caps_file  <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/CAPs_Vf.csv"
annot_file <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/CAPs_complete_annotation_Vf.csv"
output_dir <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/FINAL"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)


# Charger liste CAPs + annotations

caps_raw  <- readLines(caps_file, warn = FALSE)
caps_raw  <- gsub("\r", "", caps_raw)
caps_list <- trimws(caps_raw[nchar(trimws(caps_raw)) > 0])
caps_list <- caps_list[!grepl("^pediatric|^cancer", caps_list, ignore.case = TRUE)]
caps_list <- unique(caps_list)
cat("Nb gènes CAPs :", length(caps_list), "\n")

annot <- read.csv(annot_file, sep = ";", stringsAsFactors = FALSE)
colnames(annot) <- c("Gene", "Role", "Main_category", "Pathway")
annot <- annot[annot$Gene %in% caps_list, ]
cat("Nb gènes annotés :", nrow(annot), "\n")

# Infos

lab_order        <- c("BC", "QC", "SK", "SJ")
celltypes_noA673 <- c("C1R", "JY", "M07E", "IMR32", "SK-N-AS", "D341", "MEB-MED-8A", "MNNG")
celltype_order   <- c("M07E", "C1R", "JY", "MNNG", "SK-N-AS", "IMR32", "MEB-MED-8A", "D341")

# Read tsv - Extract Log2

all_files <- list.files(data_dir, pattern = "\\.tsv$", full.names = TRUE)
meta <- data.frame(
  file     = all_files,
  lab      = toupper(gsub("^(BC|QC|SK|SJ)_.*", "\\1", basename(all_files))),
  celltype = gsub("^(BC|QC|SK|SJ)_([^_]+)_.*", "\\2", basename(all_files)),
  stringsAsFactors = FALSE
)
meta <- meta[meta$celltype %in% celltypes_noA673, ]
cat("Fichiers retenus :", nrow(meta), "\n")

mat_list <- list()

for (i in seq_len(nrow(meta))) {
  lab <- meta$lab[i]
  ct  <- meta$celltype[i]

  dat      <- fread(meta$file[i], sep = "\t", showProgress = FALSE)
  qty_cols <- grep("PG\\.Quantity$", colnames(dat), value = TRUE)
  if (length(qty_cols) == 0) next

  sub <- as.data.frame(dat[, c("PG.Genes", qty_cols), with = FALSE])
  sub <- sub[!is.na(sub$PG.Genes) & nchar(trimws(sub$PG.Genes)) > 0, ]

  sub[qty_cols] <- lapply(sub[qty_cols], function(x)
    suppressWarnings(as.numeric(gsub(",", ".", x))))

  # Nommer les colonnes
  new_cols <- paste0(lab, "_", ct, "_rep", seq_along(qty_cols))
  colnames(sub)[colnames(sub) %in% qty_cols] <- new_cols

  # Élimine redondance
  sub <- sub %>%
    group_by(PG.Genes) %>%
    summarise(across(all_of(new_cols),
                     ~ ifelse(all(is.na(.)), NA_real_, max(., na.rm = TRUE))),
              .groups = "drop") %>%
    as.data.frame()

  # Filtrer sur les CAPs
  caps_match <- sapply(strsplit(sub$PG.Genes, ";"), function(g)
    any(trimws(g) %in% caps_list))
  sub <- sub[caps_match, ]

  # Remplacer PG.Genes par le nom canonique du CAP
  sub$Gene <- sapply(strsplit(sub$PG.Genes, ";"), function(g) {
    m <- trimws(g)[trimws(g) %in% caps_list]
    if (length(m) == 0) return(NA_character_)
    m[1]
  })
  sub <- sub[!is.na(sub$Gene), ]
  sub$PG.Genes <- NULL

  # Log2
  sub[new_cols] <- lapply(sub[new_cols], function(x) {
    x[x <= 0] <- NA
    log2(x)
  })

  mat_list[[paste0(lab, "_", ct)]] <- sub
  cat("  Chargé :", lab, ct, "—", nrow(sub), "CAPs\n")
}


# Fusion par Gene (outer join)

cat("\nFusion...\n")
result <- Reduce(function(a, b) full_join(a, b, by = "Gene"), mat_list)
cat("Dimensions après fusion :", nrow(result), "gènes x", ncol(result) - 1, "colonnes\n")

# Ordonner les colonnes 

col_order <- c("Gene",
               unlist(lapply(lab_order, function(lb) {
                 unlist(lapply(celltype_order, function(ct) {
                   paste0(lb, "_", ct, "_rep", 1:3)
                 }))
               })))
col_order <- col_order[col_order %in% colnames(result)]
result    <- result[, col_order]

# Ajoute annotations

result <- left_join(annot, result, by = "Gene")

# Gènes CAPs non détectés dans aucun réplicat

n_detected <- sum(rowSums(!is.na(result[, 5:ncol(result)])) > 0)
cat("CAPs avec ≥1 valeur détectée :", n_detected, "/", nrow(result), "\n")


# Export

write.csv(result,
          file.path(output_dir, "SuppData_CAPs_Log2_Quantification.csv"),
          row.names = FALSE, na = "NA")

cat("\n=== DONE ===\n")
cat("Lignes (gènes) :", nrow(result), "\n")
cat("Colonnes totales :", ncol(result), "\n")
cat("Output :", file.path(output_dir, "SuppData_CAPs_Log2_Quantification.csv"), "\n")

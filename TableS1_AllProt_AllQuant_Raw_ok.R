##### RD198_ACCESS - Export table Quant All Prot All Rep - F.Roux-Dalvai ####
# Export des données de quantification brutes (PG.Quantity output Spectronaut)
# Toutes les protéines × tous les réplicats (4 labs × 8 lignées × 3 réplicats = 96 colonnes)
# Valeurs manquantes = NA

library(tidyverse)
library(data.table)

# Chemins

folder_path <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/0.Reports_AllSamples"
output_dir  <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/FINAL"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Infos

celltypes_noA673 <- c("C1R", "JY", "M07E", "IMR32", "SK-N-AS",
                       "D341", "MEB-MED-8A", "MNNG")

# Extraction colonnes PG.Quantity

file_list <- list.files(path = folder_path, pattern = "\\.tsv$", full.names = TRUE)
cat("Fichiers trouvés :", length(file_list), "\n")

mat_list <- list()

for (file_path in file_list) {
  parts       <- str_split(basename(file_path), "_", simplify = TRUE)
  lab         <- parts[1]
  sample_type <- parts[2]

  # Exclure A673
  if (sample_type == "A673") next
  if (!sample_type %in% celltypes_noA673) next

  df <- read_tsv(file_path, na = c("NA", "NaN", ""), show_col_types = FALSE)
  colnames(df) <- str_replace_all(colnames(df), ",", ".")

  # Colonnes de quantification (3 réplicats)
  qty_cols <- colnames(df)[str_detect(colnames(df), "\\.PG\\.Quantity$")]
  if (length(qty_cols) < 3) {
    cat("  ATTENTION : moins de 3 colonnes PG.Quantity pour", lab, sample_type, "\n")
    next
  }
  qty_cols <- qty_cols[1:3]

  # Renommer colonnes : LAB_CELLTYPE_rep1/2/3
  new_names <- paste0(lab, "_", sample_type, "_rep", 1:3)

  sub <- df %>%
    select(PG.Genes, all_of(qty_cols)) %>%
    rename_with(~ new_names, all_of(qty_cols))

  # Éliminer redondance
  sub <- sub %>%
    group_by(PG.Genes) %>%
    summarise(across(all_of(new_names),
                     ~ ifelse(all(is.na(.)), NA_real_, max(., na.rm = TRUE))),
              .groups = "drop") %>%
    as.data.frame()

  mat_list[[paste0(lab, "_", sample_type)]] <- sub
  cat("  Chargé :", lab, sample_type, "—", nrow(sub), "protéines,",
      sum(is.na(sub[, new_names])), "NA\n")
}

cat("\nFichiers chargés :", length(mat_list), "\n")


# Fusion par PG.Genes 

cat("Fusion des matrices...\n")

mat_merged <- mat_list[[1]]
for (i in seq_along(mat_list)[-1]) {
  mat_merged <- full_join(mat_merged, mat_list[[i]], by = "PG.Genes")
}

cat("Dimensions finales :", nrow(mat_merged), "protéines ×",
    ncol(mat_merged) - 1, "colonnes de quantification\n")
cat("NA totaux :", sum(is.na(mat_merged[, -1])), "\n")


# Ordonner les colonnes 

labs     <- c("BC", "QC", "SK", "SJ")
celltypes <- c("M07E", "C1R", "JY", "MNNG", "SK-N-AS", "IMR32", "MEB-MED-8A", "D341")

col_order <- c("PG.Genes",
               unlist(lapply(labs, function(lb) {
                 unlist(lapply(celltypes, function(ct) {
                   paste0(lb, "_", ct, "_rep", 1:3)
                 }))
               })))

col_order <- col_order[col_order %in% colnames(mat_merged)]
mat_merged <- mat_merged[, col_order]

cat("Colonnes présentes :", ncol(mat_merged) - 1, "/ 96\n")


# Export

write.csv(mat_merged,
          file.path(output_dir, "Quantification_AllProteins_AllReplicates.csv"),
          row.names = FALSE, na = "NA")

cat("\n=== DONE ===\n")
cat("Protéines :", nrow(mat_merged), "\n")
cat("Colonnes quantification :", ncol(mat_merged) - 1, "\n")
cat("Output :", output_dir, "\n")

##### RD198_ACCESS - Completeness-AllCelletypes - F.Roux-Dalvai ####
# Reproductibilité inter-réplicats — Boxplot Total par Lab


library(ggplot2)
library(tidyverse)
library(dplyr)

## Extraction des données 


folder_path <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/0.Reports_AllSamples"
output_dir <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/FINAL"

tsv_files <- list.files(path = folder_path, pattern = "\\.tsv$", full.names = TRUE)

# Exclure A673
tsv_files <- tsv_files[!grepl("_A673_", basename(tsv_files), ignore.case = TRUE)]
cat("Fichiers retenus (sans A673) :", length(tsv_files), "\n")

extract_info <- function(file_name) {
  m <- regmatches(file_name, regexec("^([A-Z]{2})_([^_]+)_", file_name))[[1]]
  list(Lab = m[2], Exp = m[3])
}

generate_venn_row <- function(file_path) {
  info <- extract_info(basename(file_path))
  df   <- read_tsv(file_path, na = c("NA", "NaN", "", "0"), show_col_types = FALSE)
  qty_cols <- grep("PG\\.Quantity$", colnames(df), value = TRUE)
  if (length(qty_cols) < 3) return(NULL)
  pres <- data.frame(
    Rep1 = !is.na(df[[qty_cols[1]]]) & df[[qty_cols[1]]] != 0,
    Rep2 = !is.na(df[[qty_cols[2]]]) & df[[qty_cols[2]]] != 0,
    Rep3 = !is.na(df[[qty_cols[3]]]) & df[[qty_cols[3]]] != 0
  )
  data.frame(
    Lab  = info$Lab,
    Exp  = info$Exp,
    R1   = sum( pres$Rep1 & !pres$Rep2 & !pres$Rep3),
    R2   = sum(!pres$Rep1 &  pres$Rep2 & !pres$Rep3),
    R3   = sum(!pres$Rep1 & !pres$Rep2 &  pres$Rep3),
    R12  = sum( pres$Rep1 &  pres$Rep2 & !pres$Rep3),
    R13  = sum( pres$Rep1 & !pres$Rep2 &  pres$Rep3),
    R23  = sum(!pres$Rep1 &  pres$Rep2 &  pres$Rep3),
    R123 = sum( pres$Rep1 &  pres$Rep2 &  pres$Rep3),
    stringsAsFactors = FALSE
  )
}

df <- map_dfr(tsv_files, ~ tryCatch(generate_venn_row(.x),
              error = function(e) { message("Ignoré : ", .x); NULL }))

df$Lab    <- toupper(trimws(df$Lab))
df$Total  <- rowSums(df[, c("R1","R2","R3","R12","R13","R23","R123")])
df$Pct123 <- df$R123 / df$Total * 100

cat("Lignes extraites :", nrow(df), "\n")


# Couleurs et ordre des labs

lab_colors <- c(BC="#009E73", QC="#0072B2", SK="#CC79A7", SJ="#E69F00")
lab_order  <- c("BC","QC","SK","SJ")
df$Lab     <- factor(df$Lab, levels=lab_order)


## FIGURE Boxplot 

# Médiane par lab
library(dplyr)
stats_lab <- df %>%
  group_by(Lab) %>%
  summarise(
    med   = median(Pct123),
    n     = n(),
    .groups = "drop"
  )

fig_main <- ggplot(df, aes(x=Lab, y=Pct123, fill=Lab, color=Lab)) +

  # Boxplot
  geom_boxplot(
    aes(fill=Lab),
    color     = "grey30",
    width     = 0.5,
    outlier.shape = NA,
    alpha     = 0.4,
    linewidth = 0.6
  ) +

  # Points individuels 
  geom_jitter(
    aes(color=Lab),
    width  = 0.12,
    size   = 2,
    alpha  = 0.85,
    shape  = 16
  ) +

  # Médiane au-dessus 
  geom_text(
    data        = stats_lab,
    aes(x = Lab, y = 101.2, label = sprintf("%.1f%%", med)),
    inherit.aes = FALSE,
    size        = 3.5,
    fontface    = "bold",
    color       = "grey20"
  ) +

  # Ligne à 95%
  geom_hline(yintercept=95, linetype="dashed",
             color="grey50", linewidth=0.5) +
  annotate("text", x=0.5, y=95.8, label="95%",
           hjust=0, size=3.2, color="grey50") +

  scale_fill_manual(values=lab_colors)  +
  scale_color_manual(values=lab_colors) +

  scale_y_continuous(
    limits = c(80, 103),
    breaks = c(80, 85, 90, 95, 100),
    expand = c(0, 0)
  ) +

  labs(
    x     = "Laboratory",
    y     = "Proteins identified in all 3 replicates (%)",
    title = NULL
  ) +

  theme_classic(base_size = 12) +
  theme(
    legend.position    = "none",
    axis.text          = element_text(size = 11, color = "grey20"),
    axis.title         = element_text(size = 12, color = "grey20"),
    axis.line          = element_line(color = "grey40", linewidth = 0.6),
    axis.ticks         = element_line(color = "grey40", linewidth = 0.6),
    panel.grid.major.y = element_line(color = "grey92", linewidth = 0.4),
    panel.grid.minor   = element_blank()
  )

ggsave(file.path(output_dir, "Fig_Main_Reproducibility_Boxplot_noA673.pdf"),
       plot=fig_main, width=4, height=3, device=cairo_pdf)
ggsave(file.path(output_dir, "Fig_Main_Reproducibility_Boxplot_noA673.png"),
       plot=fig_main, width=4, height=3, dpi=300, bg="white")
message("Figure principale exportée")

message("\nDone. Fichiers dans : ", output_dir)

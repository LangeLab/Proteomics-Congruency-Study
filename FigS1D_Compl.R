##### RD198_ACCESS - Completeness each cell line - F.Roux-Dalvai ####
# Heatmap horizontale
# Lab (Y) × Lignée cellulaire (X) — % protéines dans les 3 réplicats


library(tidyverse)
library(ggplot2)
library(dplyr)

# chemins

folder_path <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/0.Reports_AllSamples"
output_dir <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/FINAL"

tsv_files <- list.files(path = folder_path, pattern = "\\.tsv$", full.names = TRUE)

# Exclure A673
tsv_files <- tsv_files[!grepl("_A673_", basename(tsv_files), ignore.case = TRUE)]
cat("Fichiers retenus (sans A673) :", length(tsv_files), "\n")

# Extract data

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


# Ordre des labs et des lignées

lab_order  <- c("BC","QC","SK","SJ")
df$Lab     <- factor(df$Lab, levels=lab_order)

celltype_order <- c("M07E", "C1R", "JY", "MNNG", "SK-N-AS", "IMR32", "MEB-MED-8A", "D341")
df$Exp_f <- factor(df$Exp, levels=celltype_order)

lab_order_y <- rev(c("BC","QC","SK","SJ"))
df$Lab <- factor(df$Lab, levels=lab_order_y)

## Figure

fig_supp <- ggplot(df, aes(x=Exp_f, y=Lab, fill=Pct123)) +

  geom_tile(color="white", linewidth=0.6) +

  geom_text(
    aes(label=paste0(round(Pct123, 1), "%")),
    color    = "white",
    size     = 2.5,
    fontface = "bold"
  ) +

  scale_fill_gradientn(
    colours = c("white","#d0eeff","#5ab4e5","#1a6fa8","#0a2f5e"),
    values  = c(0, 0.3, 0.6, 0.85, 1),
    limits  = c(0, 100),
    name    = "Proteins in\nall 3 replicates (%)"
  ) +

  scale_x_discrete(position="bottom") +

  labs(
    x     = NULL,
    y     = "Laboratory",
    title = "Inter-replicate reproducibility"
  ) +

  theme_minimal(base_size=8) +
  theme(
    plot.title      = element_text(size=9, face="bold",
                                   hjust=0.5, margin=margin(b=8)),
    axis.text.x     = element_text(size=7, color="grey20",
                                   angle=45, hjust=1),
    axis.text.y     = element_text(size=7, face="bold", color="grey20"),
    axis.title.y    = element_text(size=8, color="grey20"),
    panel.grid      = element_blank(),
    legend.position = "right",
    legend.title    = element_text(size=7),
    legend.text     = element_text(size=6),
    legend.key.size = unit(0.35, "cm"),
    plot.margin     = margin(8, 10, 8, 8)
  )

n_exp <- length(unique(df$Exp))
fig_w <- 1.5 + n_exp * 0.45

# Export

ggsave(file.path(output_dir, "Fig_Supp_Reproducibility_Heatmap_horizontal.pdf"),
       plot=fig_supp, width=fig_w, height=2.75,
       device=cairo_pdf)
ggsave(file.path(output_dir, "Fig_Supp_Reproducibility_Heatmap_horizontal.png"),
       plot=fig_supp, width=fig_w, height=2.75,
       dpi=300, bg="white")
message("Figure heatmap horizontale exportée")

message("\nDone. Fichiers dans : ", output_dir)
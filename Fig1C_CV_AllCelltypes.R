##### RD198_ACCESS - CV-AllCelletypes - F.Roux-Dalvai ####
# Violin plot CV — toutes lignées, par lab
# Filtre : PG.Completeness == 100 (prot dans les 3 réplicats)

library(tidyverse)

#Chemin Data

folder_path <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/0.Reports_AllSamples"
output_dir  <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/FINAL"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)


# Couleurs

lab_colors <- c(BC = "#009E73", QC = "#0072B2", SK = "#CC79A7", SJ = "#E69F00")
lab_levels <- c("BC", "QC", "SK", "SJ")

# Exclure A673
exclude_types <- c("A673")


## Extraction des CV 

file_list <- list.files(path = folder_path, pattern = "\\.tsv$", full.names = TRUE)
cat("Fichiers trouvés :", length(file_list), "\n")

extract_cv_data <- function(file_path) {
  df <- read_tsv(file_path, na = c("NA", "NaN", "", "0"), show_col_types = FALSE)
  colnames(df) <- str_replace_all(colnames(df), ",", ".")
  parts <- str_split(basename(file_path), "_", simplify = TRUE)
  if (ncol(parts) < 4 || !"PG.CV" %in% colnames(df)) return(NULL)
  lab  <- parts[1]
  type <- parts[2]
  df %>%
    mutate(PG.CV = as.numeric(str_replace(PG.CV, ",", ".")) * 100) %>%
    filter(PG.Completeness == 100) %>%
    mutate(Lab = lab, Type = type) %>%
    dplyr::select(PG.CV, Lab, Type)
}

cv_data <- map_dfr(file_list, extract_cv_data)



#Filtrer A673 et agréger les lignées

cv_all <- cv_data %>%
  filter(!Type %in% exclude_types) %>%
  mutate(Lab = factor(Lab, levels = lab_levels))

cat("Lignes après exclusion A673 :", nrow(cv_all), "\n")
cat("Lignées incluses :", paste(unique(cv_all$Type), collapse = ", "), "\n")

# Médianes 
median_df <- cv_all %>%
  group_by(Lab) %>%
  summarise(
    Median = median(PG.CV, na.rm = TRUE),
    .groups = "drop"
  )

cat("\nMédianes CV par lab :\n")
print(median_df)


# Figure violin 

p <- ggplot(cv_all, aes(x = Lab, y = PG.CV, fill = Lab)) +

  geom_violin(
    trim    = FALSE,
    scale   = "width",
    color   = NA,
    alpha   = 0.8,
    width   = 0.85
  ) +

  geom_boxplot(
    width         = 0.12,
    fill          = "white",
    outlier.shape = NA,
    linewidth     = 0.6
  ) +

  # Ligne à 20%
  geom_hline(yintercept = 20, linetype = "dashed",
             color = "grey50", linewidth = 0.5) +
  annotate("text", x = 0.5, y = 21.5, label = "20%",
           hjust = 0, size = 3.2, color = "grey50") +

  # Médiane au-dessus
  geom_text(
    data        = median_df,
    aes(x = Lab, y = 127, label = sprintf("%.1f%%", Median)),
    inherit.aes = FALSE,
    size        = 3.5,
    fontface    = "bold",
    color       = "grey20"
  ) +

  scale_fill_manual(values = lab_colors) +
  scale_y_continuous(
    limits = c(0, 135),
    breaks = c(0, 20, 25, 50, 75, 100)
  ) +
  labs(
    x    = NULL,
    y    = "CV (%)",
    fill = "Laboratory"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position    = "none",
    axis.text.x        = element_text(size = 11, colour = "black"),
    axis.text.y        = element_text(size = 11, colour = "grey20"),
    axis.title.y       = element_text(size = 12, colour = "grey20"),
    axis.line          = element_line(color = "grey40", linewidth = 0.6),
    axis.ticks         = element_line(color = "grey40", linewidth = 0.6),
    panel.background   = element_rect(fill = "white", color = NA),
    plot.background    = element_rect(fill = "white", color = NA),
    panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3),
    panel.grid.minor   = element_blank()
  )


##Export

ggsave(
  file.path(output_dir, "CV_Violin_AllCelltypes.pdf"),
  plot = p, width = 4, height = 3, device = cairo_pdf
)
ggsave(
  file.path(output_dir, "CV_Violin_AllCelltypes.png"),
  plot = p, width = 4, height = 3, dpi = 300, bg = "white"
)

cat("\n=== DONE ===\n")
cat("Output :", output_dir, "\n")

##### RD198_ACCESS - CV each cell line - F.Roux-Dalvai ####
# Violin plot CV for each cell line

library(tidyverse)

#chemins

folder_path <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/0.Reports_AllSamples"
output_dir  <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/FINAL"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Couleurs et infos

lab_colors     <- c(BC = "#009E73", QC = "#0072B2", SK = "#CC79A7", SJ = "#E69F00")
lab_levels     <- c("BC", "QC", "SK", "SJ")
celltype_order <- c("M07E", "C1R", "JY", "MNNG", "SK-N-AS", "IMR32", "MEB-MED-8A", "D341")

# Extract CV

file_list <- list.files(path = folder_path, pattern = "\\.tsv$", full.names = TRUE)
cat("Fichiers trouvés :", length(file_list), "\n")

extract_cv_data <- function(file_path) {
  df <- read_tsv(file_path, na = c("NA", "NaN", "", "0"), show_col_types = FALSE)
  colnames(df) <- str_replace_all(colnames(df), ",", ".")
  parts <- str_split(basename(file_path), "_", simplify = TRUE)
  if (ncol(parts) < 4 || !"PG.CV" %in% colnames(df)) return(NULL)
  lab         <- parts[1]
  sample_type <- parts[2]
  df %>%
    mutate(PG.CV = as.numeric(str_replace(PG.CV, ",", ".")) * 100) %>%
    filter(PG.Completeness == 100) %>%
    mutate(Lab = lab, Type = sample_type) %>%
    dplyr::select(PG.CV, Lab, Type)
}

cv_data <- map_dfr(file_list, extract_cv_data)
cat("Lignes extraites :", nrow(cv_data), "\n")


# Filtrer A673 et ordonner 

cv_data <- cv_data %>%
  filter(Type != "A673") %>%
  mutate(Type = factor(Type, levels = celltype_order))


# Médianes 

median_df <- cv_data %>%
  group_by(Lab, Type) %>%
  summarise(Median = median(PG.CV, na.rm = TRUE), .groups = "drop") %>%
  mutate(y = 112)


# Figure

p <- ggplot(cv_data, aes(x = factor(Lab, levels = lab_levels), y = PG.CV, fill = Lab)) +

  geom_violin(trim = FALSE, scale = "width", color = NA, alpha = 0.7, width = 0.9) +

  geom_boxplot(width = 0.12, fill = "white", outlier.shape = NA, linewidth = 0.2) +

  geom_text(data = median_df,
            aes(x = Lab, y = y, label = sprintf("%.1f%%", Median)),
            inherit.aes = FALSE, size = 1.8, fontface = "bold", color = "grey20",
            family = "Helvetica Neue Condensed Bold") +

  facet_wrap(~ Type, scales = "free_x", nrow = 1) +

  scale_fill_manual(values = lab_colors) +
  coord_cartesian(ylim = c(0, 120)) +

  labs(x = NULL, y = "CV (%)", fill = "Laboratory") +

  theme_classic(base_size = 8) +
  theme(
    axis.text.x        = element_text(size = 6, color = "black"),
    axis.text.y        = element_text(size = 6, color = "grey20"),
    axis.title.y       = element_text(size = 7, color = "grey20"),
    axis.line          = element_line(color = "grey40", linewidth = 0.3),
    axis.ticks         = element_line(color = "grey40", linewidth = 0.3),
    legend.position    = "none",
    strip.text         = element_text(size = 6, face = "bold"),
    strip.background   = element_rect(fill = "grey90", color = NA),
    panel.spacing      = unit(0.5, "lines"),
    panel.background   = element_rect(fill = "white", color = NA),
    plot.background    = element_rect(fill = "white", color = NA),
    panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3),
    panel.grid.minor   = element_blank()
  )


# Export

ggsave(file.path(output_dir, "FigCV_Violin_noA673.pdf"),
       plot = p, width = 8.5, height = 2.75, device = cairo_pdf)
ggsave(file.path(output_dir, "FigCV_Violin_noA673.png"),
       plot = p, width = 8.5, height = 2.75, dpi = 300, bg = "white")

cat("\n=== DONE ===\n")
cat("Output :", output_dir, "\n")

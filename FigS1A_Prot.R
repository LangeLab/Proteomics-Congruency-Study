##### RD198_ACCESS - Prot ID - F.Roux-Dalvai ####

library(tidyverse)


# Chemins

folder_path <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/0.Reports_AllSamples"
output_dir  <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/FINAL"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)


# Couleurs 

lab_colors <- c(BC = "#009E73", QC = "#0072B2", SK = "#CC79A7", SJ = "#E69F00")
lab_levels <- c("BC", "QC", "SK", "SJ")
celltype_order <- c("M07E", "C1R", "JY", "MNNG", "SK-N-AS", "IMR32", "MEB-MED-8A", "D341")


# Extract data

file_list <- list.files(path = folder_path, pattern = "\\.tsv$", full.names = TRUE)
cat("Fichiers trouvés :", length(file_list), "\n")

analyze_file <- function(file_path) {
  df <- read_tsv(file_path, na = c("NA", "NaN", ""), show_col_types = FALSE)
  colnames(df) <- str_replace_all(colnames(df), ",", ".")
  parts       <- str_split(basename(file_path), "_", simplify = TRUE)
  lab         <- parts[1]
  sample_type <- parts[2]
  quantity_cols <- colnames(df)[str_detect(colnames(df), "\\.PG\\.Quantity$")]
  spl_counts <- map_int(quantity_cols[1:3], function(col) {
    sum(!is.na(df[[col]]) & df[[col]] != 0)
  })
  completeness_count <- if ("PG.Completeness" %in% colnames(df)) {
    sum(df$PG.Completeness == 100, na.rm = TRUE)
  } else { NA }
  tibble(Lab = lab, Type = sample_type, TotalRows = nrow(df),
         Spl1 = spl_counts[1], Spl2 = spl_counts[2], Spl3 = spl_counts[3],
         Completeness = completeness_count)
}

data_count <- map_dfr(file_list, analyze_file)


# Filtrer A673 et ordonner cell lines

data_count <- data_count %>%
  filter(Type != "A673") %>%
  mutate(Type = factor(Type, levels = celltype_order))


# Prepare data

bar_df <- data_count %>%
  select(Lab, Type, Total = TotalRows) %>%
  left_join(data_count %>% select(Lab, Type, Completeness), by = c("Lab", "Type"))

long_df <- data_count %>%
  pivot_longer(cols = starts_with("Spl"), names_to = "Replicate", values_to = "Count")


# Figure

p <- ggplot() +

  geom_bar(data = bar_df,
           aes(x = factor(Lab, levels = lab_levels), y = Total,
               fill = factor(Lab, levels = lab_levels)),
           stat = "identity", width = 0.55, alpha = 0.85) +

  geom_text(data = bar_df,
            aes(x = factor(Lab, levels = lab_levels), y = Total, label = Total),
            vjust = -0.4, fontface = "bold", size = 1.8, color = "grey20") +

  geom_point(data = long_df,
             aes(x = factor(Lab, levels = lab_levels), y = Count),
             color = "grey20", size = 0.5,
             position = position_jitter(width = 0)) +

  geom_segment(data = bar_df,
               aes(x    = as.numeric(factor(Lab, levels = lab_levels)) - 0.27,
                   xend = as.numeric(factor(Lab, levels = lab_levels)) + 0.27,
                   y = Completeness, yend = Completeness),
               linetype = "dotted", color = "grey30", linewidth = 0.3) +

  facet_wrap(~ Type, scales = "free_x", nrow = 1) +

  scale_fill_manual(values = lab_colors) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +

  labs(x = NULL, y = "Proteins identified", fill = "Laboratory") +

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

ggsave(file.path(output_dir, "FigProteins_noA673.pdf"),
       plot = p, width = 8.5, height = 2.75, device = cairo_pdf)
ggsave(file.path(output_dir, "FigProteins_noA673.png"),
       plot = p, width = 8.5, height = 2.75, dpi = 300, bg = "white")

cat("\n=== DONE ===\n")
cat("Output :", output_dir, "\n")

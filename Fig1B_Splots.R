##### RD198_ACCESS - Splots - F.Roux-Dalvai ####
# Rank-Intensity plots - normalisation par médiane 
# Points rasterisés via ggrastr 

library(data.table)
library(ggplot2)
if (!requireNamespace("ggrastr", quietly = TRUE))
  install.packages("ggrastr")
library(ggrastr)


# Chemins

data_dir   <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/0.Reports_AllSamples"
output_dir <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/FINAL"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

-
# Couleurs et infos

lab_colors <- c(BC = "#009E73", QC = "#0072B2", SK = "#CC79A7", SJ = "#E69F00")

cancer_types <- c(
  "C1R"        = "B-ALL",
  "JY"         = "EBV-B-cell",
  "M-07E"      = "AML",
  "M07E"       = "AML",
  "IMR32"      = "Neuroblastoma",
  "SK-N-AS"    = "Neuroblastoma",
  "D341"       = "Medulloblastoma",
  "MEB-MED-8A" = "Medulloblastoma",
  "MNNG"       = "Osteosarcoma",
  "A673"       = "Ewing Sarcoma"
)

display_names <- c("M07E" = "M-07E")


# Lire fichiers

all_files <- list.files(data_dir, pattern = "\\.tsv$", full.names = TRUE)

meta <- data.frame(
  file     = all_files,
  lab      = toupper(gsub("^(BC|QC|SK|SJ)_.*", "\\1", basename(all_files))),
  celltype = gsub("^(BC|QC|SK|SJ)_([^_]+)_.*", "\\2", basename(all_files)),
  stringsAsFactors = FALSE
)

dat_list <- list()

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

  sub$mean_int <- rowMeans(sub[, qty_cols, drop = FALSE], na.rm = TRUE)
  sub <- sub[!is.na(sub$mean_int) & sub$mean_int > 0, ]

  dat_list[[paste0(lab, "_", ct)]] <- data.frame(
    lab      = lab,
    celltype = ct,
    mean_int = sub$mean_int,
    stringsAsFactors = FALSE
  )
}

all_dat <- do.call(rbind, dat_list)
rownames(all_dat) <- NULL


# Normalisation par médiane des intensités brutes par lab x lignée
# facteur = médiane(intensité brute) ; intensité normalisée = intensité / facteur
# log10(intensité normalisée) = log10(intensité) - log10(médiane) + log10(médiane globale)

# Médiane globale (tous labs, toutes lignées) comme ancre commune
global_median <- median(all_dat$mean_int, na.rm = TRUE)

all_dat$scaled <- ave(all_dat$mean_int, paste(all_dat$lab, all_dat$celltype),
                      FUN = function(x) {
                        med <- median(x, na.rm = TRUE)
                        log10(x / med * global_median)
                      })

all_dat <- all_dat[order(all_dat$celltype, all_dat$lab, -all_dat$scaled), ]
all_dat$rank <- ave(all_dat$scaled,
                    paste(all_dat$celltype, all_dat$lab),
                    FUN = function(x) rank(-x, ties.method = "first"))


## Figures : un Splot par cell type
# ------------------------------------------------------------
for (ct in unique(all_dat$celltype)) {

  sub         <- all_dat[all_dat$celltype == ct, ]
  ct_display  <- ifelse(ct %in% names(display_names), display_names[ct], ct)
  cancer_type <- cancer_types[ct]
  if (is.na(cancer_type)) cancer_type <- ""

  p <- ggplot(sub, aes(x = rank, y = scaled, color = lab)) +
    geom_point_rast(size = 0.5, alpha = 0.6, shape = 16, raster.dpi = 300) +
    scale_color_manual(values = lab_colors, name = "Laboratory") +
    scale_y_continuous(limits = c(0, 7), breaks = 0:7) +
    scale_x_continuous(limits = c(0, 10000)) +
    labs(
      title = paste0(ct_display, "\n(", cancer_type, ")"),
      x     = "Rank",
      y     = expression(Normalized~Log[10](Intensity))
    ) +
    theme_classic(base_size = 10) +
    theme(
      plot.title      = element_text(hjust = 0.5, face = "bold", size = 11),
      legend.position = "none",
      axis.text       = element_text(size = 9),
      axis.title      = element_text(size = 10)
    )

  # PNG 
  ggsave(file.path(output_dir, paste0("RankIntensity_medNorm_", ct_display, ".png")),
         plot = p, width = 3.5, height = 3, dpi = 300, bg = "white")

  # PDF avec points rasterisés à 72 dpi + textes vectoriels
  ggsave(file.path(output_dir, paste0("RankIntensity_medNorm_", ct_display, ".pdf")),
         plot = p, width = 3.5, height = 3)

  message("Exporté : RankIntensity_medNorm_", ct_display)
}

message("\nDone. Fichiers dans : ", output_dir)

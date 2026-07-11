##### RD198_ACCESS - UpSet plots - F.Roux-Dalvai ####
# Upset Plots — All prot + CAPs — 4 labs

library(data.table)
library(dplyr)
library(ComplexUpset)
library(ggplot2)
library(patchwork)


#Chemins

data_dir      <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/0.Reports_AllSamples"
caps_file     <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/CAPs_VF.csv"
out_upset_all <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/FINAL"
out_upset_cap <- "/Volumes/tn02_proteomique_prive/resultats/RD/RD198_ACCESS_CongruencyStudy/AllPlatforms/Results_R/AllSamples_May2026/FINAL"

for (d in c(out_upset_all, out_upset_cap))
  dir.create(d, showWarnings = FALSE, recursive = TRUE)

#Charger la liste CAPs

caps_raw  <- readLines(caps_file, warn = FALSE)
caps_raw  <- gsub("\r", "", caps_raw)
caps_list <- trimws(caps_raw[nchar(trimws(caps_raw)) > 0])
caps_list <- caps_list[!grepl("^pediatric|^cancer", caps_list, ignore.case = TRUE)]
caps_list <- unique(caps_list)
cat("Nb gènes CAPs :", length(caps_list), "\n")


# Couleurs et infos

all_files <- list.files(data_dir, pattern = "\\.tsv$", full.names = TRUE)
cat("Fichiers trouvés :", length(all_files), "\n")

meta <- data.frame(
  file     = all_files,
  lab      = toupper(gsub("^(BC|QC|SK|SJ)_.*", "\\1", basename(all_files))),
  celltype = gsub("^(BC|QC|SK|SJ)_([^_]+)_.*", "\\2", basename(all_files)),
  stringsAsFactors = FALSE
)


lab_colors <- c(BC = "#009E73", QC = "#0072B2", SK = "#CC79A7", SJ = "#E69F00")
lab_order  <- c("BC", "QC", "SK", "SJ")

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


# Read gènes TSV

read_genes <- function(filepath, cap_filter = FALSE) {
  dat       <- fread(filepath, sep = "\t", select = "PG.Genes", showProgress = FALSE)
  genes_all <- dat$PG.Genes
  genes_all <- genes_all[!is.na(genes_all) & nchar(trimws(genes_all)) > 0]
  if (cap_filter) {
    genes_all <- genes_all[sapply(strsplit(genes_all, ";"), function(g)
      any(trimws(g) %in% caps_list))]
  }
  unique(trimws(unlist(strsplit(as.character(genes_all), ";"))))
}


# Fonction construction table présence/absence

make_presence_table <- function(gene_lists) {
  all_genes <- unique(unlist(gene_lists))
  df <- data.frame(Gene = all_genes, stringsAsFactors = FALSE)
  for (lab in names(gene_lists)) {
    df[[lab]] <- df$Gene %in% gene_lists[[lab]]
  }
  labs <- names(gene_lists)
  df <- df[rowSums(df[, labs]) > 0, ]
  return(df)
}

# Fonction tri des intersections

sort_intersections <- function(presence_df, labs) {
  all_combos <- do.call(expand.grid, rep(list(c(FALSE, TRUE)), length(labs)))
  colnames(all_combos) <- labs
  all_combos <- all_combos[rowSums(all_combos) > 0, ]
  all_combos$count <- apply(all_combos, 1, function(pattern) {
    mask <- rep(TRUE, nrow(presence_df))
    for (i in seq_along(labs)) {
      if (pattern[i]) mask <- mask & presence_df[[labs[i]]]
      else            mask <- mask & !presence_df[[labs[i]]]
    }
    sum(mask)
  })
  all_combos$n_shared <- rowSums(all_combos[, labs, drop = FALSE])
  # Tri par count décroissant 
  all_combos <- all_combos[order(-all_combos$count), ]
  lapply(seq_len(nrow(all_combos)), function(i) {
    labs[as.logical(all_combos[i, labs])]
  })
}


# Génération UpSet plot

make_upset <- function(presence_df, labs, title_text, y_label_v, y_label_h) {

  sorted_order <- sort_intersections(presence_df, labs)

  queries <- lapply(labs, function(lab) {
    upset_query(set = lab, fill = lab_colors[lab])
  })

 
  set_sizes_vals <- sapply(labs, function(lab) sum(presence_df[[lab]]))

  p2 <- upset(
    presence_df,
    intersect          = labs,
    base_annotations   = list(
      "Intersection size" = intersection_size(counts = TRUE) +
        ylab(y_label_v)
    ),
    set_sizes = (
      upset_set_size(
        geom = geom_bar(aes(fill = group), width = 0.6),
        filter_intersections = FALSE
      ) +
     
      stat_count(
        aes(x = group, label = after_stat(count)),
        geom   = "text",
        hjust  = 1.3,
        size   = 4.5,
        colour = "black"
      ) +
     
      scale_x_discrete(expand = expansion(add = c(1, 0.5))) +
      scale_fill_manual(values = lab_colors, guide = "none") +
      ylab(y_label_h) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    ),
    queries            = queries,
    sort_intersections = FALSE,
    intersections      = sorted_order,
    width_ratio        = 0.3,
    stripes            = "white",
    themes = upset_modify_themes(list(
      "overall_sizes"        = theme(axis.text.y = element_text(size = 16),
                                        axis.text.x = element_text(size = 12)),
      "intersections_matrix" = theme(text = element_text(size = 15))
    ))
  ) +
    plot_annotation(
      title = title_text,
      theme = theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 15)
      )
    )

  return(p2)
}


# Boucle par cell type

celltypes <- unique(meta$celltype)

for (ct in celltypes) {
  cat("\nCell type :", ct)
  meta_ct <- meta[meta$celltype == ct, ]

  genes_all_list <- list()
  genes_cap_list <- list()

  for (lab in lab_order) {
    row <- meta_ct[meta_ct$lab == lab, ]
    if (nrow(row) == 0) {
      cat(" |", lab, ": absent")
      next
    }
    genes_all_list[[lab]] <- read_genes(row$file[1], cap_filter = FALSE)
    genes_cap_list[[lab]] <- read_genes(row$file[1], cap_filter = TRUE)
    cat(" |", lab, ":", length(genes_all_list[[lab]]), "prot,",
        length(genes_cap_list[[lab]]), "CAPs")
  }

  if (length(genes_all_list) < 2) {
    cat(" -> moins de 2 labs, ignoré\n")
    next
  }

  labs_present <- lab_order[lab_order %in% names(genes_all_list)]
  ct_display   <- ifelse(ct %in% names(display_names), display_names[ct], ct)

  # UpSet All prot
  df_all <- make_presence_table(genes_all_list)
  p_all  <- make_upset(df_all, labs_present,
                       paste0(ct_display, " (All Proteins)"), y_label_v = "Shared Proteins", y_label_h = "Total Proteins")
  ggsave(file.path(out_upset_all, paste0("Upset_AllProteins_", ct, ".pdf")),
         p_all, width = 9, height = 6)
  ggsave(file.path(out_upset_all, paste0("Upset_AllProteins_", ct, ".png")),
         p_all, width = 9, height = 6, dpi = 300, bg = "white")
  cat(" -> UpSet all proteins exporté")

  # UpSet CAPs
  if (length(genes_cap_list) >= 2) {
    df_cap <- make_presence_table(genes_cap_list)
    p_cap  <- make_upset(df_cap, labs_present,
                         paste0(ct_display, " (CAPs)"), y_label_v = "Shared CAPs", y_label_h = "Total CAPs")
    ggsave(file.path(out_upset_cap, paste0("Upset_CAPs_", ct, ".pdf")),
           p_cap, width = 9, height = 6)
    ggsave(file.path(out_upset_cap, paste0("Upset_CAPs_", ct, ".png")),
           p_cap, width = 9, height = 6, dpi = 300, bg = "white")
    cat(" -> UpSet CAPs exporté")
  }
}

cat("\n\n=== DONE ===\n")
cat("UpSet all proteins :", out_upset_all, "\n")
cat("UpSet CAPs         :", out_upset_cap, "\n")

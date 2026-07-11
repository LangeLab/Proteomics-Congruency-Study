
#Load libraries
library(circlize)
library(clusterProfiler)
library(ComplexHeatmap)
library(dplyr)
library(enrichplot)
library(eulerr)
library(ggplot2)
library(GOSemSim)
library(limma) 
library(org.Hs.eg.db)
library(patchwork)
library(stringr)
library(tibble)
library(tidyr)


# Read data and define parameters
data <- read.csv("C:\\Users\\Agustina.Conrrero\\Documents\\Collaborations\\Verena_Goebeler\\20250926_CongruencyStudyCellLines\\data\\ACCESS_AllData_FRD_20260610_.csv")

labOrder  <- c("BC", "QC", "SK", "SJ")

labColors <- c(
  BC = "#009E73", 
  QC = "#0072B2", 
  SK = "#CC79A7", 
  SJ = "#E69F00")

cellTypes <- c("C1R", "JY", "M-07E", "IMR32", "SK-N-AS", "D341", "MEB-MED-8A", "MNNG")

cellTypeColors <- c(
  "C1R"        = "#8c24c1",
  "JY"         = "#1e8325",
  "M07E"       = "#88b52f",   
  "M-07E"      = "#88b52f",   
  "IMR32"      = "#379daf",
  "SK-N-AS"    = "#8c1717",
  "D341"       = "#274492",
  "MEB-MED-8A" = "#a79524",
  "MNNG"       = "#a75624"
)

# Preprocess data
data <- data %>%
  mutate(PG.Genes = str_split(PG.Genes, ";", simplify = TRUE)[, 1]) %>%
  dplyr::select(1:6)

data <- data %>%
  filter(Celltype != "A673")

dataWide <- data %>%
  mutate(across(starts_with("PGQty_rep"), as.numeric)) %>%
  pivot_longer(
    cols = starts_with("PGQty_rep"),
    names_to = "rep",
    values_to = "quantity"
  ) %>%
  mutate(
    rep = str_remove(rep, "^PGQty_"),
    column = paste0(Lab, "_", Celltype, "_", rep)
  ) %>%
  group_by(PG.Genes, column) %>%
  summarise(
    quantity = if (all(is.na(quantity))) NA_real_ else max(quantity, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = column,
    values_from = quantity
  ) %>%
  mutate(across(-PG.Genes, as.numeric))


matFull <- dataWide %>%
  column_to_rownames("PG.Genes") %>%
  as.matrix()

storage.mode(matFull) <- "numeric"


# Filter data
genePass <- rep(FALSE, nrow(matFull))

for (ct in cellTypes) {

  ctCols <- grep(paste0("_", ct, "_"), colnames(matFull), value = TRUE)

  complete <- rowSums(is.na(matFull[, ctCols, drop = FALSE])) == 0

  genePass <- genePass | complete
}

cat("Proteins retained:", sum(genePass), "\n")
cat("Proteins removed :", sum(!genePass), "\n")

dataWideFiltered <- dataWide[genePass, ]

# Replace non-positive values with NA and log2-transform
matFiltered <- matFull[genePass, , drop = FALSE]
matFiltered[matFiltered <= 0] <- NA
matFilteredLog2 <- log2(matFiltered)

# Normalize data
globalMedianNormalizeData <- function(data) {
  
  columnMedians <- apply(data, 2, median, na.rm = TRUE)
  dataCentered <- sweep(data, 2, columnMedians, FUN = "/")
  
  rowMeansOriginal <- rowMeans(data, na.rm = TRUE)
  globalProteinMedian <- median(rowMeansOriginal, na.rm = TRUE)
  
  roundedLog2 <- floor(log2(globalProteinMedian))
  scalingFactor <- 2^roundedLog2
  
  dataCentered <- dataCentered * scalingFactor
  
  dataCentered
}

matByLab <- lapply(labOrder, function(lab) {
  matFilteredLog2[, str_detect(colnames(matFilteredLog2), paste0("^", lab, "_")), drop = FALSE]
})

names(matByLab) <- labOrder


matByLabNorm <- lapply(matByLab, function(x) {
  x <- 2^x
  x <- globalMedianNormalizeData(x)
  log2(x)
})


# Run pairwise differential analysis using limma
cellPairs <- asplit(
  subset(expand.grid(cellTypes, cellTypes), Var1 != Var2),
  1
)
resultsList <- list()

for (lab in names(matByLabNorm)) {
  print(lab)
  matLab <- matByLabNorm[[lab]]
  
  sampleInfo <- data.frame(
    Sample = colnames(matLab),
    Celltype = str_extract(colnames(matLab), "(?<=^[A-Z]{2}_).*(?=_rep)")
  )
  
  for (pair in cellPairs) {
    
    cell1 <- pair[1]
    cell2 <- pair[2]
    keep <- sampleInfo$Celltype %in% c(cell1, cell2)
    
    expr <- matLab[, keep]
    
    group <- factor(sampleInfo$Celltype[keep],
                    levels = c(cell2, cell1))
    
    design <- model.matrix(~ group)
    
    fit <- lmFit(expr, design)
    fit <- eBayes(fit)
    
    res <- topTable(
      fit,
      coef = 2,
      number = Inf,
      sort.by = "none"
    )
    
    res$Gene <- rownames(res)
    
    resultsList[[paste(lab, cell1, cell2, sep = "_")]] <-
      list(
        Lab = lab,
        Cell1 = cell1,
        Cell2 = cell2,
        Result = res
      )
  }
}

# Summarize results
pairwiseResults <- bind_rows(lapply(resultsList, function(x) {
                              x$Result %>%
                                transmute(
                                  Lab = x$Lab,
                                  Cell1 = x$Cell1,
                                  Cell2 = x$Cell2,
                                  Gene,
                                  Result = case_when(
                                    is.na(adj.P.Val) & is.na(logFC)      ~ "Not tested",
                                    adj.P.Val < 0.05 & logFC > 1         ~ "Up",
                                    adj.P.Val < 0.05 & logFC < -1        ~ "Down",
                                    TRUE                                ~ "Unchanged"))
                                }))

pairwiseSummary <- pairwiseResults %>%
                    count(Lab, Cell1, Gene, Result) %>%
                    tidyr::pivot_wider(
                      names_from = Result,
                      values_from = n,
                      values_fill = 0)

# Filter for proteins that are upregulated in at least 3 comparisons
geneSets <- pairwiseSummary %>%
  filter(Up >= 3, Down == 0) %>% #less is too broad, more is too specific
  group_by(Lab, Cell1) %>%
  summarise(
    genes = list(Gene),
    n = n(),
    .groups = "drop"
  )

# Plot upregulated proteins
# Barplot
geneCounts <- geneSets %>%
  mutate(Celltype = as.factor(Cell1)) %>%
  mutate(color = cellTypeColors[as.character(Celltype)])

upregulatedBarplot <-  ggplot(geneCounts, aes(x = Lab, y = n, fill = Lab)) +
  geom_col() +
  facet_wrap(~ Celltype, scales = "free_x", nrow=2) +
  scale_fill_manual(values = labColors) +
  theme_light() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.text = element_text(color = "black"),
    strip.background = element_rect(fill = "grey70", color = "grey70")
  ) +
  labs(
    x = "Cell type",
    y = "Number of upregulated proteins",
    title = ""
  )

upregulatedBarplot <-  ggplot(geneCounts, aes(x = Celltype, y = n, fill = Celltype)) +
  geom_col() +
  facet_wrap(~ Lab, scales = "free_x", nrow=2) +
  scale_fill_manual(values = cellTypeColors) +
  theme_light() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.text = element_text(color = "black"),
    strip.background = element_rect(fill = "grey70", color = "grey70")
  ) +
  labs(
    x = "Cell type",
    y = "Number of upregulated proteins",
    title = ""
  )

ggsave(
  filename = "figures/similarity/upregulatedBarplot.pdf",
  plot = upregulatedBarplot,
  width = 7,
  height = 5,
  units = "in"
)


# Run GO analysis

allGenes <- unique(dataWideFiltered$PG.Genes) #Universe

enrichmentResultsUp <- list()

geneList <- geneSets$genes
names(geneList) <- paste(geneSets$Lab, geneSets$Cell1, sep = "_")

ccGO <- compareCluster(
  geneCluster = geneList,
  fun = "enrichGO",
  OrgDb = org.Hs.eg.db,
  keyType = "SYMBOL",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.01,
  qvalueCutoff = 0.05,
  universe = allGenes
)


goDf <- bind_rows(
  lapply(names(goResults), function(name) {
    
    df <- as.data.frame(goResults[[name]])
    
    if (nrow(df) == 0) return(NULL)
    
    df$Cluster <- name
    
    df
  })
)

# Plot Go terms using emap plots
emapPlots <- lapply(cellTypes, function(cellLine) {
  
  ccGOCellLines <- ccGO
  
  ccGOCellLines@compareClusterResult <- ccGO@compareClusterResult %>%
    dplyr::filter(grepl(cellLine, Cluster))
  
  ccGOCellLines@compareClusterResult$Cluster <- sub("_.*", "", ccGOCellLines@compareClusterResult$Cluster)
  
  ccGOPW <- pairwise_termsim(ccGOCellLines)
  
  emapplot(
    ccGOPW,
    showCategory = 8,
    node_label="none") +
    scale_fill_manual(values = labColors) +
    ggtitle(cellLine)+
    theme_minimal(base_size = 9) +
    geom_cnet_label(node_label = "all",  size = 2, color = "black")
})

emapCombined <- wrap_plots(emapPlots, ncol = 2, nrow = 4) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")


ggsave(
  filename = "figures/similarity/emapplots_AllCellLines.pdf",
  plot = emapCombined,
  width = 8,
  height = 14,
  units = "in"
)


# Caclulate Wangs similarity
enrichmentDf <- ccGO@compareClusterResult
enrichmentDf <- enrichmentDf %>%
  mutate(
    Lab = str_extract(Cluster, "^[^_]+"),
    Celltype = str_extract(Cluster, "(?<=_).*")
  )


goList <- enrichmentDf %>%
  dplyr::group_by(Celltype, Lab) %>%
  dplyr::summarise(
    goTerms = list(unique(ID)),
    .groups = "drop"
  )

goList <- goList %>%
  mutate(sampleId = paste(Celltype, Lab, sep = "_"))

goData <- godata(
  annoDb = org.Hs.eg.db,
  ont = "BP",
  computeIC = TRUE
)

method = "Wang"
computeGoSimilarity <- function(setA, setB, goData) {
  
  simMatrix <- mgoSim(
    GO1 = setA,
    GO2 = setB,
    semData = goData,
    measure = method,
    combine = "BMA"
  )
  
  return(simMatrix)
}


sampleIds <- goList$sampleId
n <- length(sampleIds)

simMat <- matrix(NA, n, n)
rownames(simMat) <- sampleIds
colnames(simMat) <- sampleIds

for (i in seq_len(n)) {
  for (j in seq_len(n)) {
    
    setA <- goList$goTerms[[i]]
    setB <- goList$goTerms[[j]]
    
    simMat[i, j] <- computeGoSimilarity(setA, setB, goData)
  }
}


# Similarity indexes
hist(simMat)


sampleNames <- colnames(simMat)

lab <- sub(".*_", "", sampleNames)
cellLine <- sub("_[^_]+$", "", sampleNames)

cancerTypeMap <- c(
  C1R = "B-ALL",
  JY = "EBV-B cells",
  "M-07E" = "AML",
  IMR32 = "Neuroblastoma",
  "SK-N-AS" = "Neuroblastoma",
  D341 = "Medulloblastoma",
  "MEB-MED-8A" = "Medulloblastoma",
  MNNG = "Osteosarcoma"
)

tumorClassMap <- c(
  C1R = "Leukemia",
  JY = "Leukemia",
  "M-07E" = "Leukemia",
  IMR32 = "Solid tumor",
  "SK-N-AS" = "Solid tumor",
  D341 = "Solid tumor",
  "MEB-MED-8A" = "Solid tumor",
  MNNG = "Solid tumor"
)

annoDf <- data.frame(
  lab = lab,
  cellLine = cellLine,
  cancerType = cancerTypeMap[cellLine],
  tumorClass = tumorClassMap[cellLine]
)

rownames(annoDf) <- sampleNames

tumorClassColors <- c(
  "Leukemia" = "red4",
  "Solid tumor" = "blue4"
)

cancerTypeColors <- c(
  "B-ALL" = "#FF9DA7",     
  "AML" = "#E15759",         
  "EBV-B cells" = "#FDDBC7",
  "Neuroblastoma" = "#4C78A8", 
  "Medulloblastoma" = "#72B7B2",  
  "Osteosarcoma" = "#54A24B"    
)

colAnno <- HeatmapAnnotation(
  df = annoDf,
  col = list(
    lab = labColors,
    cellLine = cellTypeColors,
    cancerType = cancerTypeColors,
    tumorClass = tumorClassColors
  ),
  
  annotation_name_side = "left"
)



colFun <- colorRamp2(
  breaks = c(min(simMat), 0.5, 0.7, max(simMat)),
  colors =c("white", "#c6dbef", "#6baed6", "#08306b")
)


pdf(".\\figures\\similarity\\wangSimilarityHeatmap.pdf", width = 8, height = 6)

ht <- Heatmap(
  simMat,
  name = "Wang \nsimilarity",
  col = colFun,
  top_annotation = colAnno,
  show_row_names = FALSE,
  show_column_names = FALSE,
  cluster_rows = TRUE,
  cluster_columns = TRUE
)

draw(ht)

dev.off()

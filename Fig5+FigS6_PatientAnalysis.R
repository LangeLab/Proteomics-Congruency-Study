
# Load librares
library(circlize)
library(ComplexHeatmap)
library(ComplexUpset)
library(dplyr)
library(ggplot2)
library(limma)
library(patchwork)
library(stringr)
library(tibble)
library(tidyr)

# Load data
CAPgenes <- read.csv(".\\usefulInfo\\CAPs.csv")
CAPs <- unique(CAPgenes$pediatric.cancer.associated.genes)

SK <- read.csv(".\\data\\EwS\\SK-renamedCols.csv")
QC <- read.csv(".\\data\\EwS\\QC-renamedCols.csv")
BC <- read.csv(".\\data\\EwS\\BC-renamedCols.csv")
SJ <- read.csv(".\\data\\EwS\\SJ-renamedCols.csv")

#Keep first gene only 
BC$PG.Genes <- sub(";.*", "", BC$PG.Genes)
QC$PG.Genes <- sub(";.*", "", QC$PG.Genes)
SK$PG.Genes <- sub(";.*", "", SK$PG.Genes)
SJ$PG.Genes <- sub(";.*", "", SJ$PG.Genes)

BC$PG.ProteinGroups <- sub(";.*", "", BC$PG.ProteinGroups)
QC$PG.ProteinGroups <- sub(";.*", "", QC$PG.ProteinGroups)
SK$PG.ProteinGroups <- sub(";.*", "", SK$PG.ProteinGroups)
SJ$PG.ProteinGroups <- sub(";.*", "", SJ$PG.ProteinGroups)

BC$PG.ProteinDescriptions <- NULL
QC$PG.ProteinDescriptions <- NULL
SK$PG.ProteinDescriptions <- NULL
SJ$PG.ProteinDescriptions <- NULL

cleanProteins <- function(df) {
  df %>%
    group_by(PG.Genes) %>%
    mutate(
      hasDash = str_detect(PG.ProteinGroups, "-")
    ) %>%
    arrange(hasDash) %>%  
    slice(1) %>%          
    ungroup() %>%
    select(-hasDash)
}

BC <- cleanProteins(BC)
QC <- cleanProteins(QC)
SK <- cleanProteins(SK)
SJ <- cleanProteins(SJ)

#Define regex and colors
colorCondition1  <- "#4E0250"
colorCondition2  <- "#91A117" 

regexCondition1  <- "^Tumor"
regexCondition2  <- "^NonCancerControl"

titleCondition1  <- "Tumor"
titleCondition2  <- "NonCancerControl"

regexIDCols <- "^PG"

# Final vectors
regexConditions <- c(
  regexCondition1, regexCondition2
)

titlesConditions <- c(
  titleCondition1, titleCondition2
)

colorsConditions <- c(
  colorCondition1, colorCondition2
)
regexOR <- paste(regexConditions, collapse = "|")

rawBC <- BC
rawQC <- QC
rawSK <- SK
rawSJ <- SJ

centerColors <- c(
  BC = "#009E73",
  QC = "#0072B2",
  SK = "#CC79A7",
  SJ = "#E69F00"
)


# Merge data

allNonImputed <- list(
  BC = BC,
  QC = QC,
  SK = SK,
  SJ = SJ
)

merged <- lapply(names(allNonImputed), function(center) {
  
  df <- allNonImputed[[center]]
  
  sampleCols <- setdiff(
    colnames(df),
    c("PG.ProteinGroups",
      "PG.Genes")
  )
  
  df %>%
    rename_with(
      ~ paste0(., "_", center),
      all_of(sampleCols)
    )
  
}) %>%
  Reduce(function(x, y)
    full_join(
      x, y,
      by = c("PG.ProteinGroups",
             "PG.Genes")
    ),
    .)

mergedNumeric <- merged[,-c(1:2)]

mergedNumericlog2 <- log2(mergedNumeric)

## Imputation MinProb (q=0.01) (Lazar et al., 2016, JPR) ##
minprob_impute <- function(mat, q = 0.01, tune.sigma = 1) {
  mat_imp <- mat
  for (j in seq_len(ncol(mat_imp))) {
    col_vals <- mat_imp[, j]
    non_na   <- col_vals[!is.na(col_vals)]
    if (length(non_na) < 5) next
    mu    <- quantile(non_na, probs = q, na.rm = TRUE)
    sigma <- sd(non_na, na.rm = TRUE) * tune.sigma
    n_na  <- sum(is.na(col_vals))
    mat_imp[is.na(col_vals), j] <- rnorm(n_na, mean = mu, sd = sigma)
  }
  mat_imp
}

set.seed(42)  
mergedNumericlog2 <- minprob_impute(mergedNumericlog2, q = 0.01, tune.sigma = 1)
cat("Number of NAs after imputation MinProb :", sum(is.na(mergedNumericlog2)), "\n")
cat("Retained Proteins:", nrow(mergedNumericlog2), "\n")


## Zscore per lab per condition
mergedScaled <- mergedNumericlog2
mergedScaled <- as.data.frame(mergedScaled)
mergedScaled[] <- lapply(mergedScaled, as.numeric)
labs <- c("BC", "QC", "SK", "SJ")
conditions <- titlesConditions
for (ct in unique(conditions)) {
  for (lb in unique(labs)) {
    idx <- grepl(lb, colnames(mergedScaled)) &
      grepl(ct, colnames(mergedScaled))
    if (length(idx) == 0) next
    vals <- as.matrix(mergedScaled[, idx])
    med  <- median(vals, na.rm = TRUE)
    iqr  <- IQR(vals, na.rm = TRUE)
    if (is.na(iqr) || iqr == 0) iqr <- 1
    mergedScaled[, idx] <- (vals - med) / iqr
  }
}

#Run batch effect
labVector <- sub(".*_(BC|QC|SK|SJ)$", "\\1", colnames(mergedScaled))
mergedBatchRemoved <- tryCatch({
  removeBatchEffect(mergedScaled, batch = labVector)
}, error = function(e) {
  cat("  removeBatchEffect failed :", conditionMessage(e), "\n")
  mergedScaled
})


# Plot PCA

plotPCA <- function(data,
                    centerColors = centerColors,
                    pointSize = 4) {
  
  mat <- as.data.frame(data)
  
  rownames(mat) <- mat$PG.ProteinGroups
  
  mat$PG.Genes <- NULL
  mat$PG.ProteinGroups <- NULL
  mat$PG.ProteinDescriptions <- NULL
  
  mat <- as.matrix(mat)
  
  pca <- prcomp(
    t(mat),
    scale. = F
  )
  
  metadata <- data.frame(
    Sample = colnames(mat),
    stringsAsFactors = FALSE
  ) %>%
    dplyr::mutate(
      Condition = ifelse(
        grepl("Tumor", Sample),
        "Tumor",
        "NonCancerControl"
      ),
      Center = stringr::str_extract(Sample, "BC|QC|SK|SJ")
    )
  
  plotData <- data.frame(
    Sample = rownames(pca$x),
    PC1 = pca$x[, 1],
    PC2 = pca$x[, 2]
  ) %>%
    dplyr::left_join(metadata, by = "Sample")
  
  varExp <- round(summary(pca)$importance[2, ] * 100, 1)
  
  ggplot(
    plotData,
    aes(
      PC1,
      PC2,
      color = Center,
      shape = Condition
    )
  ) +
    geom_point(size = pointSize) +
    scale_color_manual(values = centerColors) +
    scale_shape_manual(values = c(
      Tumor = 16,
      NonCancerControl = 17
    )) +
    guides(
      color = guide_legend(
        override.aes = list(shape = 16)
      ),
      shape = guide_legend(
        override.aes = list(color = "grey30")
      )
    ) +
    labs(
      x = paste0("PC1 (", varExp[1], "%)"),
      y = paste0("PC2 (", varExp[2], "%)")
    ) +
    theme_classic(base_size = 12)+
    theme(
      axis.text = element_text(size = 12),
      axis.title = element_text(size = 14),
      legend.title = element_blank(),
      legend.position = "right",
      panel.grid.major =
        element_line(color = "grey92", linewidth = 0.3)
    )
}

plotPCA(mergedScaled,  centerColors = centerColors,) + ggtitle("After batch correction")
plotPCA(mergedNumericlog2,  centerColors = centerColors,) + ggtitle("Before batch correction")


# Prepare data for target identification
# Strict filtering
## 1)  Proteins have to be quantified in more than 50% of the replicates of each condition

filterForReliableProteins <- function(data, 
                                      regexConditions, 
                                      threshold=0.5, 
                                      includeFullyMissing = TRUE) {
  
  conditionColumns <- lapply(regexConditions, function(rx) {
    grep(rx, colnames(data), value = TRUE)
  })
  names(conditionColumns) <- paste0("Condition", seq_along(regexConditions))
  
  conditionThresholds <- lapply(conditionColumns, function(cols) {
    max(2, ceiling(length(cols) * threshold))
  })
  
  isValid <- apply(data, 1, function(proteinRow) {
    
    nonMissingPerCondition <- mapply(function(cols, minReps) {
      
      values <- as.numeric(proteinRow[cols])
      sum(!is.na(values)) >= minReps}, conditionColumns, conditionThresholds)
    
    if (includeFullyMissing) {
      return(any(nonMissingPerCondition))
      
    } else {
      return(all(nonMissingPerCondition))
    }
  })
  
  filteredData <- data[isValid, ]
  
  cat(
    "Reliably quantified proteins: ",
    nrow(filteredData),
    " out of ",
    nrow(data),
    sprintf("(%.1f%%)", 100 * nrow(filteredData) / nrow(data)),
    "\n"
  )
  
  return(filteredData)
  
}
BC <- filterForReliableProteins(BC, regexConditions, includeFullyMissing=F)
QC <- filterForReliableProteins(QC, regexConditions, includeFullyMissing=F)
SK <- filterForReliableProteins(SK, regexConditions, includeFullyMissing=F)
SJ <- filterForReliableProteins(SJ, regexConditions, includeFullyMissing=F)


## 2)  Proteins have to have a coefficient of variation less than 20% in each condition

getLongProteinData <- function(data,
                               regexConditions,
                               titlesConditions,
                               colorsConditions,
                               regexIDCols) {
  library(reshape2)
  
  idCols <- grep(regexIDCols, colnames(data), value = TRUE)
  
  longData <- reshape2::melt(data, id.vars = idCols,
                             variable.name = "Sample", value.name = "Intensity")
  
  longData$Intensity <- as.numeric(longData$Intensity)
  longData$Intensity[longData$Intensity < 0] <- NA
  
  longData$Condition <- "No Match"
  longData$Color <- "#000000"
  
  for (i in seq_along(regexConditions)) {
    conditionMatch <- grepl(regexConditions[[i]], longData$Sample)
    longData$Condition[conditionMatch] <- titlesConditions[[i]]
    longData$Color[conditionMatch] <- colorsConditions[[i]]}
  
  return(longData)
}


# plotSPlot <-  function(data, regexConditions, titlesConditions, colorsConditions, regexIDCols) {
#   
#   
#   longData <- getLongProteinData(data, regexConditions, titlesConditions, colorsConditions, regexIDCols)
#   
#   longData$Condition <- factor(longData$Condition, levels = titlesConditions)
#   longData$Intensitylog10 <- log10(longData$Intensity)
#   
#   sPlotData <- longData %>%
#     dplyr::group_by(PG.Genes, Condition) %>%
#     dplyr::summarise(
#       meanIntensity = mean(Intensitylog10, na.rm = TRUE),
#       .groups = "drop"
#     ) %>%
#     dplyr::group_by(Condition) %>%
#     dplyr::arrange(dplyr::desc(meanIntensity), .by_group = TRUE) %>%
#     dplyr::mutate(rank = dplyr::row_number()) %>%
#     dplyr::ungroup()
#   
#   sPlotData$Condition <- factor(sPlotData$Condition, levels = titlesConditions)
#   
#   p <- ggplot2::ggplot(sPlotData, ggplot2::aes(x = rank, y = meanIntensity, color = Condition)) +
#     ggplot2::geom_point(alpha = 0.5, size = 1.5) +
#     ggplot2::scale_color_manual(values = setNames(colorsConditions, titlesConditions)) +
#     ggplot2::labs(x = "Rank", y = "Mean intensity (log10)") +
#     ggplot2::theme_classic(base_size = 14)
#   
#   return(p)
# }

plotProteinCvAllCenters <- function(
    dataList,
    centerNames,
    regexConditions,
    titlesConditions,
    colorsConditions,
    regexIDCols
) {
  
  cvData <- purrr::map2_dfr(
    dataList,
    centerNames,
    ~{
      longData <- getLongProteinData(
        .x,
        regexConditions,
        titlesConditions,
        colorsConditions,
        regexIDCols
      )
      
      longData %>%
        dplyr::group_by(PG.Genes, Condition) %>%
        dplyr::summarise(
          meanIntensity = mean(Intensity, na.rm = TRUE),
          sdIntensity = sd(Intensity, na.rm = TRUE),
          .groups = "drop"
        ) %>%
        dplyr::filter(meanIntensity > 0) %>%
        dplyr::mutate(
          cv = (sdIntensity / meanIntensity) * 100,
          Center = .y
        )
    }
  )
  
  
  cvData$Center <- factor(cvData$Center, levels = centerNames)
  cvData$Center <- factor(cvData$Center, levels = c("SJ", "SK", "QC", "BC"))
  p <- ggplot2::ggplot(
    cvData,
    ggplot2::aes(
      x = cv,
      y = Center,
      fill = Center
    )
  ) +
    ggplot2::geom_violin(
      alpha = 0.9,
      color = NA,
      trim = FALSE,
      width = 0.9
    ) +
    ggplot2::geom_boxplot(
      width = 0.1,
      outlier.shape = NA,
      fill = "white",
      color = "black",
      linewidth = 0.4,
      alpha = 1
    ) +
    ggplot2::geom_vline(
      xintercept = 20,
      linetype = "dashed",
      linewidth = 0.3
    ) +
    ggplot2::scale_fill_manual(values = centerColors) +
    ggplot2::labs(
      x = "Coefficient of Variation (%CV)",
      y = "Center"
    ) +
    ggplot2::theme_classic(base_size = 14)
  
  return(list(
    plot = p,
    cvTable = cvData
  ))
}

cvResults <- plotProteinCvAllCenters(dataList = list(BC,QC,SK,SJ),
                                     centerNames = c("BC","QC","SK","SJ"),
                                     regexConditions = regexConditions,
                                     titlesConditions = titlesConditions,
                                     colorsConditions = colorsConditions,
                                     regexIDCols = regexIDCols
)

cvResults$plot


filterLowCvProteins <- function(data, regexConditions, titlesConditions, colorsConditions, regexIDCols, cvCutoff = 35) {
  
  longData <- getLongProteinData(data, regexConditions, titlesConditions, colorsConditions, regexIDCols)
  
  proteinsToExclude <- longData %>%
    dplyr::group_by(PG.Genes, Condition) %>%
    dplyr::summarise(
      meanIntensity = mean(Intensity, na.rm = TRUE),
      sdIntensity = sd(Intensity, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::filter(meanIntensity > 0) %>%
    dplyr::mutate(cv = (sdIntensity / meanIntensity) * 100) %>%
    dplyr::filter(cv > cvCutoff) %>%
    dplyr::pull(PG.Genes) %>%
    unique()
  
  filteredData <- data[!data$PG.Genes %in% proteinsToExclude, ]
  
  return(filteredData)
}

BC <- filterLowCvProteins(BC, regexConditions, titlesConditions, colorsConditions, regexIDCols)
QC <- filterLowCvProteins(QC, regexConditions, titlesConditions, colorsConditions, regexIDCols)
SK <- filterLowCvProteins(SK, regexConditions, titlesConditions, colorsConditions, regexIDCols)
SJ <- filterLowCvProteins(SJ, regexConditions, titlesConditions, colorsConditions, regexIDCols)


# Normalize data
globalMedianNormalizeData <- function(data, regexConditions) {
  
  matchedCols <- unique(unlist(
    lapply(regexConditions, function(rx) grep(rx, colnames(data), value = TRUE))
  ))
  dataToNormalize <- data[, matchedCols, drop = FALSE]
  
  columnMedians <- apply(dataToNormalize, 2, median, na.rm = TRUE)
  rowMeansOriginal <- rowMeans(dataToNormalize, na.rm = TRUE)
  globalProteinMedian <- median(rowMeansOriginal, na.rm = TRUE)
  
  roundedLog2 <- floor(log2(globalProteinMedian))
  scalingFactor <- 2^roundedLog2
  dataCentered <- sweep(dataToNormalize, 2, columnMedians, FUN = "/")
  dataCentered <- dataCentered * scalingFactor
  normalizationFactors <- scalingFactor / columnMedians
  
  data[, matchedCols] <- dataCentered
  
  return(list(
    normalizedData = data,
    normalizationFactors = normalizationFactors,
    columnMedians = columnMedians,
    scalingFactor = scalingFactor,
    matchedCols = matchedCols
  ))
}

BCnorm <- globalMedianNormalizeData(BC, regexConditions)
QCnorm <- globalMedianNormalizeData(QC, regexConditions)
SKnorm <- globalMedianNormalizeData(SK, regexConditions)
SJnorm <- globalMedianNormalizeData(SJ, regexConditions)

BC <- BCnorm$normalizedData
QC <- QCnorm$normalizedData
SK <- SKnorm$normalizedData
SJ <- SJnorm$normalizedData


# Perform manual XIC exclusion (see methods)
genes <- c(
  "NUP214",
  "IDH2",
  "STAT6",
  "STAT3",
  "CALR",
  "IDH1",
  "DDX3X"
)

BC<- BC %>% filter(!PG.Genes %in% genes)
QC<- QC %>% filter(!PG.Genes %in% genes)
SK<- SK %>% filter(!PG.Genes %in% genes)
SJ<- SJ %>% filter(!PG.Genes %in% genes)

# Run differential analysis

getMetadata <- function(data,
                        regexOR,
                        regexConditions,
                        titlesConditions) {
  numericCols <- grep(regexOR, colnames(data), value = TRUE)
  metadata <- data.frame(Sample = numericCols, Condition = NA_character_)
  
  for (i in seq_along(regexConditions)) {
    metadata$Condition[grepl(regexConditions[i], metadata$Sample)] <- titlesConditions[i]}
  metadata$Condition[is.na(metadata$Condition)] <- "ERROR"
  metadata$Condition <- factor(metadata$Condition, levels = titlesConditions)
  metadata <- metadata[order(metadata$Condition), ]
  return(metadata)
}

runDEAnalysis <- function(data, metadata, regexOR, regexIDCols) {
  dataToModel <- data[, colnames(data) %in% metadata$Sample]
  metadata <- metadata[metadata$Sample %in% colnames(dataToModel), , drop = FALSE]
  dataToModel <- dataToModel[, metadata$Sample]
  
  if (!identical(colnames(dataToModel), metadata$Sample)) {
    stop("Column names in data and metadata are not identical.")
  }
  dataInformative <- data[, grepl(regexIDCols, colnames(data))]
  data <- cbind(dataInformative, dataToModel)
  expDesign <- model.matrix(~ metadata$Condition - 1)
  colnames(expDesign) <- sub("metadata\\$Condition", "", colnames(expDesign))
  
  # Run limma model
  fit <- lmFit(log2(dataToModel), expDesign)
  contrastMatrix <- makeContrasts(paste(unique(metadata$Condition)[1], unique(metadata$Condition)[2], sep = "-"),
                                  levels = expDesign)
  
  fitContrast <- contrasts.fit(fit, contrastMatrix)
  fitContrast <- eBayes(fitContrast)
  
  limmaResults <- topTable(fitContrast, sort.by = "none", number = Inf)
  options(digits = 10)
  data$pValue <- as.numeric(limmaResults$P.Value)
  data$log2FC <- as.numeric(limmaResults$logFC)
  data$log10FC <- as.numeric(log10(2^data$log2FC))
  data$FDR <- as.numeric(limmaResults$adj.P.Val)
  minPossibleValue <- .Machine$double.xmin
  data$FDR[data$FDR == 0] <- minPossibleValue
  
  data$FDRScientificText <- formatC(data$FDR, format = "e", digits = 2)
  data$log10qValue <-  as.numeric(-log10(data$FDR))
  
  data <- data %>% mutate(
    AbundanceLevel = case_when(
      log2FC <= -1 & log10qValue > 1.3 ~ "Less abundant",
      log2FC >= 1 & log10qValue > 1.3 ~ "More abundant",
      TRUE ~ "No significant change"
    )
  )
  
  return(list(data = data, contrast = colnames(contrastMatrix)[1]))
}


metadata <- getMetadata(BC, regexOR, regexConditions, titlesConditions)
BClimma <- runDEAnalysis(BC, metadata, regexOR, regexIDCols)
contrast <- BClimma$contrast 
BClimma <- BClimma$data

metadata <- getMetadata(QC, regexOR, regexConditions, titlesConditions)
QClimma <- runDEAnalysis(QC, metadata, regexOR, regexIDCols)
contrast <- QClimma$contrast 
QClimma <- QClimma$data

metadata <- getMetadata(SK, regexOR, regexConditions, titlesConditions)
SKlimma <- runDEAnalysis(SK, metadata, regexOR, regexIDCols)
contrast <- SKlimma$contrast 
SKlimma <- SKlimma$data

metadata <- getMetadata(SJ, regexOR, regexConditions, titlesConditions)
SJlimma <- runDEAnalysis(SJ, metadata, regexOR, regexIDCols)
contrast <- SJlimma$contrast 
SJlimma <- SJlimma$data


# Plot log2FC heatmap
allLimma <- bind_rows(
  BClimma %>% mutate(Center = "BC"),
  QClimma %>% mutate(Center = "QC"),
  SKlimma %>% mutate(Center = "SK"),
  SJlimma %>% mutate(Center = "SJ")
)


makePresenceTable <- function(df, sampleName) {
  df %>%
    transmute(
      PG.ProteinGroups,
      PG.Genes,
      present = rowSums(
        !is.na(across(matches("^Tumor")))
      ) > 0
    ) %>%
    group_by(PG.ProteinGroups, PG.Genes) %>%
    summarise(!!sampleName := any(present), .groups = "drop")
}

upsetData <- makePresenceTable(BC, "BC") %>%
  full_join(makePresenceTable(QC, "QC"), 
            by = c("PG.ProteinGroups", "PG.Genes")) %>%
  full_join(makePresenceTable(SK, "SK"), 
            by = c("PG.ProteinGroups", "PG.Genes")) %>%
  full_join(makePresenceTable(SJ, "SJ"), 
            by = c("PG.ProteinGroups", "PG.Genes")) %>%
  
  mutate(
    BC = ifelse(is.na(BC), FALSE, BC),
    QC = ifelse(is.na(QC), FALSE, QC),
    SK = ifelse(is.na(SK), FALSE, SK),
    SJ = ifelse(is.na(SJ), FALSE, SJ)
  )


upsetData <- upsetData %>%
  filter(BC | QC | SK   | SJ) #Remove proteins that are not present in any center

allProteinsIn5analyses <- unique(upsetData$PG.Genes)

upsetData <- upsetData %>%
  mutate(
    CAPs = ifelse(PG.Genes %in% CAPs, "CAPs", "Other"))

upsetDataCAPs <- upsetData[upsetData$CAPs == "CAPs",]
allCapsInData <- unique(upsetDataCAPs$PG.Genes)
sharedCaps <- upsetDataCAPs[upsetDataCAPs$BC & upsetDataCAPs$QC & upsetDataCAPs$SK & upsetDataCAPs$SJ,]$PG.Genes



heatmapData <- allLimma %>%
  filter(PG.Genes %in% sharedCaps) 

heatmapData<- heatmapData %>%
  filter(!PG.Genes %in% genes)

heatmapMat <- heatmapData %>%
  select(PG.Genes, Center, log2FC) %>%
  pivot_wider(
    names_from = Center,
    values_from = log2FC
  ) %>%
  column_to_rownames("PG.Genes") %>%
  as.matrix()



col_fun <- colorRamp2(
  c(-2, 0, 2),
  c("#FF8C00", "white", "#003566")
)

Heatmap(
  heatmapMat,
  name = "log2FC",
  col = col_fun,
  na_col = "black",
  
  cluster_rows = T,
  cluster_columns = FALSE,
  
  row_names_gp = gpar(fontsize = 12),
  column_names_gp = gpar(fontsize = 12),
  
  heatmap_legend_param = list(title = "log2FC")
)



# Plot PARP1 example

longDataBC <- getLongProteinData(BC, regexConditions, titlesConditions, colorsConditions, regexIDCols)
longDataBC$Center <- "BC"
longDataQC <- getLongProteinData(QC, regexConditions, titlesConditions, colorsConditions, regexIDCols)
longDataQC$Center <- "QC"
longDataSK <- getLongProteinData(SK, regexConditions, titlesConditions, colorsConditions, regexIDCols)
longDataSK$Center <- "SK"
longDataSJ <- getLongProteinData(SJ, regexConditions, titlesConditions, colorsConditions, regexIDCols)
longDataSJ$Center <- "SJ"

allLimmaPARP1 <- allLimma[allLimma$PG.Genes == "PARP1",]

longData <- rbind(longDataBC, longDataQC,longDataSK, longDataSJ)

plotData1 <- longData %>%
  dplyr::filter(PG.Genes %in% c("PARP1")) %>%
  dplyr::mutate(
    Condition = ifelse(grepl("Tumor", Sample), "Tumor", "NonCancerControl"),
    logIntensity = log10(Intensity)
  )

annotationData <- plotData1 %>%
  dplyr::group_by(Center) %>%
  dplyr::summarise(
    y = max(logIntensity) * 1.08,
    .groups = "drop"
  ) %>%
  dplyr::left_join(
    allLimmaPARP1 %>%
      dplyr::select(Center, FDRScientificText, log2FC) %>%
      dplyr::distinct(),
    by = "Center"
  ) %>%
  dplyr::mutate(
    PG.Genes = "PARP1",
    label = paste0("log2FC=", round(log2FC,2), "\n pAdj=", FDRScientificText)
  )

ggplot(plotData1, aes(x = PG.Genes, y = logIntensity, fill = Condition)) +
  geom_boxplot(
    position = position_dodge(width = 0.8),
    outlier.shape = NA,
    alpha = 0.8
  ) +
  geom_jitter(
    color="black",
    position = position_jitterdodge(
      jitter.width = 0.15,
      dodge.width = 1
    ),
    size = 3,
    alpha = 1,
    show.legend = FALSE
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.1)))+
  facet_wrap(~Center, scales = "free_y", nrow=1) +
  scale_fill_manual(values = setNames(colorsConditions,titlesConditions)) +
  scale_color_manual(values = setNames(colorsConditions,titlesConditions)) +
  labs(x = "", y = "log10(Intensity)") +
  geom_text(
    data = annotationData,
    aes(
      x = PG.Genes,
      y = y,
      label = label
    ),
    inherit.aes = FALSE,
    vjust = 1.5,
    size = 3
  ) + theme_bw(base_size = 13) + 
  ggtitle("PARP1 abundance") +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank())



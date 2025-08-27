#1call peak-score
library(DiffBind)
library(ggplot2)
# Step 1: Read sample information and create DBA object
db_obj <- dba(sampleSheet = "normalized_peak_score.csv")

# Step 2: Merge overlapping peak regions & quantification (core step)
db_obj <- dba.count(
  db_obj,
  summits = 250,      # Standardize width to ±250bp from peak center
  bUseSummarizeOverlaps = TRUE  # Exact counting mode (requires BAM index)
)

# Step 3: Normalization - correct variable name and parameters
db_obj <- dba.normalize(
  db_obj,  # Use correct variable name db_obj (not dba)
  #method = DBA_NORM_TMM,
  #normalize = DBA_NORM_LIBSIZE,  # Use control samples instead of library size
  #background = TRUE
)

# Step 4: Check normalization results
norm_factors <- dba.normalize(db_obj, bRetrieve=TRUE)
print(norm_factors)  # Print normalization factors

# Step 5: Get normalized data and save
# Get data frame containing position information and normalized counts
norm_data <- dba.peakset(
  db_obj, 
  bRetrieve = TRUE, 
  DataType = DBA_DATA_FRAME
)

# Output results to CSV
write.csv(norm_data, "diffbind_results-peak-score/peak_score.csv", row.names = FALSE)
#2call peak-score foldchange
library(DiffBind)
library(ggplot2)
# Step 1: Read sample information and create DBA object
db_obj <- dba(sampleSheet = "foldchange_peak_TPS.csv")

# Step 2: Merge overlapping peak regions & quantification (core step)
db_obj <- dba.count(
  db_obj,
  summits = 250,      # Standardize width to ±250bp from peak center:cite[1]
  bUseSummarizeOverlaps = TRUE  # Exact counting mode (requires BAM index):cite[5]
)

# Step 3: Normalization - correct variable names and parameters
db_obj <- dba.normalize(db_obj)

# Step 3: Sample clustering based on quantification results (QC)
plot(db_obj)  # Sample correlation heatmap
dba.plotPCA(db_obj, attributes = DBA_CONDITION, label = DBA_ID)  # PCA group validation

# Step 4: Set up comparison groups (e.g., "Treat" vs "Control")
db_obj <- dba.contrast(
  db_obj,
  categories = DBA_CONDITION,  # Group by Condition column
  minMembers = 2                # Minimum number of samples per group:cite[2]
)

# Step 5: Perform differential analysis (DESeq2 by default)
db_obj <- dba.analyze(db_obj, method = DBA_DESEQ2)

# Step 6: Extract differential results (FDR < 0.05)
diff_peaks <- dba.report(
  db_obj,
  th = 0.05,              # FDR threshold
  bUsePval = TRUE        # Use p-value instead of FDR:cite[4]
)

# Output results to CSV
write.csv(as.data.frame(diff_peaks), "diffbind_results-foldchange/diff_peaksTPS-TPSD.csv", row.names = FALSE)
#3fig 4E to plot
library(ggplot2)
library(ggpubr)
library(rstatix)

# Read file list and data
dirs <- list.files(path = "combine_boxplot_peak-score_CGme/peak-score/")
dd <- read.csv(paste0("combine_boxplot_peak-score_CGme/peak-score/process_fold.csv"))
my_cols <- c(
  "TPS"  = "#ECE9F3", 
  "TPSD" = "#D6CDE4", 
  "TPSA" = "#A892BF" 
)

# Draw boxplot
dd$sample <- factor(dd$sample, levels = c("TPS", "TPSD", "TPSA"))
p <- ggboxplot(dd, "group", "value", col = "black", fill = "sample", palette = my_cols, shape = NA, outlier.shape = NA,
              ggtheme = theme_bw(), 
              xlab = "CG methylation group (1 = highest)", ylab = "CTCF peak score", ylim = c(-1, 1)) 
               

# Save to PDF
ggsave(paste0("combine_boxplot_peak-score_CGme/peak-score/boxplot.pdf"), plot = p, width  = 6.5, height = 4)

#4Sfig 4D to plot
library(ggplot2)
library(ggpubr)
library(rstatix)

# Read file list and data
dirs <- list.files(path = "combine_boxplot_foldchange_CGme/foldchange/TPSvsTPSD/")#TPSvsTPSA
dd <- read.csv(paste0("combine_boxplot_foldchange_CGme/foldchange/TPSvsTPSD/process_fold.csv"))#TPSvsTPSA
my_cols <- c(
  "TPS"  = "#ECE9F3", 
  "TPSD" = "#D6CDE4", 
  "TPSA" = "#A892BF" 
)

# Draw boxplot
dd$sample <- factor(dd$sample, levels = c("TPS", "TPSD", "TPSA"))
p <- ggboxplot(dd, "group", "value", col = "black", fill = "sample", palette = my_cols, shape = NA, outlier.shape = NA,
              ggtheme = theme_bw(), 
              xlab = "CG methylation group (1 = highest)", ylab = "log2FC(TPSD_vs_TPS)", ylim = c(-1, 1)) #TPSvsTPSA
               

# Save to PDF
ggsave(paste0("combine_boxplot_foldchange_CGme/foldchange/TPSvsTPSD/boxplot.pdf"), plot = p,width  = 3,height = 4)#TPSvsTPSA




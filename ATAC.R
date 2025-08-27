#1call RPKM value
library(DiffBind)

# Read sample sheet and create DBA object
DBA_objecta <- dba(sampleSheet = "ATAC_analysis_peakTPS-TPSD.csv")

# Calculate peak counts
DBA_objecta <- dba.count(DBA_objecta, bUseSummarizeOverlaps=TRUE)

# Normalize data
DBA_objecta <- dba.normalize(DBA_objecta)

# Critical correction: properly set up contrast analysis
DBA_objecta <- dba.contrast(
  DBA_objecta, 
  categories = DBA_CONDITION,  # Use grouping condition (adjust according to sample sheet column name)
  minMembers = 2               # Minimum number of samples per group
)

# Perform differential analysis
DBA_objecta <- dba.analyze(DBA_objecta, method = DBA_DESEQ2)

# Display contrast results
dba.show(DBA_objecta, bContrasts = TRUE)

# Generate report
DBA_report <- dba.report(DBA_objecta)  # Correct object name

# Convert results to data frame
resulta <- as.data.frame(DBA_report)

# View result data frame
print(head(resulta))
#2fig 2G to plot
library(ggplot2)
library(ggpubr)
library(rstatix)

# Read file list and data
dirs <- list.files(path = "combine_boxplot_RPKM_CGme/RPKM")
dd <- read.csv(paste0("combine_boxplot_RPKM_CGme/RPKM/process_fold.csv"))
#dirs <- list.files(path = "42-combine_boxplot_RPKM_CGme/normal")

my_cols <- c(
  "TPS"  = "#F7DEDE",  
  "TPSD" = "#B52121",  
  "TPSA" = "#6B0808"   
)

# Draw boxplot
dd$sample <- factor(dd$sample, levels = c("TPS", "TPSD", "TPSA"))
p <- ggboxplot(dd, "group", "value", col = "black", fill = "sample", palette = my_cols, shape = NA, outlier.shape = NA,
              ggtheme = theme_bw(), 
              xlab = "CG methylation group (1 = highest)", ylab = "ATAC level (RPKM)", ylim = c(-1, 1)) 
               

# Save to PDF
ggsave(paste0("combine_boxplot_RPKM_CGme/RPKM/boxplot.pdf"), plot = p, width  = 6.5, height = 4)







###call A/B compartment
library(data.table)
library(HiTC)
library(refGenome)
library(TxDb.Mmusculus.UCSC.mm10.knownGene)

samples <- list.files(path = "11-pairs_cool")

for( s in samples){
  dir.create(paste0("merge_hic_compartment/",s, "/100000"))}
for( s in samples){
  matrix  <- paste0("11-pairs_cool/",s, "/matrix100kb-iced.matrix")
  xgi <- ygi <- paste0("11-pairs_cool/",s, "/abs100kbKR.bed")
  hic <- importC(matrix, xgi, ygi,allPairwise=T)
 
  ## step2 extract individual chromosomes interaction maps and call A/B comparments
  mouse.genes = genes(TxDb.Mmusculus.UCSC.mm10.knownGene)
  
  hic.intra <- hic[isIntraChrom(hic)] ## get all cis maps
# 选择前19条常染色体和X染色体
  chrom_names <- paste0("chr", c(1:19, "X"), "chr", c(1:19, "X"))
  hic.intra <- hic.intra[names(hic.intra) %in% chrom_names]   
  pca.intra <- lapply(hic.intra, function(xx){
    pca <- pca.hic(xx, normPerExpected = T, npc = 1, gene.gr = mouse.genes)
    return(pca)
  })  
  compartments <- data.frame(group=character(), group_name=character(), seqnames=character(), start=integer(), end=integer(), width=integer(), strand=character(),
                             score=double(), genedens=integer(), ccompartments=character(),stringsAsFactors=FALSE) 
  for(i in c(1:19,"X")){
    chrom <- paste0("chr",i,"chr",i)
    pca.chrom <- data.frame(pca.intra[chrom])
    pca.chrom <- pca.chrom[which(pca.chrom[,1] == "1"),]
    names(pca.chrom) <- c("group","group_name","seqnames","start","end","width","strand","score","genedens","ccompartments")
    compartments <- rbind(compartments, pca.chrom)
  }
  ## step4 save results
  write.table(compartments, paste0("merge_hic_compartment/", s, "/100000/compartment.txt"),
              sep = '\t', row.names = F, col.names = T, quote = F)
}
###call deAA-enBB
########## CpG-me on compartment ##########

library(dplyr)
library(tidyr)
library(ggplot2)
library(data.table)
# ==== 输入文件 ====

meth_file <- "sort_CG_methyl_500bp.bg"
bed_files <- list(
  "Acompartments" = "micro_Hic/merge_hic_compartment/Acompartments.txt",
  "Bcompartments"  = "micro_Hic/merge_hic_compartment/Bcompartments.txt"
)
# ==== 读取 Methylation 数据 ====
meth <- fread(meth_file)
colnames(meth) <- c('chr','start','end','EPS1','EPS2','TPS1','TPS2','TPSD1','TPSD2','TPSA1','TPSA2')

# 强制转换所有样本列(+start,end)为 numeric
for (col in 2:ncol(meth)) {
  meth[[col]] <- as.numeric(meth[[col]])
}

# 除含 NA 的行
meth <- na.omit(meth)

# 合并重复样本（每列为平均值）
meth <- meth %>%
  mutate(
    TPS  = (TPS1 + TPS2) / 2,#TPSD
    TPSA = (TPSA1 + TPSA2) / 2#TPSD
  ) %>%
  select(chr, start, end, TPS, TPSA)#TPSD
# ==== 函数：提取区域对应的500bp methylation bin ====
extract_methylation_per_region <- function(bed_file, meth_data, region_label) {
  # 读取区域bed（8列），并标准命名
  bed <- fread(bed_file)
  colnames(bed)[1:3] <- c("chr_1", "start_1", "end_1")
  
  # 整合两端 bin 区域并去重，准备进行overlap匹配
  regions <- rbind(
    bed[, .(chr = chr_1, start = start_1, end = end_1)]
  ) %>% distinct()
  
  # 为 foverlaps 做准备：data.table 格式，必须是“keyed table”
  setDT(regions)
  setkey(regions, chr, start, end)
  
  # 准备 methylation 数据为 GR-like格式（500bp小bin）
  meth_dt <- copy(meth_data)
  setDT(meth_dt)
  setkey(meth_dt, chr, start, end)
  
  # overlap：找出 meth_data 中哪些bin落入这些大区域
  overlapped <- foverlaps(meth_dt, regions, nomatch = 0L)
  
  # reshape long 格式并打上region label
  meth_long <- overlapped %>%
    pivot_longer(cols = c("TPS", "TPSA"), names_to = "sample", values_to = "CpGme") %>%#TPSD
    mutate(region_type = region_label)
  
  return(meth_long)
}

# ==== 批量处理并合并所有区域类型 ====
combined_df <- bind_rows(
  extract_methylation_per_region(bed_files[["Acompartments"]], meth, "Acompartments")
)
write.csv(combined_df, 
          file = "combine-AvT_Acom.csv", 
          row.names = FALSE)#TPSD
#combined_df <- bind_rows(
  #extract_methylation_per_region(bed_files[["Bcompartments"]], meth, "Bcompartments")
#)
#write.csv(combined_df, 
          #file = "combine-AvT_Bcom.csv", 
          #row.names = FALSE)#TPSD


########## Decreased A-A (merge, sig_free) ##########
library(dplyr)
# === Step 1. 读取 PC1 注释并添加 bin 编号 ===
pc1 <- read.table("CGme/combine-AvT_ABcom-Top5.txt", col.names = c("chr", "start", "end", "pc1"))#TOP1%,TOP5%,TOP10%
pc1$bin <- seq_len(nrow(pc1)) - 1
pc1$compartment <- ifelse(pc1$pc1 > "A", "A", "B")
bin_map <- pc1[, c("bin", "chr", "start", "end", "compartment")]

# === Step 2. 读取矩阵函数：筛选 A-A 并去除对称冗余 ===
read_AA_matrix <- function(file, bin_map) {
  mat <- read.table(file, col.names = c("bin1", "bin2", "count"))
  
  mat <- mat %>%
    mutate(bin1 = pmin(bin1, bin2),
           bin2 = pmax(bin1, bin2)) %>%
    select(bin1, bin2, count)
  
  # 加入 compartment 注释
  mat$comp1 <- bin_map$compartment[match(mat$bin1, bin_map$bin)]
  mat$comp2 <- bin_map$compartment[match(mat$bin2, bin_map$bin)]
  
  # 仅保留 A-A 区段
  mat <- mat[mat$comp1 == "A" & mat$comp2 == "A", ]
  
  # 生成唯一 key
  mat$key <- paste(mat$bin1, mat$bin2, sep = "_")
  
  # 合并重复 bin 对
  mat_summary <- mat %>%
    group_by(key, bin1, bin2) %>%
    summarise(count = sum(count), .groups = "drop")
  
  return(mat_summary)
}

# === Step 3. 读取 TPS, TPSD, TPSA 合并后矩阵 ===
TPS_mat   <- read_AA_matrix("11-pairs_cool/TPS/matrix100kb-iced.matrix", bin_map)
TPSD_mat  <- read_AA_matrix("11-pairs_cool/TPSD/matrix100kb-iced.matrix", bin_map)
TPSA_mat  <- read_AA_matrix("11-pairs_cool/TPSA/matrix100kb-iced.matrix", bin_map)
##### TPSD vs. TPS
# === Step 4. 合并两个样本的 A-A 互作 count ===
merged <- full_join(TPS_mat, TPSD_mat, by = "key", suffix = c("_TPS", "_TPSD"))

# 如果某组 bin pair 在某一组中不存在，NA → 0
merged$count_TPS[is.na(merged$count_TPS)] <- 0
merged$count_TPSD[is.na(merged$count_TPSD)] <- 0

# === Step 5. 筛选 TPSD 中显著减少的 A-A 互作 ===
AA_down <- merged %>%
  filter(count_TPSD < count_TPS)

# === Step 6. 还原 bin 坐标并输出 bed 文件 ===
AA_down <- merge(AA_down, bin_map, by.x = "bin1_TPS", by.y = "bin")
AA_down <- merge(AA_down, bin_map, by.x = "bin2_TPS", by.y = "bin", suffixes = c("_1", "_2"))

# 输出格式：chr1 start1 end1 chr2 start2 end2 count_TPS count_TPSD
write.table(
  AA_down[, c("chr_1", "start_1", "end_1", "chr_2", "start_2", "end_2", "count_TPS", "count_TPSD")],
  file = "deAA_500kb_DvT.bed",
  sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE
)
##### TPSA vs. TPS

# === Step 4. 合并两个样本的 A-A 互作 count ===
merged <- full_join(TPS_mat, TPSA_mat, by = "key", suffix = c("_TPS", "_TPSA"))

# 如果某组 bin pair 在某一组中不存在，NA → 0
merged$count_TPS[is.na(merged$count_TPS)] <- 0
merged$count_TPSA[is.na(merged$count_TPSA)] <- 0

# === Step 5. 筛选 TPSA 中减弱的 A-A 互作 ===
AA_down <- merged %>%
  filter(count_TPSA < count_TPS)

# === Step 6. 还原 bin 坐标并输出 bed 文件 ===
AA_down <- merge(AA_down, bin_map, by.x = "bin1_TPS", by.y = "bin")
AA_down <- merge(AA_down, bin_map, by.x = "bin2_TPS", by.y = "bin", suffixes = c("_1", "_2"))

# 输出格式：chr1 start1 end1 chr2 start2 end2 count_TPS count_TPSD
write.table(
  AA_down[, c("chr_1", "start_1", "end_1", "chr_2", "start_2", "end_2", "count_TPS", "count_TPSA")],
  file = "deAA_500kb_AvT.bed",
  sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE
)

########## Enhanced B-B (merge, sig_free) ##########

library(dplyr)
# === Step 1. 读取 PC1 注释并添加 bin 编号 ===
pc1 <- read.table("CGme/combine-AvT_ABcom-Top5.txt", col.names = c("chr", "start", "end", "pc1"))#TOP1%,TOP5%,TOP10%
pc1$bin <- seq_len(nrow(pc1)) - 1
pc1$compartment <- ifelse(pc1$pc1 > "A", "A", "B")
bin_map <- pc1[, c("bin", "chr", "start", "end", "compartment")]

# === Step 2. 读取矩阵函数：筛选 B-B 并去除对称冗余 ===
read_BB_matrix <- function(file, bin_map) {
  mat <- read.table(file, col.names = c("bin1", "bin2", "count"))
  
  mat <- mat %>%
    mutate(bin1 = pmin(bin1, bin2),
           bin2 = pmax(bin1, bin2)) %>%
    select(bin1, bin2, count)
  
  # 加入 compartment 注释
  mat$comp1 <- bin_map$compartment[match(mat$bin1, bin_map$bin)]
  mat$comp2 <- bin_map$compartment[match(mat$bin2, bin_map$bin)]
  #print(mat$comp1)
  # 仅保留 B-B 区段
  mat <- mat[mat$comp1 == "B" & mat$comp2 == "B", ]
  
  # 生成唯一 key
  mat$key <- paste(mat$bin1, mat$bin2, sep = "_")
  
  # 合并重复 bin 对
  mat_summary <- mat %>%
    group_by(key, bin1, bin2) %>%
    summarise(count = sum(count), .groups = "drop")
  
  return(mat_summary)
}

# === Step 3. 读取 TPS, TPSD, TPSA 合并后矩阵 ===
TPS_mat   <- read_BB_matrix("11-pairs_cool/TPS/matrix500kb-iced.matrix", bin_map)
TPSD_mat  <- read_BB_matrix("11-pairs_cool/TPSD/matrix500kb-iced.matrix", bin_map)
TPSA_mat  <- read_BB_matrix("11-pairs_cool/TPSA/matrix500kb-iced.matrix", bin_map)

##### TPSD vs. TPS

# === Step 4. 合并两个样本的 B-B 互作 count ===
merged <- full_join(TPS_mat, TPSD_mat, by = "key", suffix = c("_TPS", "_TPSD"))

# 如果某组 bin pair 在某一组中不存在，NA → 0
merged$count_TPS[is.na(merged$count_TPS)] <- 0
merged$count_TPSD[is.na(merged$count_TPSD)] <- 0

# === Step 5. 筛选 TPSD 中增强的 B-B 互作 ===
BB_up <- merged %>%
  filter(count_TPSD > count_TPS)

# === Step 6. 还原 bin 坐标并输出 bed 文件 ===
BB_up <- merge(BB_up, bin_map, by.x = "bin1_TPS", by.y = "bin")
BB_up <- merge(BB_up, bin_map, by.x = "bin2_TPS", by.y = "bin", suffixes = c("_1", "_2"))

# 输出格式：chr1 start1 end1 chr2 start2 end2 count_TPS count_TPSD
write.table(
  BB_up[, c("chr_1", "start_1", "end_1", "chr_2", "start_2", "end_2", "count_TPS", "count_TPSD")],
  file = "enBB_500kb_DvT.bed",
  sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE
)


##### TPSA vs. TPS

# === Step 4. 合并两个样本的 B-B 互作 count ===
merged <- full_join(TPS_mat, TPSA_mat, by = "key", suffix = c("_TPS", "_TPSA"))

# 如果某组 bin pair 在某一组中不存在，NA → 0
merged$count_TPS[is.na(merged$count_TPS)] <- 0
merged$count_TPSA[is.na(merged$count_TPSA)] <- 0

# === Step 5. 筛选 TPSA 中增强的 B-B 互作 ===
BB_up <- merged %>%
  filter(count_TPSA > count_TPS)

# === Step 6. 还原 bin 坐标并输出 bed 文件 ===
BB_up <- merge(BB_up, bin_map, by.x = "bin1_TPS", by.y = "bin")
BB_up <- merge(BB_up, bin_map, by.x = "bin2_TPS", by.y = "bin", suffixes = c("_1", "_2"))

# 输出格式：chr1 start1 end1 chr2 start2 end2 count_TPS count_TPSA
write.table(
  BB_up[, c("chr_1", "start_1", "end_1", "chr_2", "start_2", "end_2", "count_TPS", "count_TPSA")],
  file = "enBB_500kb_AvT.bed",
  sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE
)
###map figure4c plot

# 加载必要的库
library(ggplot2)
library(ggpubr)
library(rstatix)
library(ggnewscale)  # 用于创建多个填充比例尺

# 读取文件列表和数据
#dirs <- list.files(path = "61-combine_boxplot_RPKM_CGme/RPKM")
dd <- read.csv(paste0("combine_boxplot_contact-log/tendency/process_fold-DvT.csv"))
#dd <- read.csv(paste0("combine_boxplot_contact-log/1P/process_fold-DvT.csv"))

# 定义每个group对应的sample顺序和颜色
group_settings <- list(
  "deAA" = list(
    sample_order = c("5%", "10%", "all"),
    my_cols = c("all" = "#6B0808", "10%" = "#B52121", "5%" = "#F7DEDE")
  ),
  "enBB" = list(
    sample_order = c("all", "10%", "5%"),
    my_cols = c("all" = "#08306B", "10%" = "#2171B5", "5%" = "#DEEBF7")
  )
)

# 创建基础ggplot对象
p <- ggplot()

# 为每个group添加单独的图层和填充比例尺
first_group <- TRUE
for(g in unique(dd$group)) {
  if(g %in% names(group_settings)) {
    # 获取当前group的设置
    settings <- group_settings[[g]]
    
    # 筛选当前group的数据
    group_data <- dd[dd$group == g, ]
    
    # 设置样本顺序
    group_data$sample <- factor(group_data$sample, levels = settings$sample_order)
    
    # 为第一个组添加图层
    if(first_group) {
      p <- p + geom_boxplot(
        data = group_data,
        aes(x = sample, y = log2Foldchange, fill = sample),
        position = position_dodge(0.8),
        outlier.shape = NA
      )
      first_group <- FALSE
    } else {
      # 为后续组添加图层前需要使用new_scale_fill()
      p <- p + new_scale_fill() +
        geom_boxplot(
          data = group_data,
          aes(x = sample, y = log2Foldchange, fill = sample),
          position = position_dodge(0.8),
          outlier.shape = NA
        )
    }
    
    # 为当前group设置填充颜色
    p <- p + scale_fill_manual(
      values = settings$my_cols,
      guide = "none",
      limits = settings$sample_order
    )
  }
}

# 设置坐标范围和分面
p <- p + 
  coord_cartesian(ylim = c(-8, 8)) +
  facet_wrap(~group, nrow = 1, scales = "free_x")

# 添加通用设置（已移除subtitle中的P值显示）
p <- p + labs(
    title = "AvT-CGme-tendency on changed A-A/B-B regions",
    x = "", y = "log2(contacts+1)"
  ) +
  theme_bw(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    strip.background = element_rect(fill = "gray90", color = NA),
    panel.grid.major.x = element_blank(),
    legend.position = "none"
  )

# 保存图表
ggsave("combine_boxplot_contact-log/tendency/boxplot_deAA-enBB_500kb_CGme-level_DvT-rnew2.pdf",
       plot = p, width = 4 * length(unique(dd$group)), height = 6.5)




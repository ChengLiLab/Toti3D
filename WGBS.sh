#fig S4C To plot correlation between different omics.
multiBigwigSummary bins -b ./ATAC/EPS_1.bw ./ATAC/EPS_2.bw ./ATAC/TPS_1.bw ./ATAC/TPS_2.bw \
 ./ATAC/TPSA_1.bw ./ATAC/TPSA_2.bw ./ATAC/TPSD_1.bw ./ATAC/TPSD_2.bw \
 ./CTCF/EPS_1.bw ./CTCF/EPS_2.bw ./CTCF/TPS_1.bw ./CTCF/TPS_2.bw \
 ./CTCF/TPSA_1.bw ./CTCF/TPSA_2.bw ./CTCF/TPSD_1.bw ./CTCF/TPSD_2.bw \
 ./M_W_EPS1.bw ./M_W_EPS2.bw ./M_W_TPS1.bw ./M_W_TPS2.bw ./M_W_TPSA1.bw ./M_W_TPSA2.bw ./M_W_TPSD1.bw ./M_W_TPSD2.bw \
 ./PC1/EPS_compartmentoutput.bw ./PC1/TPS_compartmentoutput.bw ./PC1/TPSA_compartmentoutput.bw ./PC1/TPSD_compartmentoutput.bw -bs 100000 -p 8 --labels ATAC_EPS1 ATAC_EPS2 ATAC_TPS1 ATAC_TPS2 ATAC_TPSA1 ATAC_TPSA2 ATAC_TPSD1 ATAC_TPSD2 \
 CTCF_EPS1 CTCF_EPS2 CTCF_TPS1 CTCF_TPS2 CTCF_TPSA1 CTCF_TPSA2 CTCF_TPSD1 CTCF_TPSD2 \
 WGBS_EPS1 WGBS_EPS2 WGBS_TPS1 WGBS_TPS2 WGBS_TPSA1 WGBS_TPSA2 WGBS_TPSD1 WGBS_TPSD2 \
PC1_EPS PC1_TPS PC1_TPSA PC1_TPSD -out all_etda100kb.npz 
 
plotCorrelation \
    -in all_etda100kb.npz  \
    --corMethod pearson --skipZeros \
    --whatToPlot heatmap --colorMap RdYlBu_r --plotNumbers \
    -o all_etda_pearson100kb.pdf   \
    --outFileCorMatrix all_etda_pearson100kb.tab

#fig 2F,S2D To plot mCG level around gene regions.
computeMatrix scale-regions -S M_W_EPS1.bw M_W_EPS2.bw M_W_TPS1.bw M_W_TPS2.bw M_W_TPSA1.bw M_W_TPSA2.bw M_W_TPSD1.bw M_W_TPSD2.bw \
-R gene_regions.bed \
--beforeRegionStartLength 3000 --regionBodyLength 5000 --afterRegionStartLength 3000 --skipZeros \
-o wgbs_generegion_matrix.mat.gz
plotProfile -m wgbs_generegion_matrix.mat.gz -out wgbs_generegion_profile.pdf --yMin 0 --yMax 80
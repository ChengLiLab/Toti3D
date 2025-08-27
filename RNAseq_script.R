library(DESeq2)
library(edgeR)
library(pheatmap)
library(RColorBrewer)
library(ggplot2)
library(Seurat)
library(clusterProfiler)
library(stringr)
library(GeneOverlap)

etda<-read.table('counts.txt')
#Differential analysis of gene expression
metadata<-data.frame(sample=colnames(etda),group=c(rep('EPS',3),rep('TPS',3),rep('TPSA',3),rep('TPSD',3)))
dds<-DESeqDataSetFromMatrix(countData = etda,colData = metadata,design = ~group)
dds1<-DESeq(dds)
restpsa_tps<-results(dds1,contrast = c('group','TPSA','TPS'))
restpsa_tps<-as.data.frame(restpsa_tps)
restpsa_tps<-na.omit(restpsa_tps)
restpsa_tps$sig<-ifelse(restpsa_tps$pvalue<0.05,ifelse(abs(restpsa_tps$log2FoldChange)>1,ifelse(restpsa_tps$log2FoldChange>1,'up','down'),'stable'),'stable')

restpsd_tps<-results(dds1,contrast = c('group','TPSD','TPS'))
restpsd_tps<-as.data.frame(restpsd_tps)
restpsd_tps<-na.omit(restpsd_tps)
restpsd_tps$sig<-ifelse(restpsd_tps$pvalue<0.05,ifelse(abs(restpsd_tps$log2FoldChange)>1,ifelse(restpsd_tps$log2FoldChange>1,'up','down'),'stable'),'stable')

#fig 1F To plot pluripotency and totipotency genes in samples with embryo data as reference.
cpm_etda<-as.data.frame(edgeR::cpm(etda))

load('gse45719_zy_blast.Rdata')
mycol<-colorRampPalette(c('#2165AC','white','#C62E26'))

gene<-c("Tgfbr3","Nrp1","Zfp365","Dazl","Birc3","Dusp14","Egfr","Iqca","Jak2","Lrrc28","Nav2","Nlrp9b","Npm2","Oas1c","Oas1e","Plat","Plekhg1","Slc4a8","Sorbs1","Styk1","Tgfb2","Xlr3a","Xlr3b","Xlr3c","Zfp750","Aff1","Fcgr3","Nav3","Aldoa","Ndrg1","Scd2","Tdgf1","Upp1","Sox2","Pou5f1")

pheatmap(cpm_etda[gene,],
         show_colnames = T,border_color = 'black',cellwidth = 12,cellheight = 12,
         cluster_rows = F,cluster_cols = F,
         fontsize=9,scale = 'row',
         gaps_row = c(28),
         color = mycol(100))

gse45719_zy_blast$cell_type<-factor(gse45719_zy_blast$cell_type,levels = c('zygote','early2cell','mid2cell','late2cell','4cell','8cell','16cell','blastocyst'))

DotPlot(gse45719_zy_blast,group.by='cell_type',features = rev(gene)
)+coord_flip()+
  scale_color_gradientn(colours = c("#5891bf","white","#aa3538"))+
  labs(x=NULL,y=NULL)+
  theme(panel.grid = element_blank(),axis.text.x = element_text(angle=90,hjust = 1,vjust=0.5))

#fig 1G, fig S1F Gene enrichment analysis. The same applies to other samples
res_tpsa_tps_up<-rownames(res_tpsa_tps[res_tpsa_tps_up$sig=='up',])
tpsa_tps_upgo <- bitr(res_tpsa_tps_up, fromType = "SYMBOL", toType = "ENTREZID", 
            OrgDb = 'org.Mm.eg.db')

tpsa_tps_upgo <- enrichGO(gene = tpsa_tps_upgo$ENTREZID, 
               OrgDb = 'org.Mm.eg.db', 
               keyType = "ENTREZID", 
               ont = "ALL", 
               pAdjustMethod = "BH",
               pvalueCutoff = 0.05,
               qvalueCutoff = 0.2,
               readable = T 
)

df = tpsa_tps_upgo@result

df$logP = -log10(df$pvalue)
df=df[order(df$logP,decreasing = T),]
df<-df[df$Description%in%c('regulation of inflammatory response',
'cellular response to interferon−alpha',
'membrane depolarization',
'tissue remodeling',
'Wnt signaling pathway',
'response to toxic substance',
'mesenchyme development',
'regeneration',
'cell fate commitment',
'wound healing'),]
df$nice_description = stringr::str_wrap(gsub("_"," ",df$Description), width = 50)

ggplot(df, aes(x=reorder(nice_description, logP), y=logP)) + 
  geom_bar(stat="identity", fill="#7fc97f") + 
  xlab("Pathway names") +
  ylab("-log10(Pvalue)") +
  scale_y_continuous(expand=c(0,0)) + coord_flip() + 
  theme_bw() +
  theme(plot.title = element_text(size = 15,hjust = 0.5), 
        axis.text = element_text(size = 12),
        axis.ticks.y=element_blank(), 
        panel.grid = element_blank()) + 
  ggtitle("") 

#fig 1E To plot the overlap of differentially expressed genes obtained from the two treatments.
restpsa_tps_up<-restpsa_tps[restpsa_tps$sig=='up',]
restpsa_tps_down<-restpsa_tps[restpsa_tps$sig=='down',]
restpsd_tps_up<-restpsd_tps[restpsd_tps$sig=='up',]
restpsd_tps_down<-restpsd_tps[restpsd_tps$sig=='down',]
length(intersect(rownames(restpsa_tps_up),rownames(restpsd_tps_up)))#663
length(intersect(rownames(restpsa_tps_down),rownames(restpsd_tps_down)))#752


go.obj <- newGeneOverlap(rownames(restpsa_tps_up),
                         rownames(restpsd_tps_up),
                         genome.size=20000)
go.obj
go.obj <- testGeneOverlap(go.obj)
go.obj

go.obj2 <- newGeneOverlap(rownames(restpsa_tps_down),
                         rownames(restpsd_tps_down),
                         genome.size=20000)
go.obj2
go.obj2 <- testGeneOverlap(go.obj2)
go.obj2

library(ggvenn)

a <- list(`restpsa_tps_up` = rownames(restpsa_tps_up),
          `restpsd_tps_up` = rownames(restpsd_tps_up))

opar <- par(family = "Roboto Condensed")
ggvenn(a,fill_color=c("#FEE0D2","#FB6A4A"),fill_alpha = .7,stroke_linetype = "longdash",set_name_size = 8,
      text_size=5) 

a <- list(`restpsa_tps_down` = rownames(restpsa_tps_down),
          `restpsd_tps_down` = rownames(restpsd_tps_down))

opar <- par(family = "Roboto Condensed")
ggvenn(a,fill_color=c("#FEE0D2","#FB6A4A"),fill_alpha = .7,stroke_linetype = "longdash",set_name_size = 8,
      text_size=5) 

#fig S1D,E Volcano plot. The same applies to other samples
ggplot(
  restpsd_tps, aes(x = log2FoldChange, y = -log10(pvalue), colour=sig)) +
  geom_point(alpha=1, size=1.5) +
  scale_color_manual(values=c("#546de5","#d2dae2","#ff4757"))+
  geom_point(data=restpsd_tps[c('Sox2','Pou5f1','Upp1','Tdgf1','Tgfbr3','Nrp1','Zfp365'),],aes(x = log2FoldChange, y = -log10(pvalue)),colour="black",size=1.5)+
  geom_vline(xintercept=c(-1,1),lty=3,col="black",lwd=0.8) +
  geom_hline(yintercept = -log10(0.05),lty=3,col="black",lwd=0.8) +
  labs(x="log2(fold change)",y="-log10 (p-value)")+   
  theme_bw()+   
  theme(panel.grid = element_blank())+  
  theme(plot.title = element_text(hjust = 0.5,size=24), 
        legend.position="bottom", 
        legend.title = element_blank(),
        legend.text=element_text(size=18),
        legend.key.size = unit(1, 'cm'),
        legend.background = element_rect(fill="gray90", linetype="solid",colour ="gray"),
        axis.title.x =element_text(size=18), 
        axis.title.y=element_text(size=18),
        axis.text=element_text(size=14,face = "bold"),
  )+
  geom_label_repel(data = restpsd_tps[c('Sox2','Pou5f1','Upp1','Tdgf1','Tgfbr3','Nrp1','Zfp365'),], 
                   aes(x = log2FoldChange, y = -log10(pvalue), label = gene),
                   size = 4,color="black",
                   box.padding = unit(0.4, "lines"), 
                   segment.color = "black",   
                   segment.size = 0.4
  )

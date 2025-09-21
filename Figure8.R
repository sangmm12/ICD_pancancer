


setwd('~/ICD')
library(qs)
library(Seurat)
HNSC = readRDS("~/ICD/data.rds")

library(scRNAtoolVis)

HNSC$group = ifelse(HNSC@assays$RNA@counts['NT5E',]==0,'NT5E-','NT5E+')

Idents(HNSC) = HNSC@meta.data$cell_type


all_markers = data.frame()
for (cell in unique(HNSC@meta.data$cell_type)) {
  subset_obj = subset(HNSC, subset = cell_type == cell)
  markers = FindMarkers(subset_obj, 
                        ident.1 = "NT5E+", 
                        ident.2 = "NT5E-", 
                        group.by = "group",
                        min.pct = 0.1,
                        test.use = "MAST",
                        logfc.threshold = 0)
  markers = cbind(data.frame(gene=rownames(markers),cluster=rep(cell,length(markers[,1]))),markers)
  all_markers = rbind(all_markers,markers)
}

write.csv(all_markers[which(abs(all_markers$avg_log2FC)>=0.5&all_markers$p_val<0.05),],'out.csv')





p = jjVolcano(diffData=all_markers,
              cluster.order = sort(unique(all_markers$cluster)),
              log2FC.cutoff=0.25,
              pSize = 1,
              pvalue.cutoff = 0.05,
              base_size = 20,
              celltypeSize=5,
              tile.col = jjAnno::useMyCol("paired",n = 12), 
              topGeneN=3)


pdf('express diff.pdf',width=20)
print(p)
dev.off()

# 先确定聚类数量
cluster_count <- length(unique(all_markers$cluster))

# 生成匹配数量的颜色
tile_colors <- corrplot::COL2('PiYG', cluster_count + 3)  # 确保有足够的颜色

p = jjVolcano(
  diffData = all_markers,
  cluster.order = sort(unique(all_markers$cluster)),
  log2FC.cutoff = 0.25,
  pSize = 3.5,
  pvalue.cutoff = 0.05,
  base_size = 20,
  celltypeSize = 8,  # 增大细胞类型标签大小（从5调整为8）
  tile.col = tile_colors[1:cluster_count],  # 精确匹配聚类数量
  topGeneN = 3,
  fontface = 'italic',
  legend.position = c(0.8, 0.2),
  flip = TRUE
)

pdf('express diff_1.pdf', width = 20)
print(p)
dev.off()



















setwd('~/projects/LDLR/single cell/placenta')

out_merge = qread('seurat_early.qs')

gene_exp = as.data.frame(t(read.csv('~/projects/LDLR/data/merge.csv',header=T,row.names = 1))) %>%
  select(c(read.csv('~/projects/LDLR/limma/limma_UP.csv')[,2],read.csv('~/projects/LDLR/limma/limma_Down.csv')[,2])) %>%
  mutate(SampleName = rownames(.))
gene_list = colnames(gene_exp)[-ncol(gene_exp)]

final_sheet = rbind(as.data.frame(out_merge@assays$RNA@counts[which(rownames(out_merge@assays$RNA@counts)%in%gene_list),]),t(data.frame(cell_type=out_merge$cell_type)))

final_out = data.frame()

for(i in unique(as.character(final_sheet[22,])))
{
  temp = as.data.frame(t(final_sheet[,which(final_sheet[22,] == i)]))
  temp = temp[,-ncol(temp)]
  temp = as.data.frame(lapply(temp,function(x){length(which(x!="0"))/length(x)}))
  rownames(temp) = i
  final_out = rbind(final_out,temp)
}


pdf('out.pdf',width=10,height=8)
pheatmap::pheatmap(final_out,
                   breaks = seq(0,1,0.001),
                   cluster_rows = F,
                   cellwidth = 15,
                   cellheight = 15,
                   border_color = 'black',
                   cluster_cols = F,
                   color = colorRampPalette(c('white','orange2'))(1000))
dev.off()

pdf('cell_cluster.pdf',width=7,height=5)
DimPlot(out_merge,reduction='umap') + scale_color_manual(values = c("#2c3e50", "#3498db", "#2ecc71", "#e74c3c", "#f39c12",
                                                                    "#9b59b6", "#34495e", "#27ae60", "#e67e22", "#8e44ad",
                                                                    "#2980b9", "#c0392b", "#7f8c8d"))
dev.off()
















rm(list=ls())

setwd('~/ICD')

library(enrichplot)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
library(dplyr)


# 处理上调基因
deg_up <- read.csv('~/ICD/out.csv', header = TRUE, row.names = 1) %>%
  dplyr::filter(avg_log2FC > 0) %>%
  dplyr::select(gene, cluster)
gid = bitr(deg_up$gene, 
           'SYMBOL', 'ENTREZID', 
           OrgDb= 'org.Hs.eg.db')
deg_up = na.omit(full_join(deg_up, gid, by=c('gene' = 'SYMBOL')))

# 上调基因GO分析 - 同时增加高度和宽度
x = compareCluster(ENTREZID ~ cluster, data = deg_up, fun='enrichGO', 
                   OrgDb = 'org.Hs.eg.db', keyType = 'ENTREZID', ont="BP")
write.csv(x,file="DEGs_GO_up.csv")
pdf("DEGs_GO_up.pdf",height=16,width=12)  # 宽度从8增加到12，高度增加到16
print(dotplot(x, label_format=40) + theme(axis.text.x = element_text(angle=45, hjust=1)))
dev.off()

# 上调基因KEGG分析 - 同时增加高度和宽度
x = compareCluster(ENTREZID ~ cluster, data = deg_up, fun='enrichKEGG', 
                   organism="hsa", pvalueCutoff=0.05)
write.csv(x,file="DEGs_KEGG_up.csv")
pdf("DEGs_KEGG_up.pdf",height=14,width=12)  # 宽度从8增加到12，高度增加到14
dotplot(x, label_format=40) + theme(axis.text.x = element_text(angle=45, hjust=1))
dev.off()

# 处理下调基因
deg_down <- read.csv('~/HNSC/s/data/out.csv', header = TRUE, row.names = 1) %>%
  dplyr::filter(avg_log2FC < 0) %>%
  dplyr::select(gene, cluster)
gid = bitr(deg_down$gene,  # 确保使用deg_down
           'SYMBOL', 'ENTREZID', 
           OrgDb= 'org.Hs.eg.db')
deg_down = na.omit(full_join(deg_down, gid, by=c('gene' = 'SYMBOL')))

# 下调基因GO分析 - 同时增加高度和宽度
x = compareCluster(ENTREZID ~ cluster, data = deg_down, fun='enrichGO', 
                   OrgDb = 'org.Hs.eg.db', keyType = 'ENTREZID', ont="BP")
write.csv(x,file="DEGs_GO_down.csv")
pdf("DEGs_GO_down.pdf",height=18,width=12)  # 宽度从8增加到12，高度增加到18
dotplot(x, label_format=40) + theme(axis.text.x = element_text(angle=45, hjust=1))
dev.off()

# 下调基因KEGG分析 - 同时增加高度和宽度
x = compareCluster(ENTREZID ~ cluster, data = deg_down, fun='enrichKEGG', 
                   organism="hsa", pvalueCutoff=0.05)
write.csv(x,file="DEGs_KEGG_down.csv")
pdf("DEGs_KEGG_down.pdf",height=16,width=12)  # 宽度从8增加到12，高度增加到16
dotplot(x, label_format=40) + theme(axis.text.x = element_text(angle=45, hjust=1))
dev.off()



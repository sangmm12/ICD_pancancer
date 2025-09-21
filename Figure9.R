


setwd('~/ICD/chat_1')

library(qs)
library(CellChat)
library(Seurat)

HNSC = readRDS('~/ICD/data.rds')
HNSC$group = ifelse(HNSC@assays$RNA@counts['NT5E',]==0,'NT5E-','NT5E+')
Idents(HNSC) = HNSC$cell_type



cell_result = function(temp)
{
  cellchat <- createCellChat(object = temp)
  CellChatDB <- CellChatDB.human
  cellchat@DB <- subsetDB(CellChatDB, search = "Secreted Signaling")
  cellchat = cellchat %>%
    subsetData() %>%
    identifyOverExpressedGenes() %>%
    identifyOverExpressedInteractions() %>%
    projectData(., PPI.human) %>%
    computeCommunProb() %>%
    filterCommunication(.,min.cells = 10) %>%
    computeCommunProbPathway() %>%
    aggregateNet()
  return(cellchat)
}


# 
# 
# 
temp_HNSC_High = cell_result(subset(HNSC, subset = group=='NT5E+'))
temp_HNSC_Low = cell_result(subset(HNSC, subset = group=='NT5E-'))





# 1. 查看当前工作目录（确认路径正确，与 setwd 一致）
cat("当前工作目录：", getwd(), "\n")  # 应输出 ~/HNSC/s/chat

# 2. 创建 rds 文件夹（recursive=TRUE 允许创建多级目录，此处单级也适用）
dir.create(
  path = "rds",  # 文件夹名，会在当前工作目录下创建
  recursive = TRUE,  # 若上级目录不存在也能创建（此处可选，但加上更稳妥）
  showWarnings = FALSE  # 若文件夹已存在，不显示警告信息
)

# 3. 验证文件夹是否创建成功
if (dir.exists("rds")) {
  cat("rds 文件夹创建成功！\n")
} else {
  stop("rds 文件夹创建失败，请检查当前目录权限（是否有写入权限）")
}
saveRDS(temp_HNSC_High,file='rds/high_cellchat.Rds')
saveRDS(temp_HNSC_Low,file='rds/low_cellchat.Rds')


temp_HNSC_High = readRDS('rds/high_cellchat.Rds')
temp_HNSC_Low = readRDS('rds/low_cellchat.Rds')


p1=netVisual_circle(title.name = 'NT5E+',temp_HNSC_High@net$count, vertex.weight = as.numeric(table(temp_HNSC_High@idents)), weight.scale = T, label.edge= F, vertex.label.cex = 0.75) # 信号通路
p2=netVisual_circle(title.name = 'NT5E-',temp_HNSC_Low@net$count, vertex.weight = as.numeric(table(temp_HNSC_Low@idents)), weight.scale = T, label.edge= F, vertex.label.cex = 0.75) # 信号通路

pdf('cellchat_circle_count.pdf',height=7)
cowplot::plot_grid(p1,p2,labels = c('Count',''))
dev.off()




p1=netVisual_circle(title.name = 'NT5E+',temp_HNSC_High@net$weight, vertex.weight = as.numeric(table(temp_HNSC_High@idents)), weight.scale = T, label.edge= F, vertex.label.cex = 0.75) # 信号通路
p2=netVisual_circle(title.name = 'NT5E-',temp_HNSC_Low@net$weight, vertex.weight = as.numeric(table(temp_HNSC_Low@idents)), weight.scale = T, label.edge= F, vertex.label.cex = 0.75) # 信号通路

pdf('cellchat_circle_weight.pdf',height=7)
cowplot::plot_grid(p1,p2,labels = c('Weight',''))
dev.off()

p1=netVisual_heatmap(temp_HNSC_Low,measure = "count")
p2=netVisual_heatmap(temp_HNSC_Low,measure = "weight")

pdf('cellchat_circle_net_low.pdf',height=4)
par(mfrow = c(1,2), xpd=TRUE)
p1+p2
p = recordPlot()
print(p)
dev.off()






p1=netVisual_heatmap(temp_HNSC_High,measure = "count")
p2=netVisual_heatmap(temp_HNSC_High,measure = "weight")

pdf('cellchat_circle_net_high.pdf',height=4)
par(mfrow = c(1,2), xpd=TRUE)
p1+p2
p = recordPlot()
print(p)
dev.off()



cco.list = list(High=temp_HNSC_High, Low=temp_HNSC_Low)
cellchat = mergeCellChat(cco.list, add.names = names(cco.list), cell.prefix = TRUE)




gg1 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "count",color.use=c('skyblue','orange'))
gg2 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "weight",color.use=c('skyblue','orange'))
p <- gg1 + gg2
ggsave("count_strength.pdf", p, width = 5, height = 4)



p1 = netVisual_heatmap(cellchat,color.heatmap = c("white", "#b2182b"))
p2 = netVisual_heatmap(cellchat, measure = "weight",color.heatmap = c("white", "#b2182b"))

pdf('cellchat_circle_net.pdf',height=3.7)
par(mfrow = c(1,2), xpd=TRUE)
p1+p2
p = recordPlot()
print(p)
dev.off()





p1 = rankNet(cellchat, mode = "comparison", stacked = T, do.stat = TRUE,color.use=c('skyblue1','orange1'))
p2 = rankNet(cellchat, mode = "comparison", stacked = F, do.stat = TRUE,color.use=c('skyblue1','orange1'))
p = p1 + p2
ggsave("Compare_pathway_strengh.pdf", p, width = 10, height = 6)




for(i in levels(cellchat@idents$joint))
{
  p = netVisual_bubble(cellchat,color.heatmap=c('viridis'), sources.use = c(i), targets.use = c(1,2,3,4,5,6,7,8,9,10,11,12),  comparison = c(1, 2), angle.x = 45,color.text=c('skyblue1','orange1'))
  ggsave(paste0("mult/cell_bubble/",i,".pdf"), p, width = 7, height = 6)
}


p = netVisual_bubble(cellchat,color.heatmap=c('viridis'), sources.use = seq(1:length(levels(cellchat@idents$joint))), targets.use = seq(1:length(levels(cellchat@idents$joint))),  comparison = c(1, 2), angle.x = 45,color.text=c('skyblue1','orange1'))
ggsave("Compare_bubble.pdf", p, width = 40, height = 40)
dev.off()






















# 获取所有细胞类型
cell_types <- levels(cellchat@idents$joint)
num_types <- length(cell_types)

i  <- "Mast"

# 为每个源细胞类型绘制针对所有目标细胞类型的气泡图
for (i in cell_types) {
  # 绘制气泡图，移除不支持的x.names.rot参数
  p <- netVisual_bubble(
    cellchat,
    color.heatmap = c('viridis'),
    sources.use = c(i),
    targets.use = cell_types,  # 使用实际细胞类型名称而非索引
    comparison = c(1, 2),
    angle.x = 45,  # 该参数可能控制标签角度，如果也不支持可一并移除
    color.text = c('skyblue1', 'orange1')
  )
  
  # 进一步调整主题，确保横坐标标签清晰显示
  p <- p + 
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 10),
      plot.margin = margin(t = 10, r = 10, b = 50, l = 10)  # 增加底部边距防止标签被截断
    )
  
  # 保存图形
  ggsave(
    paste0("mult/cell_bubble/source_", i, ".pdf"), 
    p, 
    width = 10, 
    height = 9,
    device = "pdf"
  )
}



# 绘制所有细胞类型之间的比较图
p_all <- netVisual_bubble(
  cellchat,
  color.heatmap = c('viridis'),
  sources.use = cell_types,  # 使用实际细胞类型名称
  targets.use = cell_types,   # 使用实际细胞类型名称
  comparison = c(1, 2),
  angle.x = 45,  # 同样，若不支持可移除
  color.text = c('skyblue1', 'orange1')
)

# 调整整体比较图的主题
p_all <- p_all +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8),
    plot.margin = margin(t = 10, r = 10, b = 50, l = 50)
  )

# 保存整体比较图
ggsave(
  "Compare_bubble.pdf", 
  p_all, 
  width = 40, 
  height = 40,
  device = "pdf"
)


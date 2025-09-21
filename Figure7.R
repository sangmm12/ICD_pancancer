
library(data.table)
##########ann
library(neuralnet)
library(dplyr)


setwd("~/ICD/veen")

library(neuralnet)
library(dplyr)
library(Boruta)
library(survival)
library(randomForestSRC)
library(survival)
library(e1071)
library(xgboost)
library(Matrix)
library(xgboostExplainer)
library(timeROC)
library(survminer)
library(ggplot2)


Fun <- function(x){
  return ((x - min(x))/(max(x)-min(x)))
}


library(data.table)
lassodata <- fread(paste("~/ICD/Lasso/out.txt",sep=''))
lassodata <- as.data.frame(lassodata)
rownames(lassodata) <- lassodata$Gene
lassodata <- lassodata[,-1]
lassodata <- t(lassodata)

tumor_list <- colnames(lassodata)


genelist <- c("ATG5", "BAX", "CALR", "CASP1", "CASP8", "CD4", "CD8A", "CD8B", 
              "CXCR3", "EIF2AK3", "ENTPD1", "FOXP3", "HMGB1", "HSP90AA1", 
              "IFNA1", "IFNB1", "IFNG", "IFNGR1", "IL10", "IL17A", "IL17RA", 
              "IL1B", "IL1R1", "IL6", "LY96", "MYD88", "NLRP3", "NT5E", 
              "P2RX7", "PDIA3", "PIK3CA", "PRF1", "TLR4", "TNF")


for(sample_name in tumor_list)
{
  all_sur_data = read.csv('~/ICD/data/survival.csv',header=T,check.names=F)
  
  all_sur_data = all_sur_data[grep(sample_name,all_sur_data$CODE),]
  all_sur_data = subset(all_sur_data,select = -c(CODE))
  
  
  
  #########  EXP
  my_data = fread(paste("/home/gejia/TCGAdata/TCGA_TPM/",sample_name,".txt",sep=''))
  my_data <- as.data.frame(my_data)
  my_data <- my_data[match(genelist,my_data$Tag),]
  my_data <- t(my_data)
  colnames(my_data) <- my_data[1,]
  my_data <- my_data[-1,]
  gene_exp <- data.frame(SampleName=rownames(my_data),my_data)
  gene_exp <- as.data.frame(gene_exp)
  
  
  
  mixed = merge(gene_exp, all_sur_data, by = "SampleName")
  mixed = na.omit(mixed)
  
  
  sample = mixed$SampleName
  mixed= subset(mixed, select = -c(SampleName))
  rownames(mixed) = sample
  
  mixed <- as.data.frame(unclass(mixed), stringsAsFactors = TRUE) #convert all characters to factors
  
  sapply(df, class)
  
  
  if(sample_name=="TGCT")
  {
    RF_order$RF <- rep(0, times=9)
    print(sample_name)
  }else
  {
    p.obj <- rfsrc(Surv(Time,Status)~.,data = mixed,
                   mtry=3,
                   nodesize=5,
                   ntree=2000,
                   tree.err = TRUE,
                   importance = TRUE
    )
    out.rf <- var.select(object=p.obj,conservative = "high",)
    RF_order <- data.frame(RF=Fun(out.rf$varselect$vimp),gene=rownames(out.rf$varselect))
    
    data = as.data.frame(apply(mixed[,-c(ncol(mixed),ncol(mixed)-1)],2,function(x) as.numeric(as.character(x))))
    data = cbind(status=mixed$Status,data)
    source("~/ICD/T cell daima/msvmRFE.R")
    nfold = 10
    nrows = nrow(data)
    folds = rep(1:nfold, len=nrows)[sample(nrows)]
    folds = lapply(1:nfold, function(x) which(folds == x))
    
    results = lapply(folds, svmRFE.wrap, data, k=10, halve.above=100)
    top.features = WriteFeatures(results, data, save=F)
    SVM_order <- data.frame(SVM=Fun(length(top.features$AvgRank)-top.features$AvgRank),gene=top.features$FeatureName)
    
  }
  ##############RF
  
  
  ##############SVM
  
  rownames(SVM_order) <- SVM_order$gene
  rownames(RF_order) <- RF_order$gene
  
  temp1 <- SVM_order[match(genelist,rownames(SVM_order)),]
  temp2 <- RF_order[match(genelist,rownames(RF_order)),]
  
  
  if(sample_name=="ACC")
  {
    final1 = temp1
    final2 = temp2
  }else
  {
    final1 = data.frame(final1[,-ncol(final1)], temp1)
    final2 = data.frame(final2[,-ncol(final2)],temp2)
  }
  
}



SVMdata <- final1[,-ncol(final1)]
colnames(SVMdata) <- tumor_list
RFdata <- final2[,-ncol(final2)]
colnames(RFdata) <-tumor_list

save(SVMdata,RFdata,lassodata, file = "data3.rda")
#load("data3.rda")


library(VennDiagram)
i=1
for(i in 1:length(tumor_list)){
  
  tumor = tumor_list[i]
  lasso1 = rownames(lassodata)[lassodata[,i]> 0]
  RF1 = rownames(RFdata)[RFdata[,i]> 0.25]
  SVM1 = rownames(SVMdata)[SVMdata[,i]> 0.25]
  
  venn.diagram(list(Lasso=lasso1,SVM_RFE=SVM1,RF=RF1), 
               fill=c("#67BF5C" ,"#ED665D","#AD8BC9"),#"#729ECE","#FF9E4A",
               alpha=c(0.5,0.5,0.5), 
               col = c("#67BF5C" ,"#ED665D","#AD8BC9"),#"#729ECE","#FF9E4A",
               cex=1,
               # cat.pos = 10,
               cat.pos = c(180,180,180),
               cat.dist = c(0.03,0.01,0.05),
               
               cat.fontface=4, 
               # fontfamily=1,
               filename =paste(tumor,".tiff",sep=''),
               height = 1600, 
               width = 1600, resolution = 500)
  
  print(tumor)
  print(names(which(table(c(lasso1,SVM1,RF1))==3)))
  
  
}



library(ggvenn)
surfenzu <- "OS"
out_put_list <- c()

for(i in 1:length(tumor_list)){
  tumor = tumor_list[i]
  lasso1 = rownames(lassodata)[lassodata[,i]> 0]
  RF1 = rownames(RFdata)[RFdata[,i]> 0.25]
  SVM1 = rownames(SVMdata)[SVMdata[,i]> 0.25]
  
  
  p = ggvenn(
    list(Lasso=lasso1,SVM_RFE=SVM1,RF=RF1),
    fill_color=c("#67BF5C" ,"#ED665D","#AD8BC9"),
    columns = c("Lasso", "SVM_RFE", "RF"),
    show_percentage=F,
    stroke_size = 0.5
  )
  
  eval(parse(text = paste0(tumor_list[i],'= p')))
  out_put_list <- append(out_put_list,tumor_list[i])
  
  print(tumor)
  print(names(which(table(c(lasso1,SVM1,RF1))==3)))
}

pdf(paste0(surfenzu,'_out.pdf'),width=20,height=16)
eval(parse(text = paste('print(cowplot::plot_grid(',paste(out_put_list, collapse = ","),', ncol=4,labels=out_put_list,label_size=40))',sep='')))
dev.off()
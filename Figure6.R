setwd("~/Pan cancer ICD/tide")


cancer <- c("UCEC")
library(data.table)
dat <- fread(paste("~/ICD/TIDE/data/UCEC.csv",sep=''),fill = TRUE,header = T)
dat <- as.data.frame(dat)
dat <- dat[,c(1,4)]

cluster <- fread(paste("~/ICD/data/risk_1.csv",sep=''),header =F)
cluster <- as.data.frame(cluster)

all_name <- names(which(table(c(dat$Patient,cluster$V1))==2))

dat_tide <- dat[match(all_name,dat$Patient),]
dat_cluster <- cluster[match(all_name,cluster$V1),]

dat <- data.frame(rep(cancer, times=nrow(dat_tide)),dat_cluster$V2, dat_tide$TIDE)

colnames(dat) <- c("Gene","Group","value")

dat$Group <- factor(dat$Group,levels=c("High","Low"))

xxxx <- matrix(unique(dat[,1])) #colname

temp_length <- length(xxxx)*2

library(ggpubr)

pdf(paste(cancer,"_tidehc.pdf",sep=''),width=temp_length/2.5+3,height = 6)
p <- ggviolin(dat, x="Group", y="value", fill = "Group", 
              xlab="", ylab="TIDE",
              palette=c("FA7F6F"),
              legend.title="Risk",
              add = "boxplot", add.params = list(fill="white"))+ 
  stat_compare_means(aes(group = Group), label = "p.format",method = "anova")


print(p)
dev.off()























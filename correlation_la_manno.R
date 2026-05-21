PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = ".")

##progenitors
library(Matrix)
library(Seurat)
library(ggsci)
library(pheatmap)
library(RColorBrewer)
set.seed(20230518)

sample.integrated <- readRDS(file.path(PROJECT_DIR, "output", "sample.integrated_progenitors_newbatch_celltypes_251129_new.rds"))
Idents(sample.integrated) <- "dataset"
levels(sample.integrated)
vivo <- subset(sample.integrated,idents=c("La_manno"))
head(vivo)
Idents(vivo) <- "celltypes_251129_new"
levels(vivo)
DEG <- FindAllMarkers(vivo,group.by = 'celltypes_251129_new')
DEG <- dplyr::filter(DEG,DEG$p_val_adj<0.05&DEG$avg_log2FC>0)

data <- sample.integrated
table(data$sample)
table(data$newbatch)
alldata.list <- SplitObject(data, split.by = "newbatch")
alldata.list <- lapply(X = alldata.list, FUN = function(x) {
  DefaultAssay(x)="RNA"
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst",
                            nfeatures = 2000)
})

all_sample.anchors <- FindIntegrationAnchors(object.list = alldata.list , dims = 1:20,anchor.features = 5000)
all_sample.combined <- IntegrateData(anchorset = all_sample.anchors,features = unique(DEG$gene))

DefaultAssay(all_sample.combined) <- 'integrated'
all_sample.combined <- FindVariableFeatures(all_sample.combined,nfeatures = 10000)
all_sample.combined <- ScaleData(all_sample.combined)
aver <- AverageExpression(all_sample.combined,group.by = 'celltypes_251129_new',slot = 'scale.data')
exp <- data.frame(aver$integrated)

num=names(tail(sort(apply(exp, 1, sd)),10000))
num <- match(num,rownames(exp))
exp <- exp[num,]
exp <- data.frame(exp)
exp <- cor(exp, method= "spearman")

saveRDS(exp,file.path(PROJECT_DIR, "output", "exp_progenitors_la_manno_correlations_251203.rds"))

saveRDS(all_sample.combined,file.path(PROJECT_DIR, "output", "all_sample.combined_progenitors_251203.rds"))

##neurons
library(Matrix)
library(Seurat)
library(ggsci)
library(pheatmap)
library(RColorBrewer)
set.seed(20230518)

sample.integrated <- readRDS(file.path(PROJECT_DIR, "output", "sample.integrated_neurons_newbatch_celltypes_251129_new.rds"))
Idents(sample.integrated) <- "dataset"
levels(sample.integrated)
vivo <- subset(sample.integrated,idents=c("La_manno"))
head(vivo)
Idents(vivo) <- "celltypes_251129_new"
levels(vivo)
DEG <- FindAllMarkers(vivo,group.by = 'celltypes_251129_new')
DEG <- dplyr::filter(DEG,DEG$p_val_adj<0.05&DEG$avg_log2FC>0)

data <- sample.integrated
table(data$sample)
table(data$newbatch)
alldata.list <- SplitObject(data, split.by = "newbatch")
alldata.list <- lapply(X = alldata.list, FUN = function(x) {
  DefaultAssay(x)="RNA"
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst",
                            nfeatures = 2000)
})

all_sample.anchors <- FindIntegrationAnchors(object.list = alldata.list , dims = 1:20,anchor.features = 5000)
all_sample.combined <- IntegrateData(anchorset = all_sample.anchors,features = unique(DEG$gene))

DefaultAssay(all_sample.combined) <- 'integrated'
all_sample.combined <- FindVariableFeatures(all_sample.combined,nfeatures = 10000)
all_sample.combined <- ScaleData(all_sample.combined)
aver <- AverageExpression(all_sample.combined,group.by = 'celltypes_251129_new',slot = 'scale.data')
exp <- data.frame(aver$integrated)

num=names(tail(sort(apply(exp, 1, sd)),10000))
num <- match(num,rownames(exp))
exp <- exp[num,]
exp <- data.frame(exp)
exp <- cor(exp, method= "spearman")

saveRDS(exp,file.path(PROJECT_DIR, "output", "exp_neurons_la_manno_correlations_251203.rds"))

saveRDS(all_sample.combined,file.path(PROJECT_DIR, "output", "all_sample.combined_neurons_251203.rds"))

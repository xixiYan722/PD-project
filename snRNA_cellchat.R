PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = ".")

library(Seurat)
library(CellChat)
library(patchwork)
library(tidyverse)




sobj <- readRDS(file.path(PROJECT_DIR, "data", "allcelltypes_0803_jiangjing.rds"))
sobj[["RNA"]] <- JoinLayers(sobj[["RNA"]])

Idents(sobj) <- "orig.ident"
new.cluster.ids = sub("^rat", "", sub("_[A-Z]$", "", levels(sobj)))
names(new.cluster.ids) <- levels(sobj)
sobj <- RenameIdents(sobj, new.cluster.ids)
sobj$timepoint <- Idents(sobj)
sobj$cellchat_celltypes_stages <- paste(sobj$cellchat_celltypes,sobj$timepoint,  sep = "_")
saveRDS(sobj,file.path(PROJECT_DIR, "data", "allcelltypes_0804_jiangjing_stages.rds"))

Idents(sobj) <- "cellchat_celltypes"
sobj <- subset(sobj, idents=c("human_Astrocyte 1","human_DA progenitor 1", "human_DA1",
                              "human_DA2", "human_Oligodendrocytes", "human_VLMC", "rat_D1-SPN", "rat_D2-SPN",
                              "rat_GABA-5", "rat_GABA-6", "rat_Cholinergic", "rat_VLMC", "rat_Endothelial",
                              "rat_Astrocyte","rat_Microglia","rat_Oligodendrocyte"))
expr <- LayerData(sobj, assay="RNA", layer = "counts")
dim(expr)
md <- sobj@meta.data
cellchat <- createCellChat(object = expr, meta = md, group.by = "cellchat_celltypes_stages")

groupSize <- as.numeric(table(cellchat@idents)) # Number of cells in each cell group

# Use CellChatDB.human for data
CellChatDB <- CellChatDB.human

# Show database categories
cat("Showing database categories for CellChatDB\n")
print(showDatabaseCategory(CellChatDB))

# Use the entire CellChatDB for analysis
CellChatDB.use <- CellChatDB
cellchat@DB <- CellChatDB.use

cellchat <- subsetData(cellchat)

cellchat <- identifyOverExpressedGenes(cellchat,thresh.p=0.1,thresh.pc=0.05)
cellchat <- identifyOverExpressedInteractions(cellchat)


# Set future globals max size to 3 GiB
# Set the maximum size for exported globals to 400 GiB.

cellchat <- computeCommunProb(cellchat, type = "thresholdedMean",k.min = 5,nboot = 100, trim = 0.1)
cellchat <- filterCommunication(cellchat, min.cells = 2)
df.net <- subsetCommunication(cellchat)

input_stage <- "subset_celltypes_new_250804"

saveRDS(df.net, file = paste0(file.path(PROJECT_DIR, "output", "df.net_"), input_stage, ".rds"))
saveRDS(cellchat, file = paste0(file.path(PROJECT_DIR, "output", "cellchat_snRNA_"), input_stage, ".rds"))

cat("Finished analysis for stage:", input_stage, "\n")


cellchat <- computeCommunProbPathway(cellchat)
df.netp <- subsetCommunication(cellchat, slot.name = "netP")
write.csv(df.netp, file.path(PROJECT_DIR, "output", "net_subset_celltypes_new_250804_pathway.csv"))

saveRDS(cellchat, file = paste0(file.path(PROJECT_DIR, "output", "cellchat_snRNA_pathway"), input_stage, ".rds"))
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = ".")

library(Seurat)
library(tidyverse)
library(pheatmap)
library(RColorBrewer)
library(ggplotify)   # Convert pheatmap output to a ggplot object.
library(ggplot2)

sobj <- readRDS(file.path(PROJECT_DIR, "output", "dap_subcluster_260306_rm_proliferating_fp_rgl1_reUMAP.rds"))

genes <- c(
  # Cholinergic
  "CHRM1","CHRM2","CHRM3","CHRM4","CHRM5",
  "CHRNA2","CHRNA3","CHRNA4","CHRNA5","CHRNA6",
  "CHRNA7","CHRNA9","CHRNA10",
  "CHRNB2","CHRNB3","CHRNB4",
  
  # Dopamine
  "DRD1","DRD2","DRD3","DRD4","DRD5",
  
  # GABA
  "GABRA1","GABRA2","GABRA3","GABRA4","GABRA5",
  "GABRB1","GABRB2","GABRB3",
  "GABRG1","GABRG2","GABRG3","GABRD",
  
  # Glutamate
  "GRIN1","GRIN2A","GRIN2B","GRIN2C","GRIN2D",
  "GRIA1","GRIA2","GRIA3","GRIA4",
  
  # Serotonin
  "HTR1A","HTR1B","HTR1D","HTR1E","HTR1F",
  "HTR2A","HTR2B","HTR2C",
  "HTR3A","HTR3B","HTR3C","HTR3D","HTR3E",
  "HTR4","HTR5A","HTR6"
)


genes <- c(  "DLG4","DLG2","DLG1","DLG3",
             "DLGAP1","DLGAP2","DLGAP3","DLGAP4",
             "SHANK1","SHANK2","SHANK3",
             "HOMER1","HOMER2","HOMER3",
             "BAIAP2","LRRC7",
             "PPP1R9A","PPP1R9B","AKAP5","CAMK2A","CAMK2B",
             "NLGN1", "NLGN2", "NLGN3", "NLGN4X",
             "CASK",
             "LRRTM1", "LRRTM2", "LRRTM3", "LRRTM4",
             "LRFN1", "LRFN2", "LRFN3", "LRFN4", "LRFN5",
             "LRRC4", "LRRC4B", "LRRC4C",
             "CADM1", "CADM2",
             "PTPRD", "PTPRS",
             "CACNG2","CACNG3","CACNG8","SHISA9","GRIP1","GRIP2","PICK1",
             "GRIA1","GRIA2","GRIA3","GRIA4"
)


outdir <- file.path(PROJECT_DIR, "plots")
if (!dir.exists(outdir)) {
  dir.create(outdir, recursive = TRUE)
}
cell_order <- c(
  "proliferating FP-Rgl1",
  "FP-Rgl1",
  "DA progenitor 2",
  "DA neuroblast",
  "DA progenitor 1",
  "DA1",
  "DA2"
)


# Scale data
sobj <- ScaleData(sobj, features = genes)
levels(sobj)
head(sobj@meta.data)
avgexp <- AverageExpression(sobj, return.seurat = T)

z <- DoHeatmap(avgexp, features = genes) + NoLegend()
y <- z$data %>% drop_na()
w <- y %>% dplyr::select(Feature, Cell, Expression) %>%
  tidyr::spread(key = Cell, value = Expression) %>% column_to_rownames("Feature") %>% as.matrix()
color_palette <- colorRampPalette(colors = RColorBrewer::brewer.pal(11, "RdBu"))(100)
color_palette <- color_palette %>% rev()
w <- w[genes, ]
cell_order <- c("proliferating FP-Rgl1","FP-Rgl1","DA progenitor 2","DA neuroblast","DA progenitor 1", "DA1","DA2")
w <- w[,cell_order]
heatmap_result <- pheatmap(t(w), 
                           cluster_rows = FALSE,
                           cluster_cols = FALSE,
                           show_rownames = TRUE,
                           show_colnames = TRUE,
                           color = color_palette,
                           cellwidth = 10,  # Adjust the width as needed
                           cellheight = 10,
                           border_color = "white"  # Set the grid lines to white
)
ggsave(file.path(PROJECT_DIR, "plots", "Heatmap_DEG_CS910.pdf"), heatmap_result, width = 4, height = 9, limitsize = FALSE)

PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = ".")

suppressPackageStartupMessages({
  library(CellChat)
  library(Matrix)
  library(future)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript run_cellchat_joint_spatial_rightonly_commongenes_260203.R <indir> [workers]")
indir <- args[[1]]
workers <- if (length(args) >= 2) as.integer(args[[2]]) else 8L

cat("CellChat version:", as.character(packageVersion("CellChat")), "\n")

# outputs
out_rds     <- file.path(indir, "cellchat_joint_humanDB_spatial_RIGHTONLY.rds")
out_csv_all <- file.path(indir, "cellchat_joint_communications_RIGHTONLY.csv")
out_csv_gg  <- file.path(indir, "cellchat_comm_graft_graft_RIGHTONLY.csv")
out_csv_hh  <- file.path(indir, "cellchat_comm_host_host_RIGHTONLY.csv")
out_csv_gh  <- file.path(indir, "cellchat_comm_graft_host_RIGHTONLY.csv")

# inputs
coords_file <- file.path(indir, "coords_RIGHTONLY.csv")
meta_file   <- file.path(indir, "meta_spatial_RIGHTONLY.csv")

h_mtx   <- file.path(indir, "expr_human_RIGHTONLY.mtx")
h_genes <- file.path(indir, "expr_human_RIGHTONLY_genes.txt")
h_cells <- file.path(indir, "expr_human_RIGHTONLY_cells.txt")

r_mtx   <- file.path(indir, "expr_rat_RIGHTONLY.mtx")
r_genes <- file.path(indir, "expr_rat_RIGHTONLY_genes.txt")
r_cells <- file.path(indir, "expr_rat_RIGHTONLY_cells.txt")

# ---- read coords/meta
coords <- read.csv(coords_file, row.names = 1, check.names = FALSE)
stopifnot(all(c("x", "y") %in% colnames(coords)))

sp_obs <- read.csv(meta_file, row.names = 1, check.names = FALSE)
if (!("species" %in% colnames(sp_obs))) stop("meta_spatial_RIGHTONLY.csv missing 'species'")
if (!("tangram_pred_ct" %in% colnames(sp_obs))) sp_obs$tangram_pred_ct <- as.character(sp_obs$species)

# Standardize species labels.
sp_obs$species <- tolower(trimws(as.character(sp_obs$species)))

# ---- read mtx (cells x genes) -> genes x cells
read_expr <- function(mtx, genes_txt, cells_txt) {
  mat <- readMM(mtx)
  genes <- readLines(genes_txt, warn = FALSE)
  cells <- readLines(cells_txt, warn = FALSE)

  if (anyDuplicated(cells)) cells <- make.unique(cells)
  if (anyDuplicated(genes)) genes <- make.unique(genes)

  colnames(mat) <- genes
  rownames(mat) <- cells
  t(mat)
}

expr_h <- read_expr(h_mtx, h_genes, h_cells)
expr_r <- read_expr(r_mtx, r_genes, r_cells)

cat("Human expr RIGHTONLY (genes x cells):", nrow(expr_h), ncol(expr_h), "\n")
cat("Rat   expr RIGHTONLY (genes x cells):", nrow(expr_r), ncol(expr_r), "\n")

# ---- Define human/rat cells using the species labels from the spatial metadata.
sp_human_cells <- rownames(sp_obs)[sp_obs$species == "human"]
sp_rat_cells   <- rownames(sp_obs)[sp_obs$species == "rat"]

cells_h <- intersect(colnames(expr_h), sp_human_cells)
cells_r <- intersect(colnames(expr_r), sp_rat_cells)

cat("Cells kept RIGHTONLY (human):", length(cells_h), "\n")
cat("Cells kept RIGHTONLY (rat):  ", length(cells_r), "\n")

expr_h <- expr_h[, cells_h, drop = FALSE]
expr_r <- expr_r[, cells_r, drop = FALSE]

# ---- common genes only
common_genes <- intersect(rownames(expr_h), rownames(expr_r))
cat("Common genes RIGHTONLY:", length(common_genes), "\n")
if (length(common_genes) < 200) {
  warning("Too few common genes: rat genes may be Ensembl IDs rather than symbols; ortholog mapping may be required.")
}

expr_h <- expr_h[common_genes, , drop = FALSE]
expr_r <- expr_r[common_genes, , drop = FALSE]
expr_all <- cbind(expr_h, expr_r)

# ---- group labels
grp <- ifelse(
  sp_obs$species == "human",
  paste0("GRAFT__", sp_obs$tangram_pred_ct),
  paste0("HOST__",  sp_obs$tangram_pred_ct)
)
names(grp) <- rownames(sp_obs)

meta_all <- data.frame(
  cell = c(cells_h, cells_r),
  group = c(grp[cells_h], grp[cells_r]),
  species = c(rep("human", length(cells_h)), rep("rat", length(cells_r))),
  stringsAsFactors = FALSE
)

meta_all$samples <- "sample1"

dup <- duplicated(meta_all$cell)
if (any(dup)) {
  warning("meta_all$cell still has duplicates; dropping duplicated cells.")
  meta_all <- meta_all[!dup, , drop = FALSE]
}

rownames(meta_all) <- meta_all$cell

# ---- Align coordinates to metadata.
coords_all <- coords[rownames(meta_all), c("x", "y"), drop = FALSE]

# ---- Align expression matrices to metadata.
keep_cells_all <- rownames(meta_all)
missing_in_expr <- setdiff(keep_cells_all, colnames(expr_all))
if (length(missing_in_expr) > 0) {
  stop(
    "Some cells exist in meta_all but missing in expr_all, e.g.: ",
    paste(head(missing_in_expr, 10), collapse = ", ")
  )
}
expr_all <- expr_all[, keep_cells_all, drop = FALSE]

cat("Final expr_all RIGHTONLY (genes x cells):", nrow(expr_all), ncol(expr_all), "\n")

expr_all <- as(expr_all, "CsparseMatrix")

spatial.factors <- data.frame(ratio = 1, tol = 0)

cellchat <- createCellChat(
  object = expr_all,
  meta = meta_all,
  group.by = "group",
  datatype = "spatial",
  coordinates = as.matrix(coords_all),
  spatial.factors = spatial.factors
)

cellchat@DB <- CellChatDB.human

plan(multisession, workers = workers)
options(future.globals.maxSize = 120 * 1024^3)

cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

set.seed(1)
subn <- min(5000, nrow(coords_all))
idx <- sample(1:nrow(coords_all), subn)
d <- dist(coords_all[idx, ])
interaction.range <- as.numeric(quantile(as.vector(d), probs = 0.02, na.rm = TRUE))
cat("interaction.range RIGHTONLY =", interaction.range, "\n")

contact.knn.k <- workers
if (is.na(contact.knn.k) || contact.knn.k < 5) contact.knn.k <- 20
cat("contact.knn.k RIGHTONLY =", contact.knn.k, "\n")

cellchat <- computeCommunProb(
  cellchat,
  type = "truncatedMean",
  distance.use = TRUE,
  interaction.range = interaction.range,
  contact.knn.k = contact.knn.k,
  population.size = TRUE,
  scale.distance = 0.999
)

cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

saveRDS(cellchat, out_rds)
cat("Saved:", out_rds, "\n")

df <- subsetCommunication(cellchat)
write.csv(df, out_csv_all, row.names = FALSE)

is_graft <- grepl("^GRAFT__", df$source) & grepl("^GRAFT__", df$target)
is_host  <- grepl("^HOST__",  df$source) & grepl("^HOST__",  df$target)
is_cross <- xor(grepl("^GRAFT__", df$source), grepl("^GRAFT__", df$target))

write.csv(df[is_graft, ], out_csv_gg, row.names = FALSE)
write.csv(df[is_host,  ], out_csv_hh, row.names = FALSE)
write.csv(df[is_cross, ], out_csv_gh, row.names = FALSE)

cat("Saved:\n")
cat(" -", out_csv_all, "\n")
cat(" -", out_csv_gg, "\n")
cat(" -", out_csv_hh, "\n")
cat(" -", out_csv_gh, "\n")


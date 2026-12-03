# ---- Library paths and package loading ----
.libPaths("~/R/rhel9/4.4.0")

library(Seurat)
library(SingleR)
library(dplyr)
library(SingleCellExperiment)

print("PACKAGE LOADED")

# ---- Load Seurat objects ----
# Combined Xenium query object
combined <- readRDS("/work/users/k/y/kyutae/re_IO/script/combined.rds")

# Reference scRNA-seq object with known subtypes
RCC_IO <- readRDS("/work/users/k/y/kyutae/Shared/RCC_IO_tissue_1030.rds")

# ---- Metadata preprocessing ----
# Extract batch information from cell barcodes (first 4 characters)
combined@meta.data$batch <- substr(rownames(combined@meta.data), 1, 4)

# Set Xenium assay as default for downstream processing
DefaultAssay(combined) <- "Xenium"

# ---- Split object by sample ----
# Each sample will be processed independently before integration
combined.list <- SplitObject(combined, split.by = "sample_name")

# Increase allowed memory for future-based parallelization
options(future.globals.maxSize = 80000 * 1024^2)

# ---- Per-sample normalization and feature selection ----
combined.list <- lapply(combined.list, NormalizeData)

combined.list <- lapply(
  combined.list,
  FindVariableFeatures,
  selection.method = "vst",
  nfeatures = 500
)

# ---- Sketching (cell subsampling) ----
# Uniformly sample up to 2,000 cells per sample
# This reduces computation while preserving structure
combined.list <- lapply(
  combined.list,
  SketchData,
  ncells = 2000,
  method = "Uniform",
  sketched.assay = "sketch"
)

# ---- Re-normalize and find variable features on sketched data ----
combined.list <- lapply(combined.list, function(obj) {
  DefaultAssay(obj) <- "sketch"
  obj <- NormalizeData(obj)
  obj <- FindVariableFeatures(
    obj,
    selection.method = "vst",
    nfeatures = 500
  )
  obj
})

# ---- Merge all samples back together ----
combined <- merge(
  x = combined.list[[1]],
  y = combined.list[-1]
)

# ---- Scaling and dimensional reduction ----
combined <- ScaleData(combined)

# PCA on sketched assay
combined <- RunPCA(combined, npcs = 50)

# Batch correction using Harmony (by sample)
combined <- RunHarmony(
  combined,
  group.by.vars = "sample_name"
)

# ---- Clustering and visualization ----
combined <- RunUMAP(
  combined,
  reduction = "harmony",
  dims = 1:30
)

combined <- FindNeighbors(
  combined,
  reduction = "harmony",
  dims = 1:30
)

combined <- FindClusters(
  combined,
  resolution = 0.1
)

# ---- Prepare reference and query assays ----
# Set RNA assay for reference object
DefaultAssay(RCC_IO) <- "RNA"

# Use sketched assay for query (Xenium)
DefaultAssay(combined) <- "sketch"

# Ensure assays are of class "Assay"
RCC_IO[["RNA"]] <- as(RCC_IO[["RNA"]], Class = "Assay")
combined[["sketch"]] <- as(combined[["sketch"]], Class = "Assay")

# ---- Build SingleCellExperiment objects ----
# Extract normalized expression matrices
ref_data <- LayerData(
  RCC_IO,
  assay = "RNA",
  layer = "data"
)

ref_sce <- SingleCellExperiment(
  assays = list(logcounts = ref_data)
)

# Store cell-type labels in reference SCE
ref_sce$label <- RCC_IO$subtypes

query_data <- LayerData(
  combined,
  assay = "sketch",
  layer = "data"
)

query_sce <- SingleCellExperiment(
  assays = list(logcounts = query_data)
)

# ---- Gene filtering ----
# Keep only genes shared between reference and query
common_genes <- intersect(
  rownames(ref_sce),
  rownames(query_sce)
)

# Stop if gene overlap is too small (e.g. Xenium panel too limited)
if (length(common_genes) < 200) {
  stop(
    "Too few shared genes: ",
    length(common_genes),
    ". Consider expanding the gene panel or using a different reference."
  )
}

ref_sce_f <- ref_sce[common_genes, , drop = FALSE]
query_sce_f <- query_sce[common_genes, , drop = FALSE]

# Remove genes rarely expressed in the query
keep <- rowMeans(
  assay(query_sce_f, "logcounts") > 0
) >= 0.01

ref_sce_f <- ref_sce_f[keep, , drop = FALSE]
query_sce_f <- query_sce_f[keep, , drop = FALSE]

# ---- Run SingleR annotation ----
singleR_pred <- SingleR(
  test = query_sce_f,
  ref = ref_sce_f,
  labels = ref_sce_f$label,
  assay.type.test = "logcounts",
  assay.type.ref  = "logcounts",
  genes = "de",           # Use DE genes for matching
  de.method = "wilcox",   # Differential expression test
  de.n = 200,             # Number of marker genes
  aggr.ref = TRUE,        # Aggregate reference by label
  quantile = 0.8,         # Similarity quantile
  fine.tune = TRUE,       # Fine-tune labels
  tune.thresh = 0.05,     # Threshold for fine-tuning
  prune = TRUE,           # Remove ambiguous assignments
  BPPARAM = BiocParallel::SerialParam()
)

# ---- Store SingleR results in Seurat metadata ----
sketch_cells <- colnames(query_sce_f)

combined$SingleR_labels_subtypes <- NA_character_
combined$SingleR_labels_subtypes[sketch_cells] <- singleR_pred$labels

# ---- Project annotations to full (non-sketched) data ----
combined <- ProjectData(
  object = combined,
  assay = "Xenium",
  full.reduction = "harmony.full",
  sketched.assay = "sketch",
  sketched.reduction = "harmony",
  umap.model = "umap",
  dims = 1:30,
  refdata = list(
    SingleR_labels_subtypes_full = "SingleR_labels_subtypes"
  )
)

# ---- Save final annotated object ----
saveRDS(
  combined,
  "/work/users/k/y/kyutae/Shared/combied_subtypes_all_1030.rds"
)




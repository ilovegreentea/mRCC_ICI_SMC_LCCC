# ============================================================
# TAM analysis pipeline (DE -> GSEA -> plotting)
# - Seurat object: tissue_Myeloid
# - Required meta columns:
#     subtypes (cell subtype)
#     T_R      (e.g., "T0_Responder", "T0_Non_Responder", ...)
#     sample_name, Response, Timepoint (for proportion plots)
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(msigdbr)
  library(fgsea)
  library(tibble)
  library(stringr)
  library(forcats)
  library(ggplot2)
  library(scales)
  library(tidytext)
  library(patchwork)
  library(EnhancedVolcano)
  library(rstatix)
  library(ggpubr)
})

`%||%` <- function(x, y) if (is.null(x)) y else x

# -----------------------------
# 0) Inputs / settings
# -----------------------------
cell_types <- c("C1QC_TAM", "GPNMB_TAM", "CCL3_TAM")
timepoints <- c("T0", "T2")

pct_cut <- 0.1
min_size <- 15
max_size <- 500
top_n <- 5

# -----------------------------
# 1) Hallmark gene sets (MSigDB H)
# -----------------------------
hallmark_list <- msigdbr(species = "Homo sapiens", category = "H") |>
  distinct(gs_name, gene_symbol) |>
  group_by(gs_name) |>
  summarise(genes = list(gene_symbol), .groups = "drop") |>
  tibble::deframe()

pretty_hallmark <- function(x, wrap = 26) {
  x |>
    str_replace_all("^HALLMARK_", "") |>
    str_replace_all("_", " ") |>
    str_wrap(wrap)
}

# -----------------------------
# 2) DE helper (one cell type + one timepoint)
# -----------------------------
run_de_one <- function(seu, celltype, tp, pct_cut = 0.1) {
  obj <- subset(seu, subtypes == celltype)
  DefaultAssay(obj) <- "RNA"
  obj <- NormalizeData(obj, verbose = FALSE)
  
  de <- FindMarkers(
    obj,
    ident.1 = paste0(tp, "_Responder"),
    ident.2 = paste0(tp, "_Non_Responder"),
    group.by = "T_R"
  ) |>
    as.data.frame()
  
  # Apply pct filter when available (Seurat FindMarkers output)
  if (all(c("pct.1", "pct.2") %in% colnames(de))) {
    de <- de |>
      filter(pct.1 > pct_cut, pct.2 > pct_cut)
  }
  
  de
}

# -----------------------------
# 3) fgsea helper (one cell type + one timepoint)
# -----------------------------
run_fgsea_one <- function(seu, celltype, tp, pathways,
                          pct_cut = 0.1,
                          minSize = 15, maxSize = 500) {
  de <- run_de_one(seu, celltype, tp, pct_cut = pct_cut)
  
  if (!"avg_log2FC" %in% colnames(de) || nrow(de) < minSize) {
    return(tibble())
  }
  
  ranks <- de$avg_log2FC
  names(ranks) <- rownames(de)
  ranks <- sort(ranks[is.finite(ranks)], decreasing = TRUE)
  
  if (length(ranks) < minSize) return(tibble())
  
  set.seed(1)
  fgsea::fgseaMultilevel(
    pathways = pathways,
    stats = ranks,
    minSize = minSize,
    maxSize = maxSize
  ) |>
    as_tibble() |>
    mutate(
      logFDR = -log10(padj + 1e-300)
    )
}

# -----------------------------
# 4) Build GSEA plot table (Top/Bottom N per cell_type x tp)
# -----------------------------
df_gsea <- crossing(cell_type = cell_types, tp = timepoints) |>
  mutate(res = map2(cell_type, tp, ~run_fgsea_one(
    tissue_Myeloid, .x, .y, hallmark_list,
    pct_cut = pct_cut,
    minSize = min_size,
    maxSize = max_size
  ))) |>
  unnest(res) |>
  filter(!is.na(NES), !is.na(padj))

df_plot <- df_gsea |>
  group_by(cell_type, tp) |>
  slice_max(order_by = NES, n = top_n, with_ties = FALSE) |>
  bind_rows(
    df_gsea |>
      group_by(cell_type, tp) |>
      slice_min(order_by = NES, n = top_n, with_ties = FALSE)
  ) |>
  ungroup() |>
  mutate(
    pathway_lab = pretty_hallmark(pathway, wrap = 26),
    cell_type = factor(cell_type, levels = cell_types),
    tp = factor(tp, levels = timepoints)
  )

max_abs <- max(abs(df_plot$NES), na.rm = TRUE)

# -----------------------------
# 5) Plot: GSEA for a single timepoint (facet labels on top)
#    - Dot is shown only for significant pathways (padj < 0.05)
#    - Pathways are ordered by NES within each facet
# -----------------------------
plot_gsea_timepoint <- function(df_plot, tp_use, nes_lim = NULL,
                                title_prefix = "Ranked GSEA (NR vs R)") {
  df_tp <- df_plot |>
    filter(tp == tp_use) |>
    mutate(
      # Order y-axis by NES within each facet (cell_type)
      pathway_lab = tidytext::reorder_within(pathway_lab, NES, cell_type)
    )
  
  lim_use <- nes_lim %||% c(-max_abs, max_abs)
  
  ggplot(df_tp, aes(x = NES, y = pathway_lab)) +
    geom_vline(xintercept = 0, linewidth = 0.35, color = "grey55") +
    geom_col(aes(fill = NES), width = 0.72, alpha = 0.95) +
    geom_point(
      data = df_tp |> filter(padj < 0.05),
      aes(size = logFDR),
      shape = 21, fill = "white", color = "grey10", stroke = 0.5
    ) +
    facet_wrap(~ cell_type, ncol = 1, scales = "free_y", strip.position = "top") +
    tidytext::scale_y_reordered() +
    scale_fill_gradient2(
      low = "#2C6AA6", mid = "white", high = "#B34A4A",
      midpoint = 0, limits = lim_use, oob = scales::squish,
      name = "NES",
      guide = guide_colorbar(barheight = unit(35, "mm"), barwidth = unit(4, "mm"))
    ) +
    scale_size_binned(
      name = expression(-log[10]("FDR")),
      range = c(1.6, 4.2),
      guide = guide_legend(override.aes = list(fill = "white"))
    ) +
    labs(
      title = paste0(title_prefix, " | ", tp_use),
      x = "NES",
      y = NULL,
      caption = "Dots are shown only for pathways with FDR < 0.05."
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 13, margin = margin(b = 6)),
      axis.text.y = element_text(size = 9),
      axis.text.x = element_text(size = 10),
      axis.title.x = element_text(margin = margin(t = 6)),
      strip.background = element_blank(),
      strip.placement = "outside",
      strip.text = element_text(face = "bold", size = 11),
      panel.spacing.y = unit(7, "mm"),
      legend.position = "right",
      legend.box = "vertical"
    )
}

p_T0 <- plot_gsea_timepoint(df_plot, "T0", nes_lim = c(-max_abs, max_abs))
p_T2 <- plot_gsea_timepoint(df_plot, "T2", nes_lim = c(-max_abs, max_abs))

p_gsea <- (p_T0 | p_T2) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")

# Print / save
p_gsea

# -----------------------------
# 6) Volcano plot helper (one cell type + one timepoint)
# -----------------------------
plot_volcano <- function(seu, celltype, tp,
                         pct_cut = 0.1,
                         fc_cut = 0.5,
                         p_cut = 0.01,
                         select_lab = NULL) {
  de <- run_de_one(seu, celltype, tp, pct_cut = pct_cut)
  
  EnhancedVolcano(
    de,
    lab = rownames(de),
    x = "avg_log2FC",
    y = "p_val_adj",
    FCcutoff = fc_cut,
    pCutoff = p_cut,
    drawConnectors = TRUE,
    selectLab = select_lab
  ) +
    ggtitle(paste(celltype, tp, sep = " | "))
}

# Example:
# p_vol <- plot_volcano(
#   tissue_Myeloid, "C1QC_TAM", "T0",
#   select_lab = c("ALOX5AP","NFKBIZ","FCGR2B","NEAT1")
# )
# p_vol

# -----------------------------
# 7) Proportion plots: NR vs R within each timepoint (T0 and T2)
# -----------------------------
make_prop_df <- function(seu,
                         keep_timepoints = c("T0", "T2"),
                         exclude_subtypes = NULL) {
  meta <- seu@meta.data |>
    filter(Timepoint %in% keep_timepoints)
  
  if (!is.null(exclude_subtypes)) {
    meta <- meta |> filter(!subtypes %in% exclude_subtypes)
  }
  
  sample_counts <- meta |>
    group_by(sample_name) |>
    summarise(total_cells = n(), .groups = "drop")
  
  subtype_counts <- meta |>
    group_by(sample_name, subtypes) |>
    summarise(cell_count = n(), .groups = "drop")
  
  subtype_counts |>
    left_join(sample_counts, by = "sample_name") |>
    mutate(proportion = cell_count / total_cells) |>
    left_join(
      meta |> select(sample_name, Response, Timepoint, patients) |> distinct(),
      by = "sample_name"
    ) |>
    filter(!is.na(proportion), !is.na(Response), !is.na(Timepoint)) |>
    mutate(
      Timepoint = factor(Timepoint, levels = keep_timepoints),
      Response = factor(Response, levels = c("Non_Responder", "Responder"))
    )
}
plot_prop_by_timepoint <- function(df_prop, tp_use, show_p = TRUE) {
  
  df_tp <- df_prop |> filter(Timepoint == tp_use)
  
  # Wilcoxon test per subtype: NR vs R
  cap <- df_tp |>
    group_by(subtypes) |>
    summarise(y_max = max(proportion, na.rm = TRUE), .groups = "drop")
  
  stat_tp <- df_tp |>
    group_by(subtypes) |>
    filter(n_distinct(Response) == 2) |>
    wilcox_test(proportion ~ Response, paired = FALSE) |>
    ungroup() |>
    left_join(cap, by = "subtypes") |>
    mutate(
      xmin = "Non_Responder",
      xmax = "Responder",
      y.position = y_max * 1.15,
      label = paste0("p=", signif(p, 2))
    )
  
  cols_resp <- c("Non_Responder" = "#FC8D62", "Responder" = "#66C2A5")
  
  p <- ggplot(df_tp, aes(x = Response, y = proportion, fill = Response)) +
    geom_boxplot(width = 0.6, outlier.shape = NA, alpha = 0.85, color = "black") +
    geom_jitter(width = 0.12, size = 1.1, alpha = 0.75) +
    facet_wrap(~ subtypes, scales = "free_y", nrow = 1) +
    scale_fill_manual(values = cols_resp) +
    theme_bw(base_size = 12) +
    theme(
      strip.text = element_text(face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "none",
      plot.title = element_text(face = "bold")
    ) +
    labs(title = tp_use, x = "Response", y = "Cell proportion")
  
  if (show_p && nrow(stat_tp) > 0) {
    p <- p +
      ggpubr::stat_pvalue_manual(
        stat_tp,
        label = "label",
        xmin = "xmin", xmax = "xmax",
        y.position = "y.position",
        tip.length = 0.01,
        bracket.size = 0.4,
        size = 3
      )
  }
  
  p
}

# Build df_prop and plot T0/T2
df_prop <- make_prop_df(
  tissue_Myeloid,
  keep_timepoints = c("T0", "T2"),
  exclude_subtypes = c("pDC", "mregDC_LAMP3(low)")
)

p_prop_T0 <- plot_prop_by_timepoint(df_prop, "T0", show_p = TRUE)
p_prop_T2 <- plot_prop_by_timepoint(df_prop, "T2", show_p = TRUE)

p_prop <- p_prop_T0 / p_prop_T2
p_prop



library(CellChat)
library(patchwork)
library(Seurat)
library(dplyr)

RCC_IO <- subset(RCC_IO, cell_type %in% c("T/NK cell", "Myeloid"))
RCC_IO@meta.data$subtypes <- ifelse(RCC_IO@meta.data$subtypes == "Progenitor exhausted T cell(pEx)", "pEx", RCC_IO@meta.data$subtypes)
RCC_IO@meta.data$subtypes <- ifelse(RCC_IO@meta.data$subtypes == "Intermediate exhausted T cell(iEx)", "iEx", RCC_IO@meta.data$subtypes)
RCC_IO@meta.data$subtypes <- ifelse(RCC_IO@meta.data$subtypes == "Exhausted T cell(tEx)", "tEx", RCC_IO@meta.data$subtypes)
Idents(RCC_IO) <- RCC_IO@meta.data$subtypes

# # ---------------------------------------
# 🔹 Filter to the selected timepoint and split into Responder / Non_Responder
# ---------------------------------------
RCC_IO_T0 <- subset(RCC_IO, Timepoint == "T0" & cell_type %in% c("Myeloid", "T/NK cell"))
T0_Responder <- subset(RCC_IO_T0, Response == "Responder" & subtypes != "NA" & subtypes != "pDC" & subtypes != "mregDC_LAMP3(low)")
T0_Non_Responder <- subset(RCC_IO_T0, Response == "Non_Responder" & subtypes != "NA" & subtypes != "pDC" & subtypes != "mregDC_LAMP3(low)")
DefaultAssay(T0_Responder) <- "RNA"
DefaultAssay(T0_Non_Responder) <- "RNA"

# Apply DietSeurat to reduce object size
T0_Responder <- DietSeurat(T0_Responder, assays = "RNA", counts = TRUE, data = TRUE)
T0_Non_Responder <- DietSeurat(T0_Non_Responder, assays = "RNA", counts = TRUE, data = TRUE)

T0_Responder <- UpdateSeuratObject(T0_Responder)
T0_Non_Responder <- UpdateSeuratObject(T0_Non_Responder)

# Ensure meta.data rownames match cell barcodes
rownames(T0_Responder@meta.data) <- colnames(T0_Responder)
rownames(T0_Non_Responder@meta.data) <- colnames(T0_Non_Responder)
options(future.globals.maxSize = 8000 * 1024^2)

# ---------------------------------------
# 🔹 Create CellChat objects
# ---------------------------------------
cellchat_responder <- createCellChat(object = T0_Responder, group.by = "subtypes")
cellchat_responder <- addMeta(cellchat_responder, meta = T0_Responder@meta.data)
cellchat_responder <- setIdent(cellchat_responder, ident.use = "subtypes")
cellchat_responder@DB <- CellChatDB.human
cellchat_responder <- subsetData(cellchat_responder)

cellchat_nonresponder <- createCellChat(object = T0_Non_Responder, group.by = "subtypes")
cellchat_nonresponder <- addMeta(cellchat_nonresponder, meta = T0_Non_Responder@meta.data)
cellchat_nonresponder <- setIdent(cellchat_nonresponder, ident.use = "subtypes")
cellchat_nonresponder@DB <- CellChatDB.human
cellchat_nonresponder <- subsetData(cellchat_nonresponder)

# ---------------------------------------
# 🔹 Run CellChat analysis (per condition)
# ---------------------------------------
# Responder
cellchat_responder <- identifyOverExpressedGenes(cellchat_responder)
cellchat_responder <- identifyOverExpressedInteractions(cellchat_responder)
cellchat_responder <- computeCommunProb(cellchat_responder)
cellchat_responder <- filterCommunication(cellchat_responder, min.cells = 10)
cellchat_responder <- computeCommunProbPathway(cellchat_responder)
cellchat_responder <- aggregateNet(cellchat_responder)
cellchat_responder <- netAnalysis_computeCentrality(cellchat_responder)

# Non_Responder
cellchat_nonresponder <- identifyOverExpressedGenes(cellchat_nonresponder)
cellchat_nonresponder <- identifyOverExpressedInteractions(cellchat_nonresponder)
cellchat_nonresponder <- computeCommunProb(cellchat_nonresponder)
cellchat_nonresponder <- filterCommunication(cellchat_nonresponder, min.cells = 10)
cellchat_nonresponder <- computeCommunProbPathway(cellchat_nonresponder)
cellchat_nonresponder <- aggregateNet(cellchat_nonresponder)
cellchat_nonresponder <- netAnalysis_computeCentrality(cellchat_nonresponder)

# ---------------------------------------
# 🔹 Merge and compare
# ---------------------------------------
object.list <- list(Responder = cellchat_responder, Non_Responder = cellchat_nonresponder)
cellchat_compare <- mergeCellChat(object.list, add.names = names(object.list))
i <- 1

pathway.union <- union(object.list[[1]]@netP$pathways,
                       object.list[[2]]@netP$pathways)

pathway.union <- union(object.list[[i]]@netP$pathways, object.list[[i + 1]]@netP$pathways)
ht1 <- netAnalysis_signalingRole_heatmap(object.list[[i]], pattern = "outgoing", signaling = pathway.union, title = names(object.list)[i])
ht2 <- netAnalysis_signalingRole_heatmap(object.list[[i + 1]], pattern = "outgoing", signaling = pathway.union, title = names(object.list)[i + 1])
library(ComplexHeatmap)
draw(ht1 + ht2, ht_gap = unit(2, "cm"))

gg1 <- compareInteractions(cellchat_compare, show.legend = TRUE, group = c(1, 2))
gg2 <- netVisual_diffInteraction(cellchat_compare, weight.scale = TRUE)
gg3 <- rankNet(cellchat_compare, mode = "comparison")
gg3

rankNet(cellchat_compare, mode = "comparison", stacked = TRUE, measure = "weight")
num.link <- sapply(object.list, function(x) {
  rowSums(x@net$count) + colSums(x@net$count) - diag(x@net$count)
})

weight.MinMax <- c(min(num.link), max(num.link))
vals <- unlist(num.link)
library(reticulate)

# py_install(packages = "umap-learn")

gg <- list()
for (i in 1:length(object.list)) {
  gg[[i]] <- netAnalysis_signalingRole_scatter(object.list[[i]], title = names(object.list)[i], weight.MinMax = weight.MinMax)
}
patchwork::wrap_plots(plots = gg) + xlim(0, 70)
p1 <- gg[[1]] + xlim(0, 50) + ylim(0, 60)
p2 <- gg[[2]] + xlim(0, 50) + ylim(0, 60)
p1 + p2

table(cellchat_compare@meta$datasets)     # Check dataset labels (e.g., 1, 2)
table(cellchat_compare@meta$datasets, cellchat_compare@meta$subtypes)

cellchat_compare <- computeNetSimilarityPairwise(cellchat_compare, type = "functional")
cellchat_compare <- netEmbedding(cellchat_compare, type = "functional")
cellchat_compare <- netClustering(cellchat_compare, type = "functional")
netVisual_embeddingPairwise(cellchat_compare, type = "functional", label.size = 3.5)

rankSimilarity(cellchat_compare, type = "functional")

lapply(cellchat_compare@netP, function(x) "TGFb" %in% x$pathways)

dev.off()
pathway.show <- "PLAU"
par(mfrow = c(1, 2))
netVisual_aggregate(cellchat_nonresponder, signaling = pathway.show, show.legend = TRUE, weight.scale = TRUE)
netVisual_aggregate(cellchat_responder, signaling = pathway.show, show.legend = TRUE, weight.scale = TRUE)

dev.off()
par(mfrow = c(1, 2))
netVisual_aggregate(cellchat_nonresponder, signaling = "ADGRE", show.legend = TRUE, title.space = 1, pt.title = 10)
netVisual_aggregate(cellchat_responder, signaling = "ADGRE", show.legend = TRUE, title.space = 1, pt.title = 10)

# save.image("cellchatT0.rda")
pathway.show <- "ANNEXIN"
netVisual_bubble(cellchat_compare, sources.use = source_names, targets.use = source_names, signaling = pathway.show)
gg4 <- netAnalysis_contribution(cellchat_compare, signaling = pathway.show)
gg5 <- netVisual_chord_gene(cellchat_compare, sources.use = source_names, targets.use = source_names)
gg4 + gg5

dev.off()
netVisual_heatmap(cellchat_compare, measure = "weight", signaling = "ANNEXIN") +
  netVisual_heatmap(cellchat_compare, measure = "count", signaling = "ANNEXIN")

pos.dataset <- "Responder"
features.name <- paste0(pos.dataset, ".merged")

cellchat_compare <- identifyOverExpressedGenes(
  cellchat_compare,
  group.dataset = "datasets",
  pos.dataset = "Responder",
  features.name = features.name,
  only.pos = FALSE,
  thresh.pc = 0.1,
  thresh.fc = 0.1,
  thresh.p = 0.05,
  group.DE.combined = FALSE
)

net <- netMappingDEG(cellchat_compare, features.name = features.name, variable.all = FALSE)

net.up <- subsetCommunication(cellchat_compare, net = net, datasets = "Responder", ligand.logFC = 0.25, receptor.logFC = 0.25)
net.down <- subsetCommunication(cellchat_compare, net = net, datasets = "Non_Responder", ligand.logFC = -0.25, receptor.logFC = -0.25)

gene.up <- extractGeneSubsetFromPair(net.up, cellchat_compare)
gene.down <- extractGeneSubsetFromPair(net.down, cellchat_compare)

pairLR.use.up <- net.up[, "interaction_name", drop = FALSE]
pairLR.use.down <- net.down[, "interaction_name", drop = FALSE]

source_names <- cellchat_compare@meta$subtypes %>% table() %>% names()
gg1 <- netVisual_bubble(
  cellchat_compare,
  pairLR.use = pairLR.use.up,
  sources.use = source_names,
  targets.use = source_names[c(15, 19, 10)],
  comparison = c(1, 2),
  angle.x = 90,
  remove.isolate = TRUE,
  title.name = "Up-regulated signaling in Responder"
)
gg1

save.image("cellchat_t2_T_Myed.rda")
library(stringr)
library(ggtext)

# windows()
gg2 <- netVisual_bubble(
  cellchat_compare,
  pairLR.use = pairLR.use.down,
  sources.use = source_names[c(-15, -10, 3, 2, 7, 8, 9)],
  targets.use = source_names[c(10, 15, 19)],
  comparison = c(1, 2),
  angle.x = 90,
  remove.isolate = TRUE,
  title.name = "Down-regulated signaling in Responder"
)

gg1 + gg2

library(dplyr)
library(tidyr)
library(ggplot2)

# 설정
obj <- RCC_IO_Myeloid
subtype_col <- "Myeloid_cell"  # 실제 TAM subtype 컬럼명으로 변경
outdir <- "plots/TAM_proportion"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

tam_types <- c(
  "ABCA1_TAM", "C1QC_TAM", "CCL4_TAM",
  "GPNMB_TAM", "Prolif_TAM"
)

tam_colors <- c(
  ABCA1_TAM = "#78A6BF",
  C1QC_TAM  = "#EFEDAF",
  CCL4_TAM  = "#7BC2B8",
  GPNMB_TAM = "#AEA9C9",
  Prolif_TAM = "#F0A365"
)

md <- obj@meta.data %>%
  transmute(
    Sample = as.character(sample_name),
    Patient = as.character(patients),
    Timepoint = as.character(Timepoint),
    Response = as.character(Response),
    Subtype = as.character(.data[[subtype_col]])
  ) %>%
  filter(
    !is.na(Sample), Sample != "",
    Timepoint %in% c("T0", "T2"),
    Response %in% c("Responder", "Non_Responder"),
    Subtype %in% tam_types
  )

stopifnot(nrow(md) > 0)

# sample에 서로 다른 metadata가 붙어 있는지 확인
sample_meta <- md %>%
  distinct(Sample, Patient, Timepoint, Response)

stopifnot(!anyDuplicated(sample_meta$Sample))

# ==================================================
# C: sample별 비율 — 분모는 해당 sample의 전체 TAM
# 없는 subtype은 0으로 포함
# ==================================================
sample_df <- md %>%
  count(Sample, Patient, Timepoint, Response, Subtype,
        name = "Cell_count") %>%
  complete(
    nesting(Sample, Patient, Timepoint, Response),
    Subtype = tam_types,
    fill = list(Cell_count = 0L)
  ) %>%
  group_by(Sample, Patient, Timepoint, Response) %>%
  mutate(
    Total_TAM_cells = sum(Cell_count),
    Proportion = Cell_count / Total_TAM_cells
  ) %>%
  ungroup() %>%
  mutate(
    Timepoint = factor(Timepoint, c("T0", "T2")),
    Response = factor(
      Response, c("Responder", "Non_Responder")
    ),
    Subtype = factor(Subtype, tam_types)
  )

# Response별 T0 vs T2: unpaired Wilcoxon, raw P
stats_df <- sample_df %>%
  group_by(Response, Subtype) %>%
  summarise(
    n_T0 = sum(Timepoint == "T0"),
    n_T2 = sum(Timepoint == "T2"),
    P = {
      x <- Proportion[Timepoint == "T0"]
      y <- Proportion[Timepoint == "T2"]
      
      if (!length(x) || !length(y) ||
          length(unique(c(x, y))) < 2) {
        NA_real_
      } else {
        suppressWarnings(
          wilcox.test(x, y, paired = FALSE)$p.value
        )
      }
    },
    .groups = "drop"
  ) %>%
  mutate(
    label = if_else(
      is.na(P), "NA",
      format.pval(P, digits = 2, eps = 0.001)
    )
  )

p_C <- ggplot(
  sample_df,
  aes(Timepoint, Proportion, fill = Timepoint)
) +
  geom_boxplot(width = 0.6, outlier.shape = NA) +
  geom_point(size = 1.6, alpha = 0.7) +
  geom_segment(
    data = stats_df,
    aes(x = 1, xend = 2, y = 0.94, yend = 0.94),
    inherit.aes = FALSE
  ) +
  geom_text(
    data = stats_df,
    aes(x = 1.5, y = 0.98, label = label),
    inherit.aes = FALSE,
    size = 3
  ) +
  facet_grid(
    Response ~ Subtype,
    labeller = labeller(
      Response = c(
        Responder = "R",
        Non_Responder = "NR"
      )
    )
  ) +
  scale_fill_manual(
    values = c(T0 = "#7CBDA9", T2 = "#A6B4CC"),
    guide = "none"
  ) +
  scale_y_continuous(
    limits = c(0, 1.05),
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  ) +
  labs(x = NULL, y = "Proportion", title = "TAM Proportion") +
  theme_bw(base_size = 11) +
  theme(
    strip.background = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

# ==================================================
# B: Response × Timepoint별 pooled cell proportion
# ==================================================
pooled_df <- sample_df %>%
  group_by(Timepoint, Response, Subtype) %>%
  summarise(Cell_count = sum(Cell_count), .groups = "drop") %>%
  group_by(Timepoint, Response) %>%
  mutate(
    Total_TAM_cells = sum(Cell_count),
    Proportion = Cell_count / Total_TAM_cells
  ) %>%
  ungroup()

p_B <- ggplot(
  pooled_df,
  aes(Response, Proportion, fill = Subtype)
) +
  geom_col(width = 0.9) +
  facet_grid(
    ~ Timepoint,
    switch = "x"
  ) +
  scale_x_discrete(
    labels = c(Responder = "R", Non_Responder = "NR")
  ) +
  scale_fill_manual(values = tam_colors, drop = FALSE) +
  scale_y_continuous(
    limits = c(0, 1),
    expand = c(0, 0)
  ) +
  labs(
    x = NULL, y = "Proportion",
    fill = NULL, title = "TAM Proportion"
  ) +
  theme_classic(base_size = 11) +
  theme(
    strip.background = element_blank(),
    strip.placement = "outside",
    panel.spacing.x = grid::unit(0.2, "lines"),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

p_B
p_C

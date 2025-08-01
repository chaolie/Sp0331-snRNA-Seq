# --- 0. 清理环境并加载必要的库 ---
rm(list = ls()) 
gc() 

# 加载所需 R 包
library(Seurat)
library(dplyr)
library(harmony)
library(patchwork)
library(pheatmap)
library(ggplot2)
library(tidyr)
library(pals)
library(DoubletFinder)
options(future.globals.maxSize = 800 * 1024^3)

# --- 1. 设置工作目录和数据目录 ---
target_working_dir <- "/home/rcl/sp0331/20250731/01_scHarmony"
if (!dir.exists(target_working_dir)) dir.create(target_working_dir, recursive = TRUE)
setwd(target_working_dir)

parent_data_dir <- "/home/rcl/sp0331/20250731/00_filtered_cell_gene_matrix"

# --- 2. 样本列表 ---
samples_to_process <- c(
  "F4-1", "F4-2", "F4-3",
  "T0-1", "T0-2", "T0-3",
  "T1", "T2", "T3",
  "T1-1", "T1-2", "T1-3",
  "T3-1", "T3-2", "T3-3",
  "T4-1", "T4-2", "T4-3",
  "T10-1", "T10-2", "T10-3"
)

# --- 3. 线粒体和叶绿体基因列表 ---
Mitochondrial_genes <- c(
  "Spol9512.v1.110.g000040", "Spol9512.v1.21.g000200", "Spol9512.v1.21.g000250",
  "Spol9512.v1.21.g000280", "Spol9512.v1.21.g000290", "Spol9512.v1.21.g000310",
  "Spol9512.v1.21.g000320", "Spol9512.v1.23.g000530", "Spol9512.v1.23.g000540",
  "Spol9512.v1.23.g000550", "Spol9512.v1.23.g000570", "Spol9512.v1.23.g000620",
  "Spol9512.v1.23.g000640", "Spol9512.v1.23.g000650", "Spol9512.v1.23.g000660",
  "Spol9512.v1.28.g000890", "Spol9512.v1.28.g000900", "Spol9512.v1.28.g000910",
  "Spol9512.v1.28.g000930", "Spol9512.v1.28.g000940", "Spol9512.v1.28.g000950",
  "Spol9512.v1.38.g001050", "Spol9512.v1.38.g001060", "Spol9512.v1.38.g001070",
  "Spol9512.v1.38.g001080", "Spol9512.v1.45.g001170", "Spol9512.v1.45.g001200",
  "Spol9512.v1.89.g001500", "Spol9512.v1.88.g001440", "Spol9512.v1.88.g001450",
  "Spol9512.v1.23.g000600"
)

Chloroplast_genes <- c(
  "Spol9512.v1.110.g000030", "Spol9512.v1.118.g000050", "Spol9512.v1.119.g000060",
  "Spol9512.v1.119.g000070", "Spol9512.v1.121.g000090", "Spol9512.v1.121.g000100",
  "Spol9512.v1.130.g000140", "Spol9512.v1.134.g000160", "Spol9512.v1.136.g000180",
  "Spol9512.v1.138.g000190", "Spol9512.v1.27.g000730", "Spol9512.v1.27.g000750",
  "Spol9512.v1.27.g000770", "Spol9512.v1.27.g000790", "Spol9512.v1.27.g000800",
  "Spol9512.v1.27.g000820", "Spol9512.v1.27.g000830", "Spol9512.v1.27.g000850",
  "Spol9512.v1.28.g000880", "Spol9512.v1.36.g000980", "Spol9512.v1.88.g001430",
  "Spol9512.v1.88.g001440", "Spol9512.v1.88.g001450", "Spol9512.v1.88.g001460",
  "Spol9512.v1.89.g001470", "Spol9512.v1.89.g001480", "Spol9512.v1.89.g001490",
  "Spol9512.v1.90.g001510", "Spol9512.v1.90.g001530", "Spol9512.v1.90.g001560",
  "Spol9512.v1.90.g001570", "Spol9512.v1.90.g001580", "Spol9512.v1.90.g001590",
  "Spol9512.v1.90.g001600", "Spol9512.v1.97.g001630", "Spol9512.v1.97.g001640",
  "Spol9512.v1.97.g001650", "Spol9512.v1.99.g001670", "Spol9512.v1.99.g001680",
  "Spol9512.v1.27.g000720", "Spol9512.v1.21.g000250", "Spol9512.v1.23.g000540",
  "Spol9512.v1.23.g000600"
)

# --- 4. 读取 + 质控 ---
seurat_objects_qc <- list()

for (i in seq_along(samples_to_process)) {
  sample_id <- samples_to_process[i]
  cat("==================================================\n")
  cat(sprintf("Step 4 - QC: [%d/%d] Sample: %s\n", i, length(samples_to_process), sample_id))
  
  current_data_dir <- file.path(parent_data_dir, sample_id)
  if (!dir.exists(current_data_dir)) {
    warning(paste("Data directory not found for sample:", sample_id))
    next
  }
  
  tryCatch({
    data <- Read10X(data.dir = current_data_dir)
    raw_cell_count <- ncol(data)
    cat("→ Raw cells:", raw_cell_count, "\n")
    
    seurat_obj <- CreateSeuratObject(counts = data, project = sample_id)
    seurat_obj$orig.ident <- sample_id
    
    mito_genes <- intersect(Mitochondrial_genes, rownames(seurat_obj))
    chloro_genes <- intersect(Chloroplast_genes, rownames(seurat_obj))
    
    if (length(mito_genes) > 0) {
      seurat_obj <- PercentageFeatureSet(seurat_obj, features = mito_genes, col.name = "percent.mt")
    } else {
      seurat_obj$percent.mt <- NA
    }
    
    if (length(chloro_genes) > 0) {
      seurat_obj <- PercentageFeatureSet(seurat_obj, features = chloro_genes, col.name = "percent.chloro")
    } else {
      seurat_obj$percent.chloro <- NA
    }
    
    seurat_obj_filtered <- subset(seurat_obj, subset = 
                                    nFeature_RNA > 200 & nFeature_RNA < 3500 &
                                    nCount_RNA > 200 & nCount_RNA < 10000 &
                                    percent.mt < 5 & percent.chloro < 10)
    
    filtered_count <- ncol(seurat_obj_filtered)
    cat("→ Cells after filtering:", filtered_count, "\n")
    cat(sprintf("→ QC pass rate: %.2f%%\n", 100 * filtered_count / raw_cell_count))
    
    saveRDS(seurat_obj_filtered, file = paste0("QC_", sample_id, ".rds"))
    seurat_objects_qc[[sample_id]] <- seurat_obj_filtered
  }, error = function(e) {
    warning(paste("Error processing sample:", sample_id, "→", e$message))
  })
}

# ===== Step 5. 自动双细胞检测（DoubletFinder） =====

seurat_objects_final <- list()

# 统一用新版 doubletFinder（函数名就是 doubletFinder）
for (sample_id in names(seurat_objects_qc)) {
  cat("--------------------------------------------------\n")
  cat("🔎 Step 5 - Doublet Detection:", sample_id, "\n")
  
  obj <- seurat_objects_qc[[sample_id]]
  n_cells_pre <- ncol(obj)
  cat("→ QC-passed cells:", n_cells_pre, "\n")
  
  if (n_cells_pre < 100) {
    warning("⚠️ <100 cells, skipped.")
    seurat_objects_final[[sample_id]] <- obj
    next
  }
  
  # 1. 预处理
  DefaultAssay(obj) <- "RNA"
  obj <- NormalizeData(obj, verbose = FALSE)
  obj <- FindVariableFeatures(obj, verbose = FALSE)
  obj <- ScaleData(obj, verbose = FALSE)
  obj <- RunPCA(obj, npcs = 50, verbose = FALSE)
  
  # ****** 关键：先生成 cluster ******
  obj <- FindNeighbors(obj, dims = 1:30, verbose = FALSE)
  obj <- FindClusters(obj, resolution = 0.8, verbose = FALSE)
  
  # 再跑 DoubletFinder
  obj <- doubletFinder(obj,
                       PCs  = 1:30,
                       pN   = 0.25,
                       pK   = 0.01,
                       nExp = round(0.075 * ncol(obj)))
  
  # --- 精简列，只保留双细胞结果 ---
  df_col    <- grep("^DF\\.classifications", colnames(obj@meta.data), value = TRUE)[1]
  score_col <- grep("^DF\\.scores",        colnames(obj@meta.data), value = TRUE)[1]
  
  obj$doublet_class <- factor(ifelse(obj@meta.data[[df_col]] == "Doublet", "doublet", "singlet"),
                              levels = c("singlet", "doublet"))
  obj$doublet_score <- obj@meta.data[[score_col]]
  
  # 一键删除所有 DF.* / pANN_* / pANN_* 冗余列，保持干净
  obj@meta.data <- obj@meta.data[ ,
                                  !grepl("^DF\\.|_pANN_|^pANN_", colnames(obj@meta.data))]
  
  obj_clean <- subset(obj, subset = doublet_class == "singlet")
  cat("→ Final cells:", ncol(obj_clean), "\n")
  
  seurat_objects_final[[sample_id]] <- obj_clean
}
##### Harmony进行整合数据

# 1. 合并 Seurat 对象列表
merged_obj <- merge(seurat_objects_final[[1]],
                    y = seurat_objects_final[-1],
                    add.cell.ids = names(seurat_objects_final),
                    project = "AllSamples")

# 2. 添加样本名
merged_obj$sample <- sapply(strsplit(colnames(merged_obj), "_"), `[`, 1)

table(merged_obj$orig.ident)
table(merged_obj$doublet_class)     # 应只有 singlet（因为你已逐样本过滤）
table(merged_obj$sample)
table(merged_obj$RNA_snn_res.0.8)
#删除
merged_obj@meta.data <- merged_obj@meta.data[ ,
                                              !grepl("^RNA_snn_res", colnames(merged_obj@meta.data))]
grep("^RNA_snn_res", colnames(merged_obj@meta.data))
# 删除默认生成的 seurat_clusters
if ("seurat_clusters" %in% colnames(merged_obj@meta.data)) {
  merged_obj@meta.data$seurat_clusters <- NULL
}
"seurat_clusters" %in% colnames(merged_obj@meta.data)
# 应返回 FALSE
# 应返回 character(0)
# --- 6. 可选：保存所有处理后对象列表 ---
saveRDS(merged_obj, "00-all_samples_qc_doubletfree_sc-Merged.rds")


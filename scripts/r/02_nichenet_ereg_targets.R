library(nichenetr)
library(Seurat)
library(dplyr)

ligand_target_matrix <- readRDS(
  url("https://zenodo.org/record/7074291/files/ligand_target_matrix_nsga2r_final.rds")
)
lr_network <- readRDS(
  url("https://zenodo.org/record/7074291/files/lr_network_human_21122021.rds")
)

# Example entry point: pass `seu` with `cell_type` and `condition`
run_nichenet_ereg <- function(seu_obj, receiver_type = "Keratinocytes",
                              sender_types = c("Fibroblasts", "Macrophages"),
                              cond_case = "Lesional", cond_ctrl = "Non_Lesional") {
  seu_case <- subset(seu_obj, subset = condition == cond_case)
  Idents(seu_case) <- "cell_type"
  receiver_cells <- subset(seu_case, idents = receiver_type)
  sender_cells <- subset(seu_case, idents = sender_types)

  expr_rec <- GetAssayData(receiver_cells, assay = "RNA", slot = "data")
  expr_snd <- GetAssayData(sender_cells, assay = "RNA", slot = "data")

  expressed_rec <- rownames(expr_rec)[Matrix::rowMeans(expr_rec > 0) >= 0.10]
  expressed_snd <- rownames(expr_snd)[Matrix::rowMeans(expr_snd > 0) >= 0.10]
  potential_ligands <- unique(c(intersect(unique(lr_network$from), expressed_snd), "EREG"))

  seu_rec_all <- subset(seu_obj, subset = cell_type == receiver_type)
  Idents(seu_rec_all) <- "condition"
  de <- FindMarkers(seu_rec_all, ident.1 = cond_case, ident.2 = cond_ctrl, min.pct = 0.10, logfc.threshold = 0.25)
  geneset_oi <- intersect(rownames(de %>% filter(p_val_adj < 0.05 & avg_log2FC > 0.25)), rownames(ligand_target_matrix))
  bg_genes <- intersect(expressed_rec, rownames(ligand_target_matrix))

  activities <- predict_ligand_activities(
    geneset = geneset_oi,
    background_expressed_genes = bg_genes,
    ligand_target_matrix = ligand_target_matrix,
    potential_ligands = potential_ligands
  ) %>% arrange(desc(aupr_corrected))

  list(
    ligand_activities = activities,
    ereg_activity = activities %>% filter(test_ligand == "EREG"),
    ereg_targets = get_weighted_ligand_target_links(c("EREG"), geneset_oi, ligand_target_matrix, n_top_targets = 25)
  )
}

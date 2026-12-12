library(CellChat)
library(Seurat)

# Expects `seu` with `cell_type` and `condition` in meta.data and log-normalized RNA data
run_cellchat_condition <- function(mat, meta_df, cond_val, is_spatial = FALSE,
                                   spatial.locs = NULL, scale.factors = NULL) {
  idx <- which(meta_df$condition == cond_val)
  sub_mat <- mat[, idx, drop = FALSE]
  sub_meta <- meta_df[idx, , drop = FALSE]
  if (!"labels" %in% colnames(sub_meta) && "cell_type" %in% colnames(sub_meta)) {
    sub_meta$labels <- sub_meta$cell_type
  }

  if (is_spatial && !is.null(spatial.locs) && !is.null(scale.factors)) {
    cc <- createCellChat(
      object = sub_mat,
      meta = sub_meta,
      group.by = "labels",
      datatype = "spatial",
      coordinates = spatial.locs[idx, , drop = FALSE],
      scale.factors = scale.factors
    )
  } else {
    cc <- createCellChat(object = sub_mat, meta = sub_meta, group.by = "labels")
  }

  cc@DB <- subsetDB(CellChatDB.human, search = "Secreted Signaling")
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  if (is_spatial) {
    cc <- computeCommunProb(cc, type = "truncatedMean", trim = 0.1,
                            distance.use = TRUE, interaction.range = 250, scale.distance = 0.01)
  } else {
    cc <- computeCommunProb(cc, type = "triMean")
  }
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  cc <- netAnalysis_computeCentrality(cc, slot.name = "netP")
  return(cc)
}

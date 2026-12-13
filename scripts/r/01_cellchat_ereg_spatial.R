# CellChat Spatial & Single-Cell EREG -> EGFR/ERBB Communication Workflow
# NOTE: Outputs represent INFERRED COMMUNICATION HYPOTHESES, not demonstrated molecular interactions.

validate_cellchat_inputs <- function(mat, meta_df, cond_val, species = "human",
                                     is_spatial = FALSE, spatial.locs = NULL,
                                     scale.factors = NULL, min_samples = 2,
                                     min_ereg_pct = 0.05) {
  if (!species %in% c("human", "mouse")) {
    stop("Unsupported species: ", species, ". Expected 'human' or 'mouse'.")
  }
  if (is.null(rownames(mat)) || is.null(colnames(mat))) {
    stop("Expression matrix must have non-null gene rownames and cell/spot colnames.")
  }
  if (!all(colnames(mat) %in% rownames(meta_df))) {
    stop("Metadata rownames do not cover all columns of expression matrix.")
  }
  required_cols <- c("condition", "cell_type")
  missing_cols <- setdiff(required_cols, colnames(meta_df))
  if (length(missing_cols) > 0) {
    stop("Missing required metadata columns: ", paste(missing_cols, collapse = ", "))
  }

  idx <- which(meta_df$condition == cond_val)
  if (length(idx) == 0) {
    stop("No cells/spots found for condition: ", cond_val)
  }
  sub_meta <- meta_df[idx, , drop = FALSE]
  if ("donor_id" %in% colnames(sub_meta)) {
    n_donors <- length(unique(sub_meta$donor_id))
    if (n_donors < min_samples) {
      stop("Insufficient biological replicates (donor_id) in ", cond_val, ": ", n_donors, " < ", min_samples)
    }
  }

  ereg_sym <- if (species == "human") "EREG" else "Ereg"
  egfr_sym <- if (species == "human") c("EGFR", "ERBB2", "ERBB4") else c("Egfr", "Erbb2", "Erbb4")
  if (!ereg_sym %in% rownames(mat)) {
    stop("Ligand gene ", ereg_sym, " missing from expression matrix.")
  }
  if (!any(egfr_sym %in% rownames(mat))) {
    stop("None of the target receptors (", paste(egfr_sym, collapse = ", "), ") are present in expression matrix.")
  }

  sub_mat <- mat[, idx, drop = FALSE]
  ereg_pct <- mean(sub_mat[ereg_sym, ] > 0)
  if (ereg_pct < min_ereg_pct) {
    warning("EREG expressed in only ", round(ereg_pct * 100, 2), "% of cells in ", cond_val, " (< ", min_ereg_pct * 100, "%).")
  }

  if (is_spatial) {
    if (is.null(spatial.locs) || is.null(scale.factors)) {
      stop("Spatial mode requires non-null spatial.locs and scale.factors.")
    }
    if (!all(colnames(sub_mat) %in% rownames(spatial.locs))) {
      stop("spatial.locs rownames do not match cell/spot IDs.")
    }
  }
  list(idx = idx, ereg_pct = ereg_pct, receptors_present = intersect(egfr_sym, rownames(mat)))
}

run_cellchat_condition <- function(mat, meta_df, cond_val, species = "human",
                                   is_spatial = FALSE, spatial.locs = NULL,
                                   scale.factors = NULL, interaction.range = 250,
                                   scale.distance = 0.01, min_samples = 2) {
  library(CellChat)
  library(Seurat)

  v <- validate_cellchat_inputs(
    mat = mat, meta_df = meta_df, cond_val = cond_val, species = species,
    is_spatial = is_spatial, spatial.locs = spatial.locs,
    scale.factors = scale.factors, min_samples = min_samples
  )
  idx <- v$idx
  sub_mat <- mat[, idx, drop = FALSE]
  sub_meta <- meta_df[idx, , drop = FALSE]
  if (!"labels" %in% colnames(sub_meta) && "cell_type" %in% colnames(sub_meta)) {
    sub_meta$labels <- sub_meta$cell_type
  }

  if (is_spatial) {
    cc <- createCellChat(
      object = sub_mat, meta = sub_meta, group.by = "labels", datatype = "spatial",
      coordinates = spatial.locs[colnames(sub_mat), , drop = FALSE], scale.factors = scale.factors
    )
  } else {
    cc <- createCellChat(object = sub_mat, meta = sub_meta, group.by = "labels")
  }

  db <- if (species == "human") CellChatDB.human else CellChatDB.mouse
  cc@DB <- subsetDB(db, search = "Secreted Signaling")
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  if (is_spatial) {
    # interaction.range in micrometers (default 250 um for Visium paracrine signaling)
    cc <- computeCommunProb(
      cc, type = "truncatedMean", trim = 0.1,
      distance.use = TRUE, interaction.range = interaction.range, scale.distance = scale.distance
    )
  } else {
    cc <- computeCommunProb(cc, type = "triMean")
  }
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  cc <- netAnalysis_computeCentrality(cc, slot.name = "netP")
  attr(cc, "provenance") <- list(
    disclaimer = "INFERRED_COMMUNICATION_HYPOTHESIS_NOT_EXPERIMENTAL_PROOF",
    cellchat_version = as.character(packageVersion("CellChat")),
    species = species,
    is_spatial = is_spatial,
    interaction_range_um = interaction.range,
    ereg_pct_nonzero = v$ereg_pct,
    receptors_present = v$receptors_present
  )
  return(cc)
}

# Minimal CLI fixture verification (--test-fixture) that requires zero external downloads
args <- commandArgs(trailingOnly = TRUE)
if ("--test-fixture" %in% args) {
  genes <- c("EREG", "EGFR", "ERBB2", "COL1A1", "CD68")
  cells <- paste0("C", 1:12)
  mat <- matrix(rpois(length(genes) * length(cells), lambda = 2), nrow = length(genes), dimnames = list(genes, cells))
  meta <- data.frame(
    donor_id = rep(c("D1", "D2", "D3", "D4"), each = 3),
    condition = rep(c("Case", "Control"), each = 6),
    cell_type = rep(c("Fibroblasts", "Macrophages"), times = 6),
    row.names = cells
  )
  res <- validate_cellchat_inputs(mat, meta, cond_val = "Case", species = "human", min_samples = 2)
  cat("CellChat fixture validation OK. Receptors:", paste(res$receptors_present, collapse = ","), "\n")
}

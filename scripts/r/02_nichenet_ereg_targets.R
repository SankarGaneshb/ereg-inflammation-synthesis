# NicheNet Evidence-Gated EREG Target Prioritisation Workflow
# NOTE: Ligand activity & target rankings are COMPUTATIONAL PREDICTIONS, not experimental validation.

NICHE_NET_PROVENANCE <- list(
  ligand_target_url = "https://zenodo.org/record/7074291/files/ligand_target_matrix_nsga2r_final.rds",
  lr_network_url = "https://zenodo.org/record/7074291/files/lr_network_human_21122021.rds",
  record_version = "zenodo_7074291_v2",
  disclaimer = "PREDICTED_LIGAND_ACTIVITY_NOT_CAUSAL_PROOF"
)

check_ereg_sender_receiver_gate <- function(expr_snd, expr_rec, lr_network,
                                            min_pct = 0.10,
                                            receptors = c("EGFR", "ERBB2", "ERBB4")) {
  if (ncol(expr_snd) == 0 || ncol(expr_rec) == 0) {
    stop("Sender or receiver expression matrix has 0 cells.")
  }
  expressed_snd <- rownames(expr_snd)[Matrix::rowMeans(expr_snd > 0) >= min_pct]
  expressed_rec <- rownames(expr_rec)[Matrix::rowMeans(expr_rec > 0) >= min_pct]

  ereg_eligible <- "EREG" %in% expressed_snd
  receptors_eligible <- intersect(receptors, expressed_rec)
  if (!ereg_eligible) {
    warning("EREG does NOT meet sender expression threshold (>= ", min_pct * 100, "%). Not forcing EREG into potential_ligands.")
  }
  if (length(receptors_eligible) == 0) {
    warning("No EREG receptor (EGFR/ERBB2/ERBB4) meets receiver expression threshold (>= ", min_pct * 100, "%).")
  }
  potential_ligands <- intersect(unique(lr_network$from), expressed_snd)
  list(
    ereg_eligible = ereg_eligible,
    receptors_eligible = receptors_eligible,
    expressed_rec = expressed_rec,
    potential_ligands = potential_ligands
  )
}

run_nichenet_ereg <- function(seu_obj, donor_de_geneset,
                              ligand_target_matrix, lr_network,
                              receiver_type = "Keratinocytes",
                              sender_types = c("Fibroblasts", "Macrophages"),
                              cond_case = "Lesional", min_pct = 0.10) {
  library(nichenetr)
  library(Seurat)
  library(dplyr)

  if (length(donor_de_geneset) == 0) {
    stop("donor_de_geneset must be supplied from the validated donor-aware DE workflow (not cell-level FindMarkers).")
  }

  seu_case <- subset(seu_obj, subset = condition == cond_case)
  Idents(seu_case) <- "cell_type"
  receiver_cells <- subset(seu_case, idents = receiver_type)
  sender_cells <- subset(seu_case, idents = sender_types)

  expr_rec <- GetAssayData(receiver_cells, assay = "RNA", layer = "data")
  expr_snd <- GetAssayData(sender_cells, assay = "RNA", layer = "data")

  gate <- check_ereg_sender_receiver_gate(expr_snd, expr_rec, lr_network, min_pct = min_pct)
  if (!gate$ereg_eligible || length(gate$receptors_eligible) == 0) {
    return(list(
      status = "EREG_GATE_FAILED",
      gate = gate,
      activities = data.frame(),
      provenance = NICHE_NET_PROVENANCE
    ))
  }

  geneset_oi <- intersect(donor_de_geneset, rownames(ligand_target_matrix))
  bg_genes <- intersect(gate$expressed_rec, rownames(ligand_target_matrix))

  activities <- predict_ligand_activities(
    geneset = geneset_oi,
    background_expressed_genes = bg_genes,
    ligand_target_matrix = ligand_target_matrix,
    potential_ligands = gate$potential_ligands
  ) %>% arrange(desc(aupr_corrected))

  list(
    status = "OK",
    gate = gate,
    activities = activities,
    provenance = NICHE_NET_PROVENANCE
  )
}

args <- commandArgs(trailingOnly = TRUE)
if ("--test-fixture" %in% args) {
  snd <- matrix(c(0, 0, 0, 2, 2, 2), nrow = 2, dimnames = list(c("EREG", "TNF"), paste0("S", 1:3)))
  rec <- matrix(c(2, 2, 2, 0, 0, 0), nrow = 2, dimnames = list(c("EGFR", "KRT14"), paste0("R", 1:3)))
  lr <- data.frame(from = c("EREG", "TNF"), to = c("EGFR", "TNFRSF1A"))
  g <- suppressWarnings(check_ereg_sender_receiver_gate(snd, rec, lr, min_pct = 0.5))
  if (isTRUE(g$ereg_eligible)) {
    stop("Expected EREG gate to fail when EREG=0 in sender cells!")
  }
  cat("NicheNet evidence-gate fixture OK (absent EREG properly rejected).\n")
}

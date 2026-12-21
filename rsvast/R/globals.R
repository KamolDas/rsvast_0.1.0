# Part of rsvast. Imports and global-variable declarations.

#' @keywords internal
#' @import ggplot2
#' @importFrom patchwork plot_layout
#' @importFrom svglite svglite
#' @importFrom multcompView multcompLetters
"_PACKAGE"

# Column names used inside dplyr / ggplot2 expressions.
utils::globalVariables(c(
  "Antibiotics", "Antibiotics_norm", "Antibiotics_raw", "AntibioticClass",
  "ANOVA_p", "DMRT_letter", "Disk_name", "Disk_value_ug", "Drug", "Drug_bp",
  "Drug_fallback", "IsolateID", "IsolateKey", "Label_match_method", "MIC",
  "MIC_R_min", "MIC_S_max", "MIC_qualifier", "Mechanism", "Note", "PC",
  "Pathogen", "Pathogen_key", "Pathogens_spp", "SIR_final", "Zone", "Zone_R_max",
  "Zone_S_min", "alias", "alias_key", "canonical", "canonical_key", "cat", "hi",
  "hj", "key", "lab_x", "lo", "log2_MIC_ratio", "mean_log2", "n", "n_I", "n_R",
  "n_S", "n_SIR", "n_pathogens", "overall", "pct", "pct_I", "pct_R", "pct_S",
  "please_review", "se", "var", "x", "y", "CLSI_note", "n_tests", "n_isolates",
  "emmean_log2", "mixed_letter", "model_type", "n_discordant",
  "mean_log2_MIC_ratio", "Drug1", "Drug2", "emmean", "Flag", "lower.CL", "mixed_emmean_log2", "SE", "upper.CL", "v", "PC1", "PC2", "xend", "yend", "r", "Var1", "Var2"
))

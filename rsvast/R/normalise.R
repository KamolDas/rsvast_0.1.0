# Part of rsvast. Derived from RSV_AST-SKD (MIT). Author: Kamol Das.

# Step 3 (fuzzy) is only tried when steps 1-2 fail. Jaro-Winkler distance:
# 0 = identical, 1 = completely different.
normalise_antibiotics <- function(ast, bp, syn, max_dist = 0.10) {
  bp_keys <- unique(bp$Antibiotics_norm)
  k1 <- canon_label(ast$Antibiotics_raw)
  lookup <- stats::setNames(syn$canonical_key, syn$alias_key)
  k2 <- unname(ifelse(k1 %in% names(lookup), lookup[k1], k1))

  method <- dplyr::case_when(
    k1 %in% bp_keys ~ "exact",
    k2 %in% bp_keys ~ "synonym",
    TRUE            ~ NA_character_)
  key  <- ifelse(!is.na(method) & method == "exact", k1, k2)

  need <- is.na(method)
  if (any(need) && length(bp_keys) > 0 && max_dist > 0) {
    idx <- stringdist::amatch(k2[need], bp_keys, method = "jw", maxDist = max_dist)
    hit <- !is.na(idx)
    tmp <- key[need]; tmp[hit] <- bp_keys[idx[hit]]; key[need] <- tmp
    method[need] <- ifelse(hit, "fuzzy", "none")
  } else method[need] <- "none"

  ast$Antibiotics_norm    <- key
  ast$Label_match_method  <- method
  ast
}

# A short table you should skim once per new dataset (look at "fuzzy"/"none").
label_report <- function(ast) {
  ast |>
    dplyr::count(Antibiotics_raw, Antibiotics_norm, Label_match_method, name = "n_rows") |>
    dplyr::mutate(please_review = Label_match_method %in% c("fuzzy", "none")) |>
    dplyr::arrange(dplyr::desc(please_review), Antibiotics_raw)
}

#' Add the normalised response log2(MIC / MIC_S_max)
#'
#' @param d Data frame with columns `MIC`, `MIC_S_max`, `Zone` and `Zone_S_min`.
#' @return `d` with two extra columns, `log2_MIC_ratio` and `Zone_ratio`.
#' @examples
#' d <- data.frame(MIC = c(0.5, 4), MIC_S_max = 2, Zone = c(20, 12), Zone_S_min = 16)
#' add_normalised_response(d)
#' @export
add_normalised_response <- function(d) {
  d$log2_MIC_ratio <- ifelse(!is.na(d$MIC) & !is.na(d$MIC_S_max) &
                               d$MIC > 0 & d$MIC_S_max > 0,
                             log2(d$MIC / d$MIC_S_max), NA_real_)
  d$Zone_ratio <- ifelse(!is.na(d$Zone) & !is.na(d$Zone_S_min) & d$Zone_S_min > 0,
                         d$Zone / d$Zone_S_min, NA_real_)
  d
}

# Rows that can be used in statistics (a finite normalised MIC).
stats_data <- function(d) {
  d |> dplyr::filter(is.finite(log2_MIC_ratio)) |>
    dplyr::mutate(Drug = as.character(Drug))
}

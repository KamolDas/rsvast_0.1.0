## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>")

## -----------------------------------------------------------------------------
library(rsvast)
parse_mic(c(">64", "<=0.25", "0.5"))
canon_label(c("Pip-Tazo", "TMP / SMX"))
call_mic(c(0.5, 4, 16), s_max = 2, r_min = 8)

## -----------------------------------------------------------------------------
d <- data.frame(MIC = c(1, 16), Zone = c(10, 25), MIC_S_max = 2, MIC_R_min = 8,
                Zone_S_min = 20, Zone_R_max = 12)
d <- add_sir_calls(d)
d <- add_normalised_response(d)
d[, c("MIC_call", "Zone_call", "SIR_final", "log2_MIC_ratio")]


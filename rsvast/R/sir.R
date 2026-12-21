# Part of rsvast. Derived from RSV_AST-SKD (MIT). Author: Kamol Das.

#' Call S, I or R from an MIC
#'
#' @param mic Numeric MIC values.
#' @param s_max Susceptible breakpoint (MIC at or below is S).
#' @param r_min Resistant breakpoint (MIC at or above is R).
#' @return Character vector of calls: `"S"`, `"I"`, `"R"`, `"NON-S"`, `"NON-R"`, `"NO_BP"` or `NA`.
#' @examples
#' call_mic(c(0.5, 4, 16), s_max = 2, r_min = 8)
#' @export
call_mic <- function(mic, s_max, r_min) {
  s_max <- rep_len(s_max, length(mic)); r_min <- rep_len(r_min, length(mic))
  out <- rep(NA_character_, length(mic))
  have <- !is.na(mic); has_s <- !is.na(s_max); has_r <- !is.na(r_min)
  out[have & !has_s & !has_r] <- "NO_BP"
  i <- have & has_s & has_r
  out[i] <- ifelse(mic[i] <= s_max[i], "S", ifelse(mic[i] >= r_min[i], "R", "I"))
  i <- have & has_s & !has_r
  out[i] <- ifelse(mic[i] <= s_max[i], "S", "NON-S")
  i <- have & !has_s & has_r
  out[i] <- ifelse(mic[i] >= r_min[i], "R", "NON-R")
  out
}

#' Call S, I or R from a zone diameter
#'
#' @param zone Numeric zone diameters (mm).
#' @param s_min Susceptible breakpoint (zone at or above is S).
#' @param r_max Resistant breakpoint (zone at or below is R).
#' @return Character vector of calls, as for [call_mic()].
#' @examples
#' call_zone(c(22, 17, 10), s_min = 20, r_max = 12)
#' @export
# Zones work the other way round: BIGGER zone = more susceptible.
call_zone <- function(zone, s_min, r_max) {
  s_min <- rep_len(s_min, length(zone)); r_max <- rep_len(r_max, length(zone))
  out <- rep(NA_character_, length(zone))
  have <- !is.na(zone); has_s <- !is.na(s_min); has_r <- !is.na(r_max)
  out[have & !has_s & !has_r] <- "NO_BP"
  i <- have & has_s & has_r
  out[i] <- ifelse(zone[i] >= s_min[i], "S", ifelse(zone[i] <= r_max[i], "R", "I"))
  i <- have & has_s & !has_r
  out[i] <- ifelse(zone[i] >= s_min[i], "S", "NON-S")
  i <- have & !has_s & has_r
  out[i] <- ifelse(zone[i] <= r_max[i], "R", "NON-R")
  out
}

# Merges the MIC call and the zone call (see the rule table in the paper).
combine_one <- function(m, z, has_bp) {
  if (!has_bp) return("NO_BP")
  calls <- c(m, z)
  calls <- calls[!is.na(calls) & calls != "NO_BP"]
  if (length(calls) == 0) return(if (any(c(m, z) %in% "NO_BP")) "NO_BP" else "NO_CALL")
  if (length(calls) == 1) return(calls)
  if (calls[1] == calls[2]) return(calls[1])
  sir <- calls[calls %in% c("S", "I", "R")]
  if (length(sir) == 2) return("DISCORDANT")
  if (length(sir) == 1) {
    one_sided <- setdiff(calls, sir)
    clash <- (one_sided == "NON-S" && sir == "S") || (one_sided == "NON-R" && sir == "R")
    return(if (clash) "DISCORDANT" else sir)
  }
  "DISCORDANT"
}

#' Add MIC, zone and combined S/I/R calls
#'
#' @param d Data frame with `MIC`, `Zone`, `MIC_S_max`, `MIC_R_min`, `Zone_S_min` and `Zone_R_max`.
#' @return `d` with columns `MIC_call`, `Zone_call` and `SIR_final`. `SIR_final` can also be `DISCORDANT` or `NO_CALL`.
#' @examples
#' d <- data.frame(MIC = c(1, 16), Zone = c(10, 25), MIC_S_max = 2, MIC_R_min = 8,
#'                 Zone_S_min = 20, Zone_R_max = 12)
#' add_sir_calls(d)
#' @export
add_sir_calls <- function(d) {
  d$MIC_call  <- call_mic(d$MIC, d$MIC_S_max, d$MIC_R_min)
  d$Zone_call <- call_zone(d$Zone, d$Zone_S_min, d$Zone_R_max)
  has_bp <- !(is.na(d$MIC_S_max) & is.na(d$MIC_R_min) &
                is.na(d$Zone_S_min) & is.na(d$Zone_R_max))
  d$SIR_final <- mapply(combine_one, d$MIC_call, d$Zone_call, has_bp,
                        USE.NAMES = FALSE)
  d
}

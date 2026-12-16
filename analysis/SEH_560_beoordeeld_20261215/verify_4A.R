# Public regression tests for the frozen scorer. No fitting or patient records.
# --results additionally checks aggregate model estimates from an authorised run.
options(warn = 2)
source("analysis/SEH_560_beoordeeld_20261215/operate_4A.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(all(args %in% c("--results", "--thresholds", "--dca")))
near <- function(x, expected, tolerance = 1e-10) {
  stopifnot(length(x) == length(expected), all(is.finite(x)),
            max(abs(x - expected)) < tolerance)
}
# Synthetic fixtures from lock_4A.R and the frozen research kit
examples <- data.frame(
  age_years = c(50, 50, 40, 60, 45, 45),
  ruq_tenderness = c(0, 1, 0, 1, 0, NA),
  bilirubin_umol_L = c(16, 16, 6, 24, 7, 10),
  alt_U_L = c(32, 32, 14, 55, 18, 22)
)
z <- operate_4A(examples)
near(z$probability[1:5], c(0.143827968583832, 0.539253683574196,
  0.0339044867523069, 0.740696819029043, 0.0493051427042212), 1e-12)
stopifnot(identical(z$at_least_5pct, c(TRUE, TRUE, FALSE, TRUE, FALSE, NA)),
          is.na(z$probability[6]), z$status[6] == "missing")
for (name in names(examples)) {
  v <- examples[1, ]
  v[[name]] <- NA_real_
  stopifnot(is.na(operate_4A(v)$probability))
  v[[name]] <- -1
  s <- operate_4A(v)
  stopifnot(s$status == "invalid", is.na(s$probability))
}
message("Synthetic scoring and input checks passed.")
tab <- function(name) {
  path <- file.path("outputs/SEH_560_beoordeeld_20261215/models", paste0(name, ".csv"))
  if (!file.exists(path)) stop("Missing aggregate file: ", path)
  read.csv(path, stringsAsFactors = FALSE)
}
available <- function(x) x[x$sample == "available" & x$model == "4A", ]
if ("--results" %in% args) {
  cf <- available(tab("coefficients"))
  perf <- available(tab("performance"))
  stopifnot(identical(cf$term, c("intercept","age10","tender","log2_bili","log2_alt")),
            nrow(perf) == 11L, !anyDuplicated(perf$metric), all(perf$n == 463),
            all(perf$events == 71), all(perf$valid == 1000))
  near(cf$beta, c(-7.22776876744247, 0.320979229918659, 1.94119191882895,
                  0.714146081276461, 0.196486977659705))
  i <- match(c("AUC","Brier","CITL","Slope"), perf$metric)
  near(perf$corrected[i], c(0.821164775326254, 0.0990093438757547,
                           0.00677402016903781, 0.958074170918355))
  near(c(perf$lower[i[1]], perf$upper[i[1]]), c(0.772071579868876, 0.875975308578664))
  message("Available-sample coefficients and validation estimates match the frozen results.")
}
if ("--thresholds" %in% args) {
  x <- available(tab("s5_counts"))
  r <- subset(x, method == "OOB_mean" & threshold == 0.05)
  stopifnot(nrow(r) == 1, r$TP == 67, r$FP == 258, r$TN == 134, r$FN == 4)
  message("Out-of-bag classification at 5% matches the frozen counts.")
}
if ("--dca" %in% args) {
  r <- subset(tab("s7_selected"), threshold == 0.05)
  stopifnot(nrow(r) == 1)
  near(c(r$gain_all, r$gain_all_lo, r$gain_all_hi),
       c(0.622348527907242, -0.287904967602592, 1.4976469250881))
  message("Net benefit difference at 5% matches the frozen results.")
}

# 00_functions.R
# Small helper functions used by the analysis scripts.

# Read a .sql file and fill in @parameters
render_sql <- function(path, params) {
  sql <- paste(readLines(path, warn = FALSE), collapse = "\n")
  for (nm in names(params)) sql <- gsub(paste0("@", nm), params[[nm]], sql, fixed = TRUE)
  sql
}

# Run a script that may contain several statements separated by ";"
run_sql_script <- function(con, sql) {
  sql <- gsub("--[^\n]*", "", sql)                 # strip comments
  stmts <- trimws(strsplit(sql, ";")[[1]])
  for (s in stmts[nchar(stmts) > 0]) DBI::dbExecute(con, s)
}

# Standardized mean difference, optionally weighted
smd <- function(x, treat, w = rep(1, length(x))) {
  m1 <- weighted.mean(x[treat == 1], w[treat == 1])
  m0 <- weighted.mean(x[treat == 0], w[treat == 0])
  v1 <- sum(w[treat == 1] * (x[treat == 1] - m1)^2) / sum(w[treat == 1])
  v0 <- sum(w[treat == 0] * (x[treat == 0] - m0)^2) / sum(w[treat == 0])
  # pooled SD from the unweighted sample, so before/after values are comparable
  s1 <- var(x[treat == 1]); s0 <- var(x[treat == 0])
  denom <- sqrt((s1 + s0) / 2)
  if (denom == 0) return(0)
  (m1 - m0) / denom
}

# Greedy 1:1 nearest-neighbour matching on the logit of the propensity score,
# without replacement, with a caliper of 0.2 SD of the logit (Austin, 2011).
# Each unit of the SMALLER group is matched to the closest available unit of the
# larger group, in random order (a fixed seed keeps it reproducible).
match_1to1 <- function(ps, treat, caliper_sd = 0.2, seed = 2026) {
  lp <- qlogis(ps)
  caliper <- caliper_sd * sd(lp)
  g1 <- which(treat == 1); g0 <- which(treat == 0)
  focal <- if (length(g1) <= length(g0)) g1 else g0
  pool  <- if (length(g1) <= length(g0)) g0 else g1
  set.seed(seed)
  focal <- focal[sample.int(length(focal))]
  pair_id <- rep(NA_integer_, length(ps))
  used <- rep(FALSE, length(ps))
  k <- 0L
  for (i in focal) {
    avail <- pool[!used[pool]]
    if (length(avail) == 0) break
    d <- abs(lp[avail] - lp[i])
    if (min(d) <= caliper) {
      j <- avail[which.min(d)]
      k <- k + 1L
      pair_id[c(i, j)] <- k
      used[j] <- TRUE
    }
  }
  pair_id
}

# Disease-source design graph, effective sample size and design tiers.
# This file mirrors neff/graph.py and the design part of `neff check` in the Python package.

NEFF_INFER <- 40     # direct-edge n_eff at or above this value: adequate tier (Box 1 screening line)
MIN_DONORS <- 5      # donors per side for the consistency check and for null healthy sources
RHO_REJECT <- 0.5    # between-source consistency at or below this value moves adequate to limited

TIERS <- c("adequate", "limited", "confounded", "not graded")

# Connected components of an undirected graph given as a two-column edge matrix.
.components <- function(n, edges) {
  comp <- seq_len(n)
  if (is.null(edges) || nrow(edges) == 0) return(comp)
  adj <- vector("list", n)
  for (k in seq_len(nrow(edges))) {
    i <- edges[k, 1]; j <- edges[k, 2]
    adj[[i]] <- c(adj[[i]], j); adj[[j]] <- c(adj[[j]], i)
  }
  comp <- rep(0L, n); lab <- 0L
  for (s in seq_len(n)) {
    if (comp[s] != 0L) next
    lab <- lab + 1L; queue <- s; comp[s] <- lab
    while (length(queue)) {
      v <- queue[1]; queue <- queue[-1]
      for (w in adj[[v]]) if (comp[w] == 0L) { comp[w] <- lab; queue <- c(queue, w) }
    }
  }
  comp
}

# Moore-Penrose pseudo-inverse of a symmetric matrix, with the same relative cut-off as numpy.linalg.pinv(rcond = 1e-12).
.pinv <- function(A, rcond = 1e-12) {
  s <- svd(A)
  keep <- s$d > rcond * max(s$d)
  if (!any(keep)) return(matrix(0, ncol(A), nrow(A)))
  s$v[, keep, drop = FALSE] %*% (t(s$u[, keep, drop = FALSE]) / s$d[keep])
}

donor_table <- function(data, source, disease = "disease", donor = "donor") {
  d <- unique(data.frame(src = as.character(data[[source]]), dis = as.character(data[[disease]]),
                         don = as.character(data[[donor]]), stringsAsFactors = FALSE))
  tab <- tapply(d$don, list(d$src, d$dis), function(x) length(unique(x)))
  tab[is.na(tab)] <- 0L
  storage.mode(tab) <- "integer"
  tab[order(rownames(tab)), order(colnames(tab)), drop = FALSE]
}

design_graph <- function(tab, target = "normal", loo = TRUE) {
  # Columns and rows are addressed by position, not by name, so an empty dimname cannot break the lookup.
  # neff_check() and neff_units() leave out rows with a blank source or disease label before the table is built, as the Python package does.
  tab <- as.matrix(tab)
  srcs <- rownames(tab)
  dis <- sort(colnames(tab)[colSums(tab > 0) > 0])
  others <- setdiff(dis, target)
  cl <- function(d) tab[, match(d, colnames(tab))]
  degree <- vapply(others, function(d) sum(cl(d) > 0), numeric(1))
  out <- data.frame(disease = others, connected = rep(FALSE, length(others)), neff_graph = rep(0, length(others)),
                    neff_direct = rep(0, length(others)), degree = as.integer(degree),
                    loo_connected = rep(NA, length(others)), stringsAsFactors = FALSE)
  if (!(target %in% dis) || !length(others)) return(out)
  nodes <- c(paste0("S:", srcs), paste0("D:", dis))
  n <- length(nodes); idx <- setNames(seq_len(n), nodes)
  Lap <- matrix(0, n, n); edges <- NULL; w1 <- integer(0)
  for (si in seq_along(srcs)) for (d in dis) {
    w <- tab[si, match(d, colnames(tab))]
    if (w <= 0) next
    i <- si; j <- length(srcs) + match(d, dis)
    Lap[i, i] <- Lap[i, i] + w; Lap[j, j] <- Lap[j, j] + w
    Lap[i, j] <- Lap[i, j] - w; Lap[j, i] <- Lap[j, i] - w
    edges <- rbind(edges, c(i, j))
    if (w == 1) w1 <- c(w1, nrow(edges))
  }
  Lp <- .pinv(Lap)
  node <- function(d) length(srcs) + match(d, dis)
  comp <- .components(n, edges); t <- node(target)
  fragile <- character(0)
  if (loo) for (e in w1) {
    c2 <- .components(n, edges[-e, , drop = FALSE])
    for (d in others) {
      a <- node(d)
      if (comp[a] == comp[t] && c2[a] != c2[t]) fragile <- union(fragile, d)
    }
  }
  for (k in seq_along(others)) {
    d <- others[k]; a <- node(d)
    nd <- cl(d); nh <- cl(target)
    both <- nd > 0 & nh > 0
    out$neff_direct[k] <- if (any(both)) 4 * sum(1 / (1 / nd[both] + 1 / nh[both])) else 0
    if (comp[a] == comp[t]) {
      R <- Lp[a, a] + Lp[t, t] - 2 * Lp[a, t]
      out$connected[k] <- TRUE
      out$neff_graph[k] <- if (R > 0) 4 / R else Inf
      out$loo_connected[k] <- if (loo) !(d %in% fragile) else NA
    }
  }
  out
}

crossed_sources <- function(tab, disease, target = "normal", min_donors = MIN_DONORS) {
  tab <- as.matrix(tab)
  if (!(disease %in% colnames(tab)) || !(target %in% colnames(tab))) return(character(0))
  rownames(tab)[tab[, match(disease, colnames(tab))] >= min_donors & tab[, match(target, colnames(tab))] >= min_donors]
}

tier_of <- function(neff_direct, unreadable = FALSE) {
  if (unreadable) return("not graded")
  if (neff_direct >= NEFF_INFER) return("adequate")
  if (neff_direct > 0) return("limited")
  "confounded"
}

connection_of <- function(connected, neff_direct) {
  if (!connected) return("disconnected")
  if (neff_direct > 0) "direct" else "indirect only"
}

neff_reading <- function(neff) {
  if (neff <= 0) return("no direct contrast")
  if (neff >= NEFF_INFER) "adequate" else "limited"
}

refines_disease <- function(data, source, disease = "disease", target = "normal") {
  if (!(target %in% data[[disease]])) return(FALSE)
  all(tapply(data[[disease]], data[[source]], function(x) length(unique(x))) == 1)
}

multi_source_donors <- function(data, source, donor = "donor", disease = "disease") {
  # Grouped by donor ID only, as in the Python package; `disease` is unused. Rows with a blank source or donor ID are ignored.
  keep <- !(.is_blank(data[[source]]) | .is_blank(data[[donor]]))
  src <- as.character(data[[source]])[keep]; don <- as.character(data[[donor]])[keep]
  per <- lapply(split(src, don), function(x) sort(unique(x), method = "radix"))
  per <- per[vapply(per, length, integer(1)) > 1]
  out <- if (length(per)) per[order(names(per), method = "radix")] else list()
  out
}

# Most frequent level of a vector; ties go to the level seen first.
.modal <- function(x) {
  x <- as.character(x); u <- unique(x)
  u[which.max(tabulate(match(x, u)))]
}

# Rows whose source label is blank or NA-like are left out (a blank is not a source); the number of donors left out is returned.
.drop_no_source <- function(data, source, donor) {
  v <- trimws(as.character(data[[source]]))
  miss <- is.na(data[[source]]) | v %in% c("", "nan", "NaN", "NA", "None")
  n <- length(unique(as.character(data[[donor]])[miss]))
  if (n) message(sprintf('%d donor(s) have no label in "%s" and are left out; record their source to include them.', n, source))
  list(data = data[!miss, , drop = FALSE], n = n)
}

.is_blank <- function(x) is.na(x) | trimws(as.character(x)) %in% c("", "nan", "NaN", "NA", "None")

# Rows whose disease label is blank or NA-like are left out and their donors counted; a blank donor ID among the rows kept is an error.
.drop_no_disease <- function(data, disease, donor) {
  miss <- .is_blank(data[[disease]])
  n <- length(unique(as.character(data[[donor]])[miss]))
  if (n) message(sprintf('%d donor(s) have no label in "%s" and are left out; record their disease to include them.', n, disease))
  data <- data[!miss, , drop = FALSE]
  if (any(.is_blank(data[[donor]]))) stop(sprintf('blank or NA-like donor ID in column "%s"; give every row its donor', donor))
  list(data = data, n = n)
}

neff_check <- function(data, source, disease = "disease", donor = "donor", target = "normal",
                       batch_is_clinical = FALSE, min_donors = MIN_DONORS, loo = TRUE) {
  for (k in c(source, disease, donor)) if (!(k %in% names(data))) stop(sprintf('column "%s" not found', k))
  nl <- .drop_no_disease(data, disease, donor); data <- nl$data
  ns <- .drop_no_source(data, source, donor); data <- ns$data
  # One row per (donor, disease); each donor takes the most frequent level of the source column.
  key <- paste(data[[donor]], data[[disease]], sep = "\r")
  first <- !duplicated(key)
  dd <- data.frame(donor = as.character(data[[donor]][first]), disease = as.character(data[[disease]][first]),
                   stringsAsFactors = FALSE)
  dd$source <- as.character(tapply(data[[source]], key, .modal)[key[first]])
  tab <- donor_table(dd, "source", "disease", "donor")
  G <- design_graph(tab, target, loo)
  diseases <- sort(setdiff(unique(dd$disease), target))
  rows <- lapply(diseases, function(d) {
    g <- G[G$disease == d, ]
    if (!nrow(g)) g <- data.frame(disease = d, connected = FALSE, neff_graph = 0, neff_direct = 0, degree = 0L,
                                  loo_connected = NA, stringsAsFactors = FALSE)
    data.frame(disease = d, n_donor = length(unique(dd$donor[dd$disease == d])),
               tier = tier_of(g$neff_direct, batch_is_clinical), design = connection_of(g$connected, g$neff_direct),
               neff = g$neff_graph, neff_direct = g$neff_direct, degree = as.integer(g$degree),
               n_direct_sources = length(crossed_sources(tab, d, target, 1)),
               n_crossed_sources = length(crossed_sources(tab, d, target, min_donors)),
               loo_connected = g$loo_connected, stringsAsFactors = FALSE)
  })
  out <- if (length(rows)) do.call(rbind, rows) else data.frame()
  if (nrow(out)) out <- out[order(match(out$tier, TIERS), -out$neff_direct, -out$neff), ]
  rownames(out) <- NULL
  attr(out, "source_refines_disease") <- refines_disease(dd, "source", "disease", target)
  attr(out, "multi_source_donors") <- multi_source_donors(data, source, donor, disease)
  attr(out, "n_donor_no_source") <- ns$n
  attr(out, "n_donor_no_disease") <- nl$n
  out
}

# Design tier of every tissue, cell type and disease: one design graph per tissue and cell type, from donors with at
# least min_cells rows (cells) there. A donor recorded under a disease and as healthy counts as affected only.
neff_units <- function(data, source, cell_type, disease = "disease", donor = "donor", tissue = NULL, target = "normal",
                       min_cells = 50L, min_donors = MIN_DONORS, batch_is_clinical = FALSE) {
  for (k in c(source, cell_type, disease, donor, tissue)) if (!(k %in% names(data))) stop(sprintf('column "%s" not found', k))
  nl <- .drop_no_disease(data, disease, donor); data <- nl$data
  ns <- .drop_no_source(data, source, donor); data <- ns$data
  d <- data.frame(tissue = if (is.null(tissue)) "" else as.character(data[[tissue]]), ct = as.character(data[[cell_type]]),
                  dis = as.character(data[[disease]]), don = as.character(data[[donor]]), src = as.character(data[[source]]),
                  stringsAsFactors = FALSE)
  key <- do.call(paste, c(d, sep = "\r"))
  d <- d[!duplicated(key), ][tabulate(match(key, unique(key))) >= min_cells, ]
  both <- intersect(d$don[d$dis == target], d$don[d$dis != target])
  d <- d[!(d$dis == target & d$don %in% both), ]
  rows <- lapply(split(d, paste(d$tissue, d$ct, sep = "\r")), function(m) {
    g <- design_graph(donor_table(m, "src", "dis", "don"), target, loo = FALSE)
    if (!nrow(g)) return(NULL)
    count <- function(x) length(unique(m$don[m$dis == x]))
    na <- vapply(g$disease, count, numeric(1), USE.NAMES = FALSE); nh <- count(target)
    data.frame(tissue = m$tissue[1], cell_type = m$ct[1], disease = g$disease, affected = as.integer(na), healthy = as.integer(nh),
               neff_direct = g$neff_direct, design_tier = vapply(g$neff_direct, tier_of, character(1), unreadable = batch_is_clinical),
               enough_donors = na >= min_donors & nh >= min_donors, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) return(data.frame())
  out <- out[order(out$tissue, out$cell_type, out$disease), ]
  rownames(out) <- NULL
  attr(out, "n_donor_no_source") <- ns$n
  attr(out, "n_donor_no_disease") <- nl$n
  out
}

neff_python <- function(args, command = "neff") {
  exe <- Sys.which(command)
  if (!nzchar(exe)) stop("the Python package 'neff' is not on the PATH; install it from the neff-python folder of this repository (pip install ./neff-python)")
  # system2 does not quote: an argument with a space (a disease name) would be split
  system2(exe, shQuote(args, type = if (.Platform$OS.type == "windows") "cmd" else "sh"))
}

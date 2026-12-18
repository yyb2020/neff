# Donors with a blank source label are left out and counted:
# 38 of 40 donors lose their source, which leaves 1 v 1 (n_eff 2, limited).
library(neffr)
d <- data.frame(donor = 1:40, disease = rep(c("D", "normal"), each = 20), study = "A", cell = "x", stringsAsFactors = FALSE)
stopifnot(abs(neff_check(d, "study")$neff_direct - 40) < 1e-8)
for (bad in list(NA_character_, " ", "NA", "")) {
  e <- d; e$study[c(1:19, 21:39)] <- bad
  r <- suppressMessages(neff_check(e, "study"))
  stopifnot(attr(r, "n_donor_no_source") == 38, abs(r$neff_direct - 2) < 1e-8, r$tier == "limited")
  u <- suppressMessages(neff_units(e, "study", "cell", min_cells = 1L))
  stopifnot(attr(u, "n_donor_no_source") == 38, abs(u$neff_direct - 2) < 1e-8)
}

# Blank disease labels and donor IDs: rows without a disease label are left out and their donors counted;
# a blank donor ID is an error.
want <- 4 / (1 / 17 + 1 / 18)
for (bad in list(NA_character_, " ", "NA", "")) {
  e <- d; e$disease[c(1:3, 21:22)] <- bad
  r <- suppressMessages(neff_check(e, "study"))
  stopifnot(nrow(r) == 1, r$disease == "D", r$n_donor == 17, attr(r, "n_donor_no_disease") == 5, attr(r, "n_donor_no_source") == 0,
            abs(r$neff_direct - want) < 1e-8, r$tier == "limited")
  u <- suppressMessages(neff_units(e, "study", "cell", min_cells = 1L))
  stopifnot(nrow(u) == 1, u$affected == 17, u$healthy == 18, attr(u, "n_donor_no_disease") == 5, abs(u$neff_direct - want) < 1e-8)
  e <- d; e$donor[1] <- bad
  stopifnot(inherits(try(neff_check(e, "study"), silent = TRUE), "try-error"),
            inherits(try(neff_units(e, "study", "cell", min_cells = 1L), silent = TRUE), "try-error"))
}
# Tables without blanks are untouched and carry a count of 0.
stopifnot(attr(neff_check(d, "study"), "n_donor_no_disease") == 0, attr(neff_units(d, "study", "cell", min_cells = 1L), "n_donor_no_disease") == 0)
# Donors in more than one source: the same donor ID labelled affected in source A and healthy in source B is reported
# (IDs are compared regardless of disease label); rows with a blank source or donor ID are ignored.
m <- data.frame(donor = c(paste0("A", 0:19), paste0("B", 0:9), paste0("A", 0:9)),
                disease = rep(c("D", "normal", "D", "normal"), each = 10),
                source = rep(c("A", "B"), each = 20), stringsAsFactors = FALSE)
ms <- multi_source_donors(m, "source")
stopifnot(length(ms) == 10, identical(names(ms), paste0("A", 0:9)), identical(ms[["A0"]], c("A", "B")))
stopifnot(identical(attr(neff_check(m, "source"), "multi_source_donors")[["A0"]], c("A", "B")))
e <- m; e$source[31] <- " "; e$donor[32] <- NA
ms <- multi_source_donors(e, "source")
stopifnot(length(ms) == 8, !("A0" %in% names(ms)), !("A1" %in% names(ms)))
stopifnot(length(multi_source_donors(d, "study")) == 0)
cat("neffr input tests passed\n")

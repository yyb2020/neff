\name{neff_units}
\alias{neff_units}
\title{Design tier of every tissue and cell type}
\description{
Builds one design graph for each tissue and cell type, from the donors with enough cells there, and returns the
direct-edge effective sample size and the design tier of every disease. A donor recorded both under a disease and as
healthy counts as affected only. The tier is set by the design alone: \code{neff calibrate} and \code{neff estimate} of the
Python package also test whether the sources agree.
}
\usage{
neff_units(data, source, cell_type, disease = "disease", donor = "donor",
           tissue = NULL, target = "normal", min_cells = 50L,
           min_donors = MIN_DONORS, batch_is_clinical = FALSE)
}
\arguments{
\item{data}{a data frame with one row per cell, or one row per donor and cell type with \code{min_cells = 1}.}
\item{source, cell_type, disease, donor}{column names.}
\item{tissue}{name of the tissue column, or \code{NULL} for one tissue.}
\item{target}{the healthy level of the disease column.}
\item{min_cells}{rows a donor needs in a cell type to be counted.}
\item{min_donors}{affected and healthy donors needed for \code{enough_donors}.}
\item{batch_is_clinical}{\code{TRUE} when the source column records the clinical grouping, so no source is known.}
}
\value{
A data frame with columns \code{tissue}, \code{cell_type}, \code{disease}, \code{affected}, \code{healthy},
\code{neff_direct}, \code{design_tier} and \code{enough_donors}, and attributes \code{n_donor_no_source} and \code{n_donor_no_disease}: rows whose
source or disease label is blank or NA-like are left out and their donors counted; a blank donor ID is an error.
}
\examples{
donors <- data.frame(donor = c(paste0("p", 1:6), paste0("h", 1:6)),
                     disease = rep(c("D", "normal"), each = 6),
                     study = rep(c("A", "A", "A", "B", "B", "B"), 2),
                     cell_type = "macrophage")
neff_units(donors, source = "study", cell_type = "cell_type", min_cells = 1)
}

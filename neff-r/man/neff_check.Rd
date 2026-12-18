\name{neff_check}
\alias{neff_check}
\alias{refines_disease}
\alias{multi_source_donors}
\title{Design check of an atlas donor table}
\description{
Reduces a cell-, sample- or donor-level table to one row per donor and disease, each donor taking the most frequent level
of the source column, builds the design graph and returns one row per disease, ordered by tier.
\code{refines_disease} reports whether every level of the source column holds a single disease label, and
\code{multi_source_donors} lists donor IDs recorded in more than one source; disease labels are not compared (the
\code{disease} argument is unused) and rows with a blank source or donor ID are ignored.
}
\usage{
neff_check(data, source, disease = "disease", donor = "donor", target = "normal",
           batch_is_clinical = FALSE, min_donors = MIN_DONORS, loo = TRUE)
refines_disease(data, source, disease = "disease", target = "normal")
multi_source_donors(data, source, donor = "donor", disease = "disease")
}
\arguments{
\item{data}{a data frame.}
\item{source, disease, donor}{column names.}
\item{target}{the healthy level of the disease column.}
\item{batch_is_clinical}{\code{TRUE} when the source column records the clinical grouping, so no source is known.}
\item{min_donors}{donors per side counted in \code{n_crossed_sources}.}
\item{loo}{whether to run the leave-one-donor-out connectivity check.}
}
\value{
A data frame with columns \code{disease}, \code{n_donor}, \code{tier}, \code{design}, \code{neff}, \code{neff_direct},
\code{degree}, \code{n_direct_sources}, \code{n_crossed_sources} and \code{loo_connected}, and attributes
\code{source_refines_disease}, \code{multi_source_donors}, \code{n_donor_no_source} and \code{n_donor_no_disease}. Rows whose source label is blank
or NA-like are left out, and the number of donors left out is given in \code{n_donor_no_source}. Rows with a blank
disease label are left out and their donors counted in \code{n_donor_no_disease}; a blank donor ID is an error.
}
\examples{
cells <- data.frame(donor = c(paste0("p", 1:6), paste0("h", 1:6)),
                    disease = rep(c("D", "normal"), each = 6),
                    study = rep(c("A", "A", "A", "B", "B", "B"), 2))
neff_check(cells, source = "study")
}

\name{design_graph}
\alias{design_graph}
\alias{donor_table}
\alias{crossed_sources}
\title{Disease--source design graph}
\description{
\code{donor_table} counts unique donors per source and disease. \code{design_graph} computes, for every disease other
than the healthy level, connectivity to the healthy node, the graph effective sample size \eqn{4/R_{eff}}, the direct-edge
effective sample size \eqn{4 \sum_s (1/n_{s,d} + 1/n_{s,h})^{-1}} over sources holding both sides, the number of sources
holding the disease, and whether the connection survives the removal of any single donor. \code{crossed_sources} lists
the sources holding at least \code{min_donors} donors on each side.
}
\usage{
donor_table(data, source, disease = "disease", donor = "donor")
design_graph(tab, target = "normal", loo = TRUE)
crossed_sources(tab, disease, target = "normal", min_donors = MIN_DONORS)
}
\arguments{
\item{data}{a data frame with one row per donor, sample or cell.}
\item{source, disease, donor}{column names.}
\item{tab}{a matrix of donor counts, sources in rows and diseases in columns, as returned by \code{donor_table}.}
\item{target}{the healthy level of the disease column.}
\item{loo}{whether to run the leave-one-donor-out connectivity check.}
\item{min_donors}{donors required on each side.}
}
\value{
\code{donor_table}: an integer matrix. \code{design_graph}: a data frame with columns \code{disease}, \code{connected},
\code{neff_graph}, \code{neff_direct}, \code{degree} and \code{loo_connected} (\code{NA} for diseases not connected).
\code{crossed_sources}: a character vector.
}
\examples{
tab <- matrix(c(5, 0, 5, 7), 2, dimnames = list(c("s1", "s2"), c("D", "normal")))
design_graph(tab)
}

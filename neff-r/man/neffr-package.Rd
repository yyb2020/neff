\name{neffr-package}
\alias{neffr-package}
\alias{neffr}
\docType{package}
\title{Disease comparisons in integrated expression atlases}
\description{
Assess which comparisons between affected and healthy donors are supported
by the study design. A source can be a study, laboratory or processing batch.
}
\details{
Use \code{\link{neff_check}} for an overview of the atlas and
\code{\link{neff_units}} for separate results by tissue and cell type.
The direct effective sample size counts contributions from sources that
include both groups. Five affected and five healthy donors in one source
give \eqn{n_{eff} = 10}.

The graph estimate also allows indirect connections through other diseases
under an additive source model. It is \eqn{n_{eff} = 4/R_{eff}}, where
\eqn{R_{eff}} is the effective resistance between disease and healthy nodes
in a graph with donor counts as conductances.

The design checks run in R. For gene expression estimates, calibration,
marker comparisons and batch correction, \code{\link{neff_python}} calls
the separately installed \code{neff} command on the system path.
}
\seealso{\code{\link{design_graph}}, \code{\link{tier_of}}, \code{\link{multi_source_donors}}}
\keyword{package}

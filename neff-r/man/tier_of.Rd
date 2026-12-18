\name{tier_of}
\alias{tier_of}
\alias{connection_of}
\alias{neff_reading}
\title{Design tier of a disease contrast}
\description{
The tiers of Box 1, read from the design alone: \code{"adequate"} where the direct-edge effective sample size reaches 40,
\code{"limited"} where it is above zero and below 40, \code{"confounded"} where the disease has no direct edge, and
\code{"not graded"} where the only recorded source column is the clinical grouping itself. Moving an adequate record to
limited when its sources disagree, or when their agreement cannot be tested and no single source reaches 40, needs expression data and is done by the Python command \code{neff calibrate}.
}
\usage{
tier_of(neff_direct, unreadable = FALSE)
connection_of(connected, neff_direct)
neff_reading(neff)
}
\arguments{
\item{neff_direct}{direct-edge effective sample size.}
\item{unreadable}{\code{TRUE} when no source is recorded apart from the clinical grouping.}
\item{connected}{whether the disease is connected to the healthy node.}
\item{neff}{an effective sample size.}
}
\value{A character string.}
\examples{
tier_of(12)
tier_of(40)
connection_of(TRUE, 0)
}

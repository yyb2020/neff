\name{neff_python}
\alias{neff_python}
\title{Run a command of the Python package neff}
\description{
Calls the command-line tool of the Python package \code{neff} (installed from this repository) for the steps that need
expression data: \code{calibrate}, \code{estimate}, \code{markers}, \code{evaluate} and \code{correct}.
}
\usage{
neff_python(args, command = "neff")
}
\arguments{
\item{args}{a character vector of arguments, for example \code{c("calibrate", "pseudobulk.h5ad", "samples.csv")}.}
\item{command}{the name of the executable.}
}
\value{The exit status returned by \code{\link{system2}}.}
\examples{
\dontrun{neff_python("selftest")}
}

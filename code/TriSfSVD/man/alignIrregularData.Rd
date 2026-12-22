\name{alignIrregularData}
\alias{alignIrregularData}
\title{Align Subject-Specific Observations on Feature-Specific Time Grids}
\description{
Constructs each feature's sorted union of observed times and places all
subjects' values on that grid, using NA for unobserved entries.
}
\usage{alignIrregularData(X, times)}
\arguments{
  \item{X}{A nested list indexed by subject, then feature. Each element is a
    numeric vector of measurements; NA values are allowed. Use numeric(0)
    for a subject-feature pair with no measurements.}
  \item{times}{A matching nested list of numeric observation times. Times may
    be unsorted, but must be finite and cannot repeat within one subject-feature
    pair. Every time vector must match its measurement vector's length.}
}
\value{
  A list with \code{X}, the aligned nested list, and \code{time_grid}, a list of
  strictly increasing time vectors, one per feature. These can be passed to
  \code{Trisfsvd(X = aligned$X, time_grid = aligned$time_grid, ...)}.
}
\details{
  Only times with nonmissing values enter the union. A feature with no observed
  values is rejected. The same feature order must be used for every subject.
  Times are matched exactly; no rounding, interpolation, imputation, or averaging
  is performed. Different features can have different grids and grid lengths.
}
\examples{
values <- list(list(c(2, 4)), list(c(6, 8)))
times <- list(list(c(1, 5)), list(c(3, 5)))
aligned <- alignIrregularData(values, times)
aligned$time_grid[[1]]  # 1, 3, 5
aligned$X[[1]][[1]]    # 2, NA, 4
aligned$X[[2]][[1]]    # NA, 6, 8
}

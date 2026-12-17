\name{vm.lasso}
\alias{vm.lasso}
\alias{vm.alasso}
\title{
LASSO and ALASSO von Mises regression
}

\description{
LASSO and ALASSO von Mises regression.
}

\usage{
vm.lasso(y, x, rads = TRUE, lambda = NULL, nlambda = 100, tol = 1e-10,
maxit = 500, xnew = NULL, ncores = 1)

vm.alasso(y, x, rads = TRUE, lambda = NULL, nlambda = 100, init = NULL,
tol = 1e-10, maxit = 500, xnew = NULL, ncores = 1)
}

\arguments{
\item{y}{
A vector with the circular data expressed in radians, or angles. It can also
be a matrix with Euclidean representation of the angles.
}
\item{x}{
The independent variable(s). Can be Euclidean or categorical (factor variables).
}
\item{rads}{
If the response is expressed in angles set this to FALSE.
}
\item{lambda}{A vector with the sequence of \eqn{\lambda} values. If not supplied
this is computed internally.
}
\item{nlambda}{
The number of \eqn{\lambda} values to use, if the sequence is not provided.
}
\item{tol}{
The tolerance value to terminate the linearised LASSO at each value of \eqn{\lambda}.
}
\item{init}{
Do you have initial values to begin the adaptive LASSO? If not, these are
computed internally.
}
\item{maxit}{
The maximum number of iterations to perfom the linearized LASSO at each value of
\eqn{\lambda}.
}
\item{xnew}{
The new values of some independent variable(s) whose circular values you want
to predict. The can be Euclidean or categorical. If you have no new x values,
leave it NULL (default).
}
\item{ncores}{
The number of cores to use. If greater than 1, parallel computing will take
place.
}
}

\details{
The functions perform LASSO and adaptive LASSO von Mises regression.
}

\value{
A list including:
\item{runtime}{
The runtime of the algorithm.
}
\item{be}{
A list with the matrices of estimated regression coefficients for each value of
\eqn{\lambda}.
}
\item{info}{
A matrix with the value of the maximised log-likelihood for each value of
\eqn{\lambda}.
}
\item{pf}{
The adaptive weights used in adaptive LASSO. A vector with the inverted norm
of each set of regression coefficients.
}
\item{est}{
If xnew is not NULL, this contains a list with the estimated response values
in their Euclidean representation, for each value of \eqn{\lambda}.
}
}

\references{
Tsagris M., Adam C., Perdikis T. and Pantazis Y. (2026).
Sparse von Mises circular-linear regression using the circular LASSO and
circular \eqn{\gamma}-OMP algorithms
https://www.researchgate.net/publication/419457552_Sparse_von_Mises_circular-linear_regression_using_the_circular_LASSO_and_circular_g-OMP_algorithms#fullTextFileContent

Friedman J. H., Hastie T. and Tibshirani R. (2010). Regularization paths for
generalized linear models via coordinate descent. Journal of statistical software, 33, 1-22.

Paine P.J., Preston, S.P. Tsagris M. and Wood Andrew T.A. (2020).
Spherical regression models with general covariates and anisotropic errors.
Statistics and Computing, 30(1): 153--165.
}

\author{
Michail Tsagris and Christos Adam.

R implementation and documentation: Michail Tsagris \email{mtsagris@uoc.gr} and
Christos Adam \email{econp266@econ.soc.uoc.gr}.
}
%\note{
%%  ~~further notes~~
%}
\seealso{
\code{\link{vm.gomp}
}
}

\examples{
x <- matrix( rnorm(500 * 50), ncol = 50)
y <- runif(500, 0, 2 * pi)
mod <- vm.lasso(y, x)
}

\name{cv.vm.lasso}
\alias{cv.vm.lasso}
\alias{cv.vm.alasso}
\title{
Cross-validation for the LASSO and ALASSO von Mises regression
}

\description{
Cross-validation for the LASSO and ALASSO von Mises regression.
}

\usage{
cv.vm.lasso(y, x, rads = TRUE, lambda = NULL, nlambda = 100, tol = 1e-10,
maxit = 500, folds = NULL, nfolds = 10, model = FALSE, ncores = 1)

cv.vm.alasso(y, x, rads = TRUE, lambda = NULL, nlambda = 100, tol = 1e-10,
maxit = 500, folds = NULL, nfolds = 10, model = FALSE, ncores = 1)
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
\item{nfolds}{
The number of folds to create.
}
\item{folds}{
If you aleady have the list with the folds pass it here.
}
\item{model}{
Do you want to return the model with the optimal \eqn{\lambda} value?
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
\item{fit}{
A matrix with two columns, the values of \eqn{\lambda} and the predictive
performance for that value of \eqn{\lambda}.
}
\item{perf}{
The optimal value of \eqn{\lambda} and its associated predictive performance.
}
\item{be}{
A matrix with estimated regression coefficients for the optimal value of
\eqn{\lambda}, if model = TRUE.
}
}

%\references{
%}

\author{
Michail Tsagris and Christos Adam.

R implementation and documentation: Michail Tsagris \email{mtsagris@uoc.gr} and
Christos Adam \email{econp266@econ.soc.uoc.gr}.
}
%\note{
%%  ~~further notes~~
%}
\seealso{
\code{\link{vm.lasso}, \link{cv.vm.gomp}
}
}

\examples{
x <- matrix( rnorm(500 * 50), ncol = 50)
y <- runif(500, 0, 2 * pi)
mod <- vm.lasso(y, x)
}

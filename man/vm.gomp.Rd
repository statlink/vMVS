\name{vm.gomp}
\alias{vm.gomp}
\title{
The gama-Orthogonal Matching Pursuit (gamma-OMP) algorithm for the von Mises
regression
}

\description{
The \eqn{\gamma}-Orthogonal Matching Pursuit (\eqn{\gamma}-OMP) algorithm for
the von Mises regression.
}

\usage{
vm.gomp(y, x, rads = TRUE, alpha = 0.05, R = 499L, sequential = FALSE,
tol = 1e-6, maxiters = 500L, ncores = 1L)
}

\arguments{
\item{y}{
A vector with the circular data expressed in radians, or angles. It can also
be a matrix with Euclidean representation of the angles.
}
\item{x}{
A matrix with continuous data, where the rows denote the observations and the
columns are the variables.
}
\item{rads}{
If the response is expressed in angles set this to FALSE.
}
\item{alpha}{
The significance level.
}
\item{R}{
How many permutations to perform for the hypothesis testing of each candidate
predictor variable
}
\item{sequential}{
If you set this equal to TRUE, the following takes place. Instead of performing R permutations,
it performs 199 permutations. If the p-value is less than 0.005 or greater than \eqn{\alpha}*R,
then the hypothesis testing stops and this is the p-value. Otherwise the hypothesis testing procedure
runs the extra permutations (R - 199 + 2) and computes the p-value.
}
\item{tol}{
The tolerance value to terminate the Newton-Raphson algorithm.
}
\item{maxiters}{
The maximum number of iterations allowed in the Newton-Raphson algorithm.
}
\item{ncores}{
The number of cores to use. If greater than 1, parallel computing will take
place.
}
}

\details{
The \eqn{\gamma}-OMP adopted to the von Mises regression.
}

\value{
A list including:
\item{runtime}{
The runtime of the algorithm.
}
\item{pvalue.res}{
A matrix with three columns. The selected variable(s), the log-likelihood
with each selected variable and the p-value of each selected variable.
}
\item{ebic.res}{
The same matrix as above, but with the variables that remaing after applying
the extended BIC (eBIC) of Chen and Chen (2012) as an extra filter.
}
}

\references{
Tsagris M., Papadovasilakis Z., Lakiotaki K. and Tsamardinos I. (2022).
The \eqn{\gamma}-OMP algorithm for feature selection with application to gene
expression data. IEEE/ACM Transactions on Computational Biology and
Bioinformatics, 19(2): 1214--1224.

Paine P.J., Preston, S.P. Tsagris M. and Wood Andrew T.A. (2020).
Spherical regression models with general covariates and anisotropic errors.
Statistics and Computing, 30(1): 153--165.

Chen J. and Chen Z. (2012). Extended BIC for small-n-large-P sparse GLM.
Statistica Sinica, 22(2): 555--574.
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
\code{ \link{cv.vm.gomp}, \link{vm.reg}
}
}

\examples{
x <- matrix( rnorm(500 * 50), ncol = 50)
y <- runif(500, 0, 2 * pi)
a <- vm.gomp(y, x)
}


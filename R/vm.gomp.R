vm.gomp <- function(y, x, rads = TRUE, alpha = 0.05, R = 499L, sequential = FALSE, tol = 1e-6,
                    maxiters = 500L, ncores = 1L) {

  runtime <- proc.time()
  if ( !is.matrix(y) )  y <- angles_to_xy_rcpp(y, rads, ncores = 1L)
  x <- as.matrix(x)

  dm <- dim(x)
  n <- dm[1]   ;   p <- dm[2]
  ind <- 1:p

  ## detect constant columns BEFORE standardising (standardise gives 0/0 = NaN for them)
  ## relative tolerance, so that columns measured in very small units are not flagged
  vx <- Rfast::colVars(x)
  const <- which( vx == 0  |  vx <= 1e-12 * Rfast::colmeans(x)^2 )
  x <- Rfast::standardise(x)
  ssx <- n - 1                 ## every standardised column has sum of squares n - 1
  if ( length(const) > 0 ) {
    x[, const] <- 0   ;   ind[const] <- 0
  }
  p.eff <- p - length(const)   ## number of genuine candidate predictors (used by the eBIC)
  maxk <- min(p.eff, n - 3)    ## largest model allowed

  ## candidate with the largest normalised association with the residuals:
  ##   g_j / ||v_j||^2,  g_j = ||R' x_j||^2,  v_j = residual of x_j after projecting it on [1, x_S],
  ##   ||v_j||^2 = (n - 1)(1 - R^2_{j|S}).
  ## At the first step (cols = NULL) ||v_j||^2 = n - 1 for all j, so g_j alone gives the same ranking.
  ## Candidates (numerically) collinear with the selected set (1 - R^2_{j|S} <= 1e-6, i.e. VIF >= 1e6)
  ## are returned in drop and removed permanently by the caller.
  pick <- function(res, ii, cols = NULL) {
    if ( length(ii) == 0 )  return( list(sel = NA, drop = NULL) )
    g <- Rfast::eachcol.apply(x, res[, 1], indices = ii)^2 + Rfast::eachcol.apply(x, res[, 2], indices = ii)^2
    if ( is.null(cols) ) {
      crit <- g
      drop <- NULL
    } else {
      qrs <- qr( cbind(1, x[, cols, drop = FALSE]) )
      V <- qr.resid( qrs, x[, ii, drop = FALSE] )
      den <- Rfast::colsums(V^2)            ## ||v_j||^2 = (n - 1)(1 - R^2_{j|S})
      ok <- den / ssx > 1e-6
      drop <- ii[!ok]
      crit <- numeric( length(ii) )
      crit[ok] <- g[ok] / den[ok]
    }
    if ( !any(crit > 0) )  return( list(sel = NA, drop = drop) )
    list( sel = ii[ which.max(crit) ], drop = drop )
  }

  ## permutation p-value with B permutations for the candidate xk given the selected set xs
  ## (xs = NULL: null model). Returns 1 (i.e. stop) if the test fails or is non-finite.
  permp <- function(xk, xs, B) {
    val <- tryCatch(
      if ( is.null(xs) ) {
        perm.reg0(y, xk, R = B, tol = tol, maxiters = maxiters, ncores = ncores)
      } else  perm.reg1(y, x = xk, xsel = xs, R = B, tol = tol, maxiters = maxiters, ncores = ncores),
                        error = function(e) NA )
    if ( length(val) != 1 || !is.finite(val) )  1  else  val
  }

  ## the test actually used: either R permutations at once, or 199 first and the
  ## remaining R - 199 only if the decision is still open (total = R permutations)
  pval <- function(sel, sela) {
    xk <- x[, sel, drop = FALSE]
    xs <- if ( length(sela) == 0 )  NULL  else  x[, sela, drop = FALSE]
    if ( !sequential || R <= 199 )  return( permp(xk, xs, R) )
    ep <- permp(xk, xs, 199)
    s1 <- round(ep * 200) - 1                       ## exceedances among the first 199
    if ( s1 == 0  ||  s1 + 1 > alpha * (R + 1) )  return(ep)
    R2 <- R - 199
    ep2 <- permp(xk, xs, R2)
    s2 <- round(ep2 * (R2 + 1)) - 1                 ## exceedances among the remaining R2
    (s1 + s2 + 1) / (R + 1)
  }

  ## null model: vMF on the circle = von Mises, same log-likelihood scale as vm.reg
  lik <- Rfast::vmf.mle(y, tol = tol)$loglik
  yc <- Rfast::eachrow( y, Rfast::colmeans(y), oper = "-" )
  sel <- pick( yc, ind[ind > 0] )$sel
  sela <- NULL
  rho <- if ( is.na(sel) )  c(0, 1)  else  c( 0, pval(sel, NULL) )

  i <- 2
  while ( rho[i] < alpha  &&  length(sela) < maxk ) {
    i <- i + 1
    sela <- c(sela, sel)
    ind[sela] <- 0

    xs <- x[, sela, drop = FALSE]
    mod <- tryCatch( vm.reg(y, xs, xnew = xs, tol = tol, maxiters = maxiters, ncores = 1L),
                     error = function(e) NULL )
    if ( is.null(mod) || !is.finite(mod$loglik) || any( !is.finite(mod$est) ) ) {
      sela <- sela[-length(sela)]
      rho[i] <- 1
      break
    }
    lik[i - 1] <- mod$loglik
    ## E(y) = A1(kappa_i) * mu_i; A1 recomputed from the final kappa_i
    A1 <- besselI(mod$ki, 1, expon.scaled = TRUE) / besselI(mod$ki, 0, expon.scaled = TRUE)
    res <- y - mod$est * as.vector(A1)

    pk <- pick( res, ind[ind > 0], sela )
    ind[pk$drop] <- 0   ## collinear with the selected set now, so also later (the span only grows)
    sel <- pk$sel

    rho[i] <- if ( is.na(sel) )  1  else  pval(sel, sela)
  }

  len <- length(sela)
  pvalue.res <- cbind( c(0, sela), lik[1:(len + 1)], c(NA, rho[seq_len(len) + 1]) )
  colnames(pvalue.res) <- c("Selected", "log-likelihood", "p-value")

  ebic.res <- NULL
  if ( len > 0 ) {
    k <- 0:len
    gam <- max( 0, min( 1, 1 - log(n) / ( 2 * log(p.eff) ) + 0.05 ) )
    ## each covariate adds 2 coefficients in vm.reg (one per column of be)
    ebic <-  -2 * pvalue.res[, 2] + 2 * k * log(n) + 2 * gam * lchoose(p.eff, k)
    khat <- which.min(ebic)
    ebic.res <- cbind( pvalue.res[1:khat, , drop = FALSE], eBIC = ebic[1:khat] )
  }

  runtime <- proc.time() - runtime
  list(runtime = runtime, pvalue.res = pvalue.res, ebic.res = ebic.res)
}
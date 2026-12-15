vm.gomp <- function(y, x, rads = TRUE, alpha = 0.05, R = 499L, sequential = FALSE, tol = 1e-6,
                    maxiters = 500L, ncores = 1L) {

  runtime <- proc.time()
  if ( !is.matrix(y) )  y <- angles_to_xy_rcpp(y, rads, ncores = 1L)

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

  pick <- function(res, ii, cols = NULL) {
    if ( length(ii) == 0 )  return( list(sel = NA, drop = NULL) )
    r <- Rfast::eachcol.apply(x, res[, 1], indices = ii)^2 + Rfast::eachcol.apply(x, res[, 2], indices = ii)^2
    o <- order(r, decreasing = TRUE)
    cand <- ii[o][ r[o] > 0 ]
    if ( is.null(cols) )  return( list(sel = cand[1], drop = NULL) )
    qrs <- qr( cbind(1, x[, cols, drop = FALSE]) )
    drop <- NULL
    for ( k in cand ) {
      e <- qr.resid( qrs, x[, k] )
      if ( sum(e^2) / ssx > 1e-6 )  return( list(sel = k, drop = drop) )
      drop <- c(drop, k)
    }
    list(sel = NA, drop = drop)
  }

  ## von Mises regression on the given columns; NULL if it fails or is non-finite
  fitvm <- function(cols) {
    xs <- x[, cols, drop = FALSE]
    m <- tryCatch( vMVS::vm.reg(y, xs, xnew = xs, tol = tol, maxiters = maxiters, ncores = ncores),
                   error = function(e) NULL )
    if ( is.null(m) || !is.finite(m$loglik) || any( !is.finite(m$est) ) )  NULL  else  m
  }

  ## p-value of a permutation test; 1 (i.e. stop) if it fails or is non-finite
  ptest <- function(expr) {
    val <- tryCatch( expr, error = function(e) NA )
    if ( length(val) != 1 || !is.finite(val) )  1  else  val
  }

  ## permutation p-value with B permutations, for the candidate xk given the selected set xs
  ## (xs = NULL means the null model). Assumes perm.reg0/perm.reg1 return (s + 1) / (B + 1),
  ## where s = number of permuted statistics >= the observed one.
  permp <- function(xk, xs, B) {
    if ( is.null(xs) ) {
      ptest( vMVS::perm.reg0( y, xk, R = B, tol = tol, maxiters = maxiters, ncores = ncores ) )
    } else {
      ptest( vMVS::perm.reg1( y, x = xk, xsel = xs, R = B, tol = tol,
                              maxiters = maxiters, ncores = ncores ) )
    }
  }

  ## the test actually used: either R permutations at once, or 199 first and the
  ## remaining R - 199 only if the decision is still open (total = R permutations)
  pval <- function(sel, sela) {
    xk <- x[, sel, drop = FALSE]
    xs <- if ( length(sela) == 0 )  NULL  else  x[, sela, drop = FALSE]
    if ( !sequential || R <= 199 )  return( permp(xk, xs, R) )
    ep <- permp(xk, xs, 199)
    s1 <- round(ep * 200) - 1                       ## exceedances among the first 199
    if ( s1 == 0  ||  s1 + 1 > alpha * (R + 1) )  return(ep)   ## decision already clear
    R2 <- R - 199
    ep2 <- permp(xk, xs, R2)
    s2 <- round(ep2 * (R2 + 1)) - 1                 ## exceedances among the remaining R2
    (s1 + s2 + 1) / (R + 1)
  }

  ## null model: vMF on the circle = von Mises, so its loglik is on the same scale as
  ## vm.reg's, provided vm.reg includes the -n * log(2 * pi) constant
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

    mod <- fitvm(sela)
    if ( is.null(mod) ) {
      sela <- sela[-length(sela)]
      rho[i] <- 1
      break
    }
    lik[i - 1] <- mod$loglik
    res <- y - mod$est * mod$A1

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
    ## each covariate adds 2 coefficients in vm.reg (one per coordinate of the mean direction);
    ## change 2 * k to k if it adds only one
    ebic <-  -2 * pvalue.res[, 2] + 2 * k * log(n) + 2 * gam * lchoose(p.eff, k)
    khat <- which.min(ebic)
    ebic.res <- cbind( pvalue.res[1:khat, , drop = FALSE], eBIC = ebic[1:khat] )
  }

  runtime <- proc.time() - runtime
  list(runtime = runtime, pvalue.res = pvalue.res, ebic.res = ebic.res)
}

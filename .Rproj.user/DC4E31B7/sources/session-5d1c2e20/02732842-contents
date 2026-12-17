vm.lasso <- function(y, x, rads = TRUE, lambda = NULL, nlambda = 100, tol = 1e-10, maxit = 500,
                     xnew = NULL, ncores = 1) {

  AA1 <- function(k)  besselI(k, 1, expon.scaled = TRUE) / besselI(k, 0, expon.scaled = TRUE)

  obj.fun <- function(B, lam) {
    eta <- X %*% B
    ki <- sqrt( Rfast::rowsums(eta^2) )
    - sum( Rfast::rowsums(eta * y) - log( besselI(ki, 0, expon.scaled = TRUE) ) - ki ) / n +
      lam * sum( sqrt( Rfast::rowsums( B[-1, , drop = FALSE]^2 ) ) )
  }

  ## fits the model for one lambda, starting from B (MM/IRLS steps with glmnet + backtracking)
  fit.one <- function(lam, B) {
    obj <- obj.fun(B, lam)
    for ( iter in 1:maxit ) {
      obj.old <- obj
      eta <- X %*% B
      ki  <- pmax( sqrt( Rfast::rowsums(eta^2) ), 1e-10 )
      mu <- eta / ki
      A1 <- AA1(ki)
      w <- A1 / ki
      z <- eta + (y - A1 * mu) / w
      fit <- glmnet::glmnet(xs, z, family = "mgaussian", weights = w, lambda = n * lam / sum(w),
                            standardize = FALSE, control = list( thresh = 1e-10) )
      cf <- coef(fit)
      Bg <- cbind( as.numeric( cf[[ 1 ]] ), as.numeric( cf[[ 2 ]] ) )
      nb <- sqrt( Rfast::rowsums( Bg[-1, , drop = FALSE]^2 ) )
      Bg[ c(FALSE, nb < 1e-10), ] <- 0
      step <- 1  ;  Bn <- Bg  ;  objn <- obj.fun(Bn, lam)
      while ( objn > obj  &  step > 1e-5 ) {
        step <- step / 2
        Bn <- B + step * (Bg - B)
        objn <- obj.fun(Bn, lam)
      }
      if ( objn <= obj ) {
        B <- Bn   ;   obj <- objn
      } else  break                         ## no descent possible: converged
      if ( abs(obj.old - obj) < tol * ( abs(obj) + tol ) )  break
    }  ##  end for ( iter in 1:maxit )
    B
  }

  ## fits a block of consecutive lambdas, warm-starting each from the previous one
  fit.block <- function(lams, B) {
    out <- vector("list", length(lams))
    for ( k in seq_along(lams) ) {
      B <- fit.one(lams[k], B)
      out[[ k ]] <- B
    }
    out
  }

  runtime <- proc.time()
  if ( !is.matrix(y) ) {
    if ( !rads )  y <- y / 180 * pi
    y <- cbind( cos(y), sin(y) )
  }

  x <- as.matrix(x)
  dm <- dim(x)  ;   n <- dm[1]   ;   p <- dm[2]
  mx <- Rfast::colmeans(x)
  sx <- Rfast::colVars(x, std = TRUE)
  xs <- Rfast::standardise(x)
  X <- cbind(1, xs)

  mod <- Rfast::vmf.mle(y)
  B0 <- rbind( mod$mu * mod$kappa, matrix( numeric(2 * p), ncol = 2 ) )   ## solution at lambda_max
  if ( is.null(lambda) ) {
    m <- mod$mu * AA1(mod$kappa)
    ys <- Rfast::eachrow(y, m, oper = "-")
    s <- crossprod(xs, ys)                  ## p x 2, row j = s_j
    lmax <- max( sqrt( Rfast::rowsums(s^2) ) ) / n
    eps <- if ( n > p )  0.01  else  0.05
    lambda <- lmax * exp( seq(0, log(eps), length.out = nlambda) )
  }
  lambda <- sort(lambda, decreasing = TRUE)
  nlambda <- length(lambda)

  ## split the (decreasing) lambda path into ncores contiguous blocks
  ## ncores = 1 gives the usual fully warm-started path
  ncores <- min(ncores, nlambda)
  blocks <- split( seq_len(nlambda), rep( seq_len(ncores), each = ceiling(nlambda / ncores), length.out = nlambda ) )
  if ( ncores > 1 ) {
    cl <- parallel::makePSOCKcluster(ncores)
    on.exit( parallel::stopCluster(cl), add = TRUE )
    res <- parallel::parLapply( cl, blocks, function(id) fit.block(lambda[id], B0) )
  } else  res <- list( fit.block(lambda, B0) )
  Bs <- unlist(res, recursive = FALSE)

  be <- vector("list", nlambda)
  loglik <- numeric(nlambda)
  for ( i in 1:nlambda ) {
    B <- Bs[[ i ]]
    eta <- X %*% B
    ki <- sqrt( Rfast::rowsums(eta^2) )
    loglik[i] <- sum( Rfast::rowsums(eta * y) - log( besselI(ki, 0, expon.scaled = TRUE) ) - ki ) - n * log(2 * pi)
    bo <- B
    bo[-1, ] <- B[-1, , drop = FALSE] / sx
    bo[1, ] <- B[1, ] - Rfast::colsums( mx * bo[-1, , drop = FALSE] )
    be[[ i ]] <- bo
  }  ## end for ( i in 1:nlambda )

  nam <- colnames(x)
  if ( is.null(nam) )  nam <- paste("X", 1:p, sep = "")
  #for ( l in 1:nlambda )  dimnames(be[[ l ]]) <- list( c("constant", nam), c("cos", "sin") )
  names(be) <- paste("lambda=", lambda, sep = "")
  info <- cbind(lambda, loglik)

  est <- NULL
  if ( !is.null(xnew) ) {
    xnew <- as.matrix(xnew)
    if ( dim(xnew)[2] == 1 )  xnew <- t(xnew)
    xnew <- cbind(1, xnew)
    est <- vector("list", nlambda)
    for ( i in 1:nlambda ) {
      eta <- xnew %*% be[[ i ]]
      est[[ i ]] <- eta / sqrt( Rfast::rowsums(eta^2) )
    }
  }
  runtime <- proc.time() - runtime

  list(runtime = runtime, be = be, info = info, est = est)
}



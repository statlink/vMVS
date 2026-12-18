cv.vm.alasso <- function(y, x, rads = TRUE, lambda = NULL, nlambda = 100, tol = 1e-10,
                         maxit = 500, folds = NULL, nfolds = 10, model = FALSE, ncores = 1) {

  AA1 <- function(k)  besselI(k, 1, expon.scaled = TRUE) / besselI(k, 0, expon.scaled = TRUE)

  runtime <- proc.time()
  if ( !is.matrix(y) ) {
    if ( !rads )  y <- y / 180 * pi
    y <- cbind( cos(y), sin(y) )
  }
  x <- as.matrix(x)
  dm <- dim(x)  ;   n <- dm[1]   ;   p <- dm[2]

  if ( is.null(folds) )  folds <- Directional::makefolds(1:n, nfolds = nfolds, stratified = FALSE)
  nfolds <- length(folds)

  if ( is.null(lambda) ) {                  ## common grid from the full data, with the weights
    xs <- Rfast::standardise(x)
    init <- vMVS::vm.reg(y, xs)$be
    pf <- 1 / sqrt( Rfast::rowsums( init[-1, , drop = FALSE]^2 ) )
    mod <- Rfast::vmf.mle(y)
    m <- mod$mu * AA1(mod$kappa)
    ys <- Rfast::eachrow(y, m, oper = "-")
    s <- crossprod(xs, ys)
    lmax <- max( sqrt( Rfast::rowsums(s^2) ) / pf ) / n
    eps <- if ( n > p )  0.01  else  0.05
    lambda <- lmax * exp( seq(0, log(eps), length.out = nlambda) )
  }
  lambda <- sort(lambda, decreasing = TRUE)
  nlambda <- length(lambda)

  ## one fold: full warm-started path on the training part, errors on the test part
  fold.fit <- function(k) {
    xtest <- x[ folds[[ k ]], , drop = FALSE ]
    xtrain <- x[ -folds[[ k ]], , drop = FALSE ]
    ytest <- y[ folds[[ k ]], , drop = FALSE ]
    ytrain <- y[ -folds[[ k ]], , drop = FALSE ]
    est <- vm.alasso(y = ytrain, x = xtrain, lambda = lambda, tol = tol, maxit = maxit, xnew = xtest)$est
    res <- numeric(nlambda)
    for ( j in 1:nlambda ) {
      cs  <- Rfast::rowsums(ytest * est[[ j ]] )
      mae <- mean( acos( pmin( pmax(cs, -1), 1 ) ) )
      res[j] <- mae * 180 / pi
    }
    res
  }

  ncores <- min(ncores, nfolds)
  if ( ncores > 1 ) {
    cl <- parallel::makePSOCKcluster(ncores)
    on.exit( parallel::stopCluster(cl), add = TRUE )
    parallel::clusterExport( cl, c("vm.alasso", "AA1"), envir = environment() )
    fit <- parallel::parLapply( cl, 1:nfolds, fold.fit )
  } else  fit <- lapply(1:nfolds, fold.fit)
  fit <- do.call(rbind, fit)                ## nfolds x nlambda

  fit <- cbind( lambda, Rfast::colmeans(fit) )
  colnames(fit) <- c("lambda", "fit")
  opt <- which.min(fit[, 2])
  perf <- fit[opt, ]
  names(perf) <- c("lambda", "fit")
  be <- NULL

  if ( model ) {
    mod <- vm.alasso(y, x, lambda = lambda, tol = tol, maxit = maxit)
    be <- mod$be[[ opt ]]
  }

  runtime <- proc.time() - runtime
  list(runtime = runtime, fit = fit, perf = perf, be = be)
}
#' Cluster-robust variance-covariance matrix for an ordinal logistic model
#'
#' Calculates a cluster-robust variance estimator for a logistic
#' \code{MASS::polr} fit, including both slopes and cutpoints.
#'
#' @param cluster Vector indicating the cluster for each observation.
#' @param target Optional list of working covariance matrices, one per cluster,
#'   in factor-level order. Each matrix corresponds to the first K - 1 category
#'   indicators for each observation, ordered observation first. By default,
#'   observations are independent and each indicator covariance is the
#'   multinomial covariance divided by its fitting weight.
#' @param inverse_var Whether the fitting weights are inverse to the working
#'   covariance. By default this is true for the default target and false for
#'   a supplied target.
#' @inheritParams vcovCR
#'
#' @details The estimating equations use the derivatives of the first K - 1
#'   category probabilities, the multinomial covariance, and category indicator
#'   residuals. The last category is omitted to avoid a singular covariance.
#'   The bread is the inverse observed information from \code{sandwich::bread};
#'   the adjustment matrices use the corresponding expected information. Thus
#'   the small-sample corrections are linearization approximations for this
#'   nonlinear model. The fitting weights are treated as inverse-variance
#'   weights for the default working model.
#'
#' @return A \code{vcovCR} covariance matrix, or the requested alternative form.
#' @seealso \code{\link{vcovCR}}
#' @references McCullagh, P. (1980). Regression models for ordinal data.
#'   \emph{Journal of the Royal Statistical Society: Series B}, 42, 109-142.
#'   \doi{10.1111/j.2517-6161.1980.tb01109.x}
#' @examples
#' if (requireNamespace("MASS", quietly = TRUE)) {
#'   data(housing, package = "MASS")
#'   fit <- MASS::polr(Sat ~ Infl + Type + Cont, data = housing,
#'                     weights = Freq, Hess = TRUE)
#'   vcovCR(fit, cluster = housing$Type, type = "CR2")
#' }
#' @export
vcovCR.polr <- function(obj, cluster, type, target = NULL, inverse_var = NULL,
                        form = "sandwich", ...) {
  if (missing(cluster)) stop("You must specify a clustering variable.")
  dat <- polr_data(obj)
  n <- length(dat$keep)
  if (length(cluster) != n && !is.null(na.action(obj))) {
    cluster <- cluster[-na.action(obj)]
  }
  if (length(cluster) != n) {
    stop("Clustering variable must have length equal to the number of rows in the data used to fit obj.")
  }
  cluster <- cluster[dat$keep]
  cluster <- droplevels(as.factor(cluster))
  cluster <- rep(cluster, each = dat$q)
  if (!is.null(target)) {
    if (!is.list(target) || length(target) != nlevels(cluster)) {
      stop("target must be a list with one matrix per cluster.")
    }
    sizes <- as.integer(table(cluster))
    valid <- vapply(seq_along(target), function(i) {
      is.matrix(target[[i]]) && all(dim(target[[i]]) == sizes[i])
    }, logical(1))
    if (!all(valid)) stop("Each target matrix must match the expanded cluster size.")
  }
  if (is.null(inverse_var)) inverse_var <- is.null(target)
  vcov_CR(obj, cluster = cluster, type = type, target = target,
          inverse_var = inverse_var, form = form, n_obs = sum(dat$keep))
}

# Extract fitted rows without relying on weights.polr, which is not defined.
polr_data <- function(obj) {
  if (!identical(obj$method, "logistic")) {
    stop("Only logistic polr models are supported.")
  }
  mf <- model.frame(obj)
  w <- model.weights(mf)
  if (is.null(w)) w <- rep(1, nrow(mf))
  if (anyNA(w) || any(!is.finite(w)) || any(w < 0)) stop("Invalid fitting weights.")
  keep <- w > 0
  if (!any(keep)) stop("At least one fitting weight must be positive.")
  probs <- obj$fitted.values[keep, , drop = FALSE]
  if (any(!is.finite(probs)) || any(probs <= 0)) {
    stop("All fitted category probabilities must be positive and finite.")
  }
  X <- model.matrix(obj)
  X <- X[keep, names(coef(obj)), drop = FALSE]
  list(keep = keep, weights = w[keep], probabilities = probs, X = X,
       y = as.integer(model.response(mf))[keep], eta = obj$lp[keep],
       q = length(obj$zeta))
}

#' @export
coef_CS.polr <- function(obj) c(coef(obj), obj$zeta)

#' @export
model_matrix.polr <- function(obj) {
  dat <- polr_data(obj)
  n <- nrow(dat$X)
  q <- dat$q
  k <- ncol(dat$X)
  ans <- matrix(0, n * q, k + q,
                dimnames = list(NULL, names(coef_CS(obj))))
  for (i in seq_len(n)) {
    f <- c(0, dlogis(obj$zeta - dat$eta[i]))
    dp <- diff(f)
    rows <- (i - 1L) * q + seq_len(q)
    if (k) ans[rows, seq_len(k)] <- -tcrossprod(dp, dat$X[i, ])
    for (j in seq_len(q)) {
      ans[rows[j], k + j] <- f[j + 1L]
      if (j > 1L) ans[rows[j], k + j - 1L] <- -f[j]
    }
  }
  ans
}

#' @export
residuals_CS.polr <- function(obj) {
  dat <- polr_data(obj)
  q <- dat$q
  y <- outer(dat$y, seq_len(q), "==") * 1
  as.vector(t(y - dat$probabilities[, seq_len(q), drop = FALSE]))
}

# Construct per-cluster block diagonal matrices without a global dense matrix.
polr_blocks <- function(obj, cluster, inverse = FALSE) {
  dat <- polr_data(obj)
  q <- dat$q
  n <- length(dat$y)
  groups <- as.character(cluster[seq.int(1L, n * q, by = q)])
  out <- lapply(levels(cluster), function(g) {
    idx <- which(groups == g)
    block <- matrix(0, length(idx) * q, length(idx) * q)
    for (j in seq_along(idx)) {
      i <- idx[j]
      p <- dat$probabilities[i, seq_len(q)]
      if (inverse) {
        V <- (diag(1 / p, nrow = q) + 1 / dat$probabilities[i, q + 1L]) * dat$weights[i]
      } else {
        V <- (diag(p, nrow = q) - tcrossprod(p)) / dat$weights[i]
      }
      rows <- (j - 1L) * q + seq_len(q)
      block[rows, rows] <- V
    }
    block
  })
  out
}

#' @export
weightMatrix.polr <- function(obj, cluster) polr_blocks(obj, cluster, inverse = TRUE)

#' @export
targetVariance.polr <- function(obj, cluster) polr_blocks(obj, cluster)

#' @export
v_scale.polr <- function(obj) obj$n

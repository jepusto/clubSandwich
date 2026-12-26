context("CR3 with fixed effects")
set.seed(20261226)

# CR3 for ordinary and weighted least squares is the leave-one-cluster-out
# jackknife, centered at the full-sample estimate, with the fixed effects
# estimated anew in every replicate.

N_id <- 15
N_t <- 8
dat <- expand.grid(time = 1:N_t, id = 1:N_id)
dat$region <- factor(LETTERS[1:5])[(dat$id - 1) %/% 3 + 1]
dat$id <- factor(dat$id)
dat$time <- factor(dat$time)
dat$x1 <- rnorm(nrow(dat)) + 0.3 * as.integer(dat$time)
dat$x2 <- rnorm(nrow(dat)) + rnorm(N_id)[dat$id]
dat$w <- rgamma(nrow(dat), shape = 3, scale = 1/3)
dat$y <- with(dat, 0.5 * x1 - 0.2 * x2 + rnorm(N_id)[id] + rnorm(N_t)[time] + rnorm(nrow(dat)))
dat <- dat[-sample(nrow(dat), size = 12), ]

xs <- c("x1","x2")
FE_forms <- list(
  individual = y ~ x1 + x2 + id,
  time = y ~ x1 + x2 + time,
  twoways = y ~ x1 + x2 + id + time
)
clusters <- c("id","time","region")

jackknife <- function(formula, cluster, weighted = FALSE) {
  dat$wt <- if (weighted) dat$w else 1
  est <- function(d) coef(lm(formula, data = droplevels(d), weights = wt))[xs]
  full <- est(dat)
  devs <- sapply(levels(dat[[cluster]]), function(g) est(dat[dat[[cluster]] != g,]) - full)
  tcrossprod(devs)
}

test_that("CR3 for plm objects equals the jackknife, for nested and non-nested clusters.", {
  
  skip_if_not_installed("plm")
  
  for (effect in names(FE_forms)) {
    plm_fit <- plm::plm(y ~ x1 + x2, data = dat, index = c("id","time"), 
                        effect = effect, model = "within")
    for (cl in clusters) {
      expect_equal(
        as.matrix(vcovCR(plm_fit, cluster = dat[[cl]], type = "CR3")), 
        jackknife(FE_forms[[effect]], cl),
        label = paste("CR3 with", effect, "effects, clustered by", cl)
      )
    }
  }
  
})

test_that("CR3 with absorbed effects does not depend on the units of the regressors.", {
  
  skip_if_not_installed("plm")
  
  dat$x1_small <- dat$x1 * 1e-8
  plm_fit <- plm::plm(y ~ x1 + x2, data = dat, index = c("id","time"), 
                      effect = "twoways", model = "within")
  plm_small <- update(plm_fit, . ~ x1_small + x2)
  scale <- diag(c(1e-8, 1))
  
  expect_equal(
    scale %*% as.matrix(vcovCR(plm_small, cluster = dat$region, type = "CR3")) %*% scale,
    as.matrix(vcovCR(plm_fit, cluster = dat$region, type = "CR3")),
    check.attributes = FALSE
  )
  
})

test_that("ignore_FE = TRUE still leaves the absorbed effects out of CR3.", {
  
  skip_if_not_installed("plm")
  
  plm_fit <- plm::plm(y ~ x1 + x2, data = dat, index = c("id","time"), 
                      effect = "time", model = "within")
  X_dm <- model.matrix(plm_fit)
  lm_dm <- lm(plm::pmodel.response(plm_fit) ~ 0 + X_dm)
  
  expect_equal(
    as.matrix(vcovCR(plm_fit, cluster = dat$id, type = "CR3", ignore_FE = TRUE)),
    as.matrix(vcovCR(lm_dm, cluster = dat$id, type = "CR3")),
    check.attributes = FALSE
  )
  
})

test_that("CR3 for lm objects equals the jackknife when the regressors include cluster indicators.", {
  
  for (effect in names(FE_forms)) for (weighted in c(FALSE, TRUE)) {
    dat$wt <- if (weighted) dat$w else 1
    lm_fit <- lm(FE_forms[[effect]], data = dat, weights = wt)
    for (cl in clusters) {
      expect_equal(
        as.matrix(vcovCR(lm_fit, cluster = dat[[cl]], type = "CR3"))[xs,xs], 
        jackknife(FE_forms[[effect]], cl, weighted = weighted),
        label = paste("CR3 with", effect, "indicators, clustered by", cl)
      )
    }
  }
  
})

test_that("CR3 for lm_robust objects equals the jackknife with absorbed fixed effects.", {
  
  skip_if_not_installed("estimatr", minimum_version = "2.1")
  
  absorb <- list(individual = ~ id, time = ~ time, twoways = ~ id + time)
  
  for (effect in names(absorb)) for (weighted in c(FALSE, TRUE)) {
    dat$wt <- if (weighted) dat$w else 1
    args <- list(formula = y ~ x1 + x2, data = dat, fixed_effects = absorb[[effect]], 
                 clusters = dat$region, se_type = "CR0")
    if (weighted) args$weights <- dat$wt
    rob_fit <- do.call(estimatr::lm_robust, args)
    for (cl in clusters) {
      expect_equal(
        as.matrix(vcovCR(rob_fit, cluster = dat[[cl]], type = "CR3"))[xs,xs], 
        jackknife(FE_forms[[effect]], cl, weighted = weighted),
        label = paste("CR3 with", effect, "effects absorbed, clustered by", cl)
      )
    }
  }
  
})

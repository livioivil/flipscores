# Independent reference for the previous threshold-based implementation.
legacy_maxT_grid <- function(permT, alphas, weights = NULL) {
  permT <- as.matrix(permT)
  m <- ncol(permT)
  if (is.null(colnames(permT))) colnames(permT) <- as.character(seq_len(m))
  if (!is.null(weights)) permT <- t(weights * t(permT))
  alphas <- sort(floor(alphas * nrow(permT)) / nrow(permT))
  out <- setNames(rep(1, m), colnames(permT))
  active <- seq_len(m)
  for (alpha in alphas) {
    repeat {
      maxima <- apply(permT[, active, drop = FALSE], 1L, max)
      threshold <- stats::quantile(maxima, round(1 - alpha, 10),
                                    type = 1, names = FALSE)
      reject <- permT[1L, active] > threshold
      if (!any(reject)) break
      out[active[reject]] <- alpha
      active <- active[!reject]
      if (!length(active)) return(out)
    }
  }
  out
}

test_that("stepwise maxT preserves tied tests, names and the alpha grid", {
  T <- rbind(c(5, 3, 3, 1), c(4, 4, 0, 0),
             c(1, 2, 2, 2), c(0, 0, 0, 0))
  colnames(T) <- LETTERS[1:4]
  alphas <- c(1, .5, 0, .25, .75, .5)
  expected <- c(A = .25, B = .5, C = .5, D = .5)
  expect_identical(maxT.stepwise(T, alphas), expected)
  expect_identical(maxT.stepwise(as.data.frame(T), alphas), expected)
  permuted <- c(4L, 2L, 1L, 3L)
  expect_identical(maxT.stepwise(T[, permuted], alphas), expected[permuted])
  expect_identical(maxT.light(T, alphas), expected)
  expect_identical(maxT.stepwise(T, alphas, weights = 1), expected)
  weights <- c(.5, 0, 2, 1)
  expect_identical(maxT.stepwise(as.data.frame(T), alphas, weights),
                   legacy_maxT_grid(T, alphas, weights))
})

test_that("stepwise maxT matches the previous procedure including grid boundaries", {
  set.seed(20261219)
  defaults <- eval(formals(maxT.stepwise)$alphas)
  for (B in c(1L, 7L, 31L, 100L, 101L, 199L)) {
    for (m in c(1L, 2L, 5L)) {
      for (ties in c(FALSE, TRUE)) {
        T <- matrix(rnorm(B * m), B, m)
        if (ties) T <- round(T)
        if (m > 1L) T[1L, 2L] <- T[1L, 1L]
        if (ties) colnames(T) <- rep("duplicate", m)
        for (w in list(NULL, rep(0, m), runif(m), rnorm(m))) {
          for (a in list(defaults, c(0, 1 / B, min(2 / B, 1), (B - 1) / B, 1),
                         c(1, .05, .2, .5, .05, 0))) {
            before <- serialize(T, NULL)
            rng_before <- .Random.seed
            expect_identical(maxT.stepwise(T, alphas = a, weights = w),
                             legacy_maxT_grid(T, alphas = a, weights = w))
            expect_identical(serialize(T, NULL), before)
            expect_identical(.Random.seed, rng_before)
          }
        }
      }
    }
  }
})

test_that("stepwise maxT handles integer and constant data-frame inputs", {
  defaults <- eval(formals(maxT.stepwise)$alphas)
  for (T in list(matrix(0, 7L, 5L), matrix(1:21, 7L, 3L), matrix(1, 1L, 1L))) {
    expect_identical(maxT.stepwise(T), legacy_maxT_grid(T, defaults))
    T <- as.data.frame(T)
    expect_identical(maxT.stepwise(T), legacy_maxT_grid(T, defaults))
  }
})

test_that("p.adjust supports matrices and legacy data frames for maxT and minP", {
  set.seed(24)
  d <- data.frame(x = rnorm(24), z = rnorm(24), y = rnorm(24))
  object <- flipscores(glm(y ~ x + z, data = d), to_be_tested = c("x", "z"),
                       n_flips = 31, seed = 4)
  expect_true(is.matrix(object$Tspace))
  legacy <- object
  legacy$Tspace <- as.data.frame(object$Tspace)
  alphas <- c(.05, .1, .5, 1)
  for (object in list(object, legacy)) {
    for (tail in c("two.sided", "greater", "less")) {
      expected <- legacy_maxT_grid(.set_tail(object$Tspace, tail), alphas)
      actual <- p.adjust(object, method = "maxT", tail = tail, alphas = alphas)
      expect_identical(as.numeric(actual$summary_table$p.adj), as.numeric(expected))
      expect_identical(actual$p.adjust.method, "maxT")
      expected <- legacy_maxT_grid(-.t2p(object$Tspace, tail), alphas)
      for (method in c("minp", "minP", "Tippet", "Tippett")) {
        actual <- p.adjust(object, method = method, tail = tail, alphas = alphas)
        expect_identical(as.numeric(actual$summary_table$p.adj), as.numeric(expected))
        expect_identical(actual$p.adjust.method, method)
      }
    }
  }
})

test_that("stepwise maxT requires a valid non-empty alpha grid", {
  expect_identical(eval(formals(maxT.stepwise)$alphas),
                   c(.001, (1:99)/1000, (1:9)/10))
  T <- matrix(1:6, 3L, 2L)
  for (a in list(NULL, numeric(0), c(NA_real_, .1), -.1, 1.1)) {
    expect_error(maxT.stepwise(T, alphas = a), "'alphas' must be")
  }
})

test_that("numeric p.adjust input retains the stats behavior", {
  inputs <- list(NULL, numeric(0),
                 c(first = .01, second = .04, missing = NA_real_, third = .2))
  for (p in inputs) {
    expect_identical(p.adjust(p), stats::p.adjust(p))
    for (method in stats::p.adjust.methods) {
      expect_identical(p.adjust(p = p, method = method),
                       stats::p.adjust(p, method = method))
      expect_identical(p.adjust(p, method = method, n = 8),
                       stats::p.adjust(p, method = method, n = 8))
    }
  }
  expect_identical(p.adjust(c(.01, .04), "bo"),
                   stats::p.adjust(c(.01, .04), "bo"))
  expect_error(p.adjust(c(.01, .04), method = "unknown"), "'arg' should be")
})

p_adjust_objects <- function() {
  set.seed(81)
  d <- data.frame(x = rnorm(24), z = rnorm(24),
                  y = rnorm(24), y2 = rnorm(24))
  model <- glm(y ~ x + z, data = d)
  single <- flipscores(model, tested_coeffs = c("x", "z"),
                        n_flips = 31, seed = 4)
  joint <- flipscores(list(first = model, second = glm(y2 ~ x + z, data = d)),
                       tested_coeffs = c("x", "z"), n_flips = 31, seed = 4)
  linear <- flipscores_lm(y ~ x + z, data = d, tested_coeffs = c("x", "z"),
                          n_flips = 31, seed = 4)
  K <- rbind(x = c(0, 1, 0), z = c(0, 0, 1))
  colnames(K) <- names(coef(model))
  contrasts <- flipscores_contrasts(model, linfct = K, n_flips = 31, seed = 4)
  list(single = single, joint = joint, linear = linear, contrasts = contrasts,
       converted = as.jfs(contrasts), combined = combine_tests(joint))
}

test_that("registered S3 methods dispatch and forward adjustment arguments", {
  objects <- p_adjust_objects()
  for (class_name in c("default", "flipscores", "jfs", "fs_lm", "fs_contrasts")) {
    expect_true(is.function(getS3method("p.adjust", class_name,
                                        envir = asNamespace("flipscores"))))
  }
  for (object in objects) {
    expect_identical(p.adjust(object), .p_adjust_flipscores(object))
    for (method in c("maxT", "minP")) {
      actual <- p.adjust(p = object, method = method, tail = "less",
                          alphas = c(.05, .1, .5, 1),
                          weights = seq_len(ncol(object$Tspace)))
      expected <- .p_adjust_flipscores(object, method = method, tail = "less",
                                       alphas = c(.05, .1, .5, 1),
                                       weights = seq_len(ncol(object$Tspace)))
      expect_identical(actual, expected)
      expect_identical(class(actual), class(object))
      unadjusted <- actual$summary_table
      unadjusted$p.adj <- NULL
      expect_identical(unadjusted, object$summary_table)
      expect_length(actual$summary_table$p.adj, ncol(object$Tspace))
    }
  }
})

test_that("custom adjustment functions and inherited classes keep working", {
  object <- p_adjust_objects()$joint
  class(object) <- c("special_jfs", class(object))
  adjust <- function(Tspace) {
    p <- colMeans(Tspace >= rep(Tspace[1, ], each = nrow(Tspace)))
    stats::p.adjust(p, method = "holm")
  }
  actual <- p.adjust(object, method = adjust, tail = "greater")
  expect_identical(actual, .p_adjust_flipscores(object, method = adjust,
                                               tail = "greater"))
  expect_identical(class(actual), class(object))
})

test_that("the former object argument remains supported", {
  object <- p_adjust_objects()$single
  expect_identical(p.adjust(object = object), p.adjust(object))
  expect_identical(p.adjust(object = object, method = "minP", tail = "less"),
                   p.adjust(object, method = "minP", tail = "less"))
  expect_error(p.adjust(p = object, object = object), "Supply only one")
})

tspace_models <- function() {
  set.seed(2026)
  d <- data.frame(y = rnorm(24), y2 = rnorm(24), "x y" = rnorm(24),
                  z = rnorm(24), group = factor(rep(c("A B", "C/D"), 12)),
                  check.names = FALSE)
  list(data = d, first = glm(y ~ `x y` + z, data = d),
       second = glm(y2 ~ `x y` + z, data = d),
       special = glm(y ~ `x y` * group + z, data = d))
}

test_that("GLM Tspace matrices retain dimensions and original coefficient names", {
  models <- tspace_models()
  tested <- names(coef(models$special))
  for (precompute in c(TRUE, FALSE)) {
    for (n_flips in c(1L, 11L)) {
      for (columns in list(tested[2], tested)) {
        out <- flipscores(models$special, to_be_tested = columns, n_flips = n_flips,
                           seed = 5, precompute_flips = precompute)
        expect_true(is.matrix(out$Tspace))
        expect_true(is.numeric(out$Tspace))
        expect_identical(dim(out$Tspace), c(n_flips, length(columns)))
        expect_identical(colnames(out$Tspace), columns)
        expect_null(names(out$Tspace))
        expected_p <- colMeans(abs(out$Tspace) >=
                                rep(abs(out$Tspace[1L, ]), each = n_flips))
        expect_equal(unname(out$p.values), unname(expected_p))
      }
    }
  }
})

test_that("joint and combined Tspace matrices preserve named-column selection", {
  models <- tspace_models()
  tested <- c("`x y`", "z")
  joint <- flipscores(list("left model" = models$first, "right:side" = models$second),
                      to_be_tested = tested, n_flips = 11, seed = 5)
  expected_names <- c(paste0("left model.", tested), paste0("right:side.", tested))
  expect_true(is.matrix(joint$Tspace))
  expect_identical(colnames(joint$Tspace), expected_names)
  expect_true(all(vapply(joint$objects, function(x) is.matrix(x$Tspace), logical(1))))

  nested <- flipscores(list(joint = joint, other = models$first),
                       to_be_tested = tested, n_flips = 11, seed = 5)
  expect_true(is.matrix(nested$Tspace))
  expect_identical(colnames(nested$Tspace),
                   c(paste0("joint.", expected_names), paste0("other.", tested)))
  expect_identical(nested$objects$joint$Tspace, joint$Tspace)

  positions <- c(1L, 4L)
  named <- combine_tests(joint, by_list = list(selected = expected_names[positions]))
  indexed <- combine_tests(joint, by_list = list(selected = positions))
  expect_true(is.matrix(named$Tspace))
  expect_identical(named$Tspace, indexed$Tspace)
  expect_identical(named$summary_table, indexed$summary_table)

  joined <- c(joint, named)
  expect_true(is.matrix(joined$Tspace))
  expect_identical(colnames(joined$Tspace), c(expected_names, "selected"))
})

test_that("linear-model and contrast paths keep numeric Tspace matrices", {
  models <- tspace_models()
  tested <- c("`x y`", "z")
  linear <- flipscores_lm(cbind(y, y2) ~ `x y` + z, data = models$data,
                          tested_coeffs = tested, n_flips = 11, seed = 5)
  K <- rbind(c(0, 1, 0), c(0, 0, 1))
  dimnames(K) <- list(c("x difference", "z:test"), names(coef(models$first)))
  contrast <- flipscores_contrasts(models$first, linfct = K, n_flips = 11, seed = 5)
  expect_true(is.matrix(linear$Tspace))
  expect_true(is.numeric(linear$Tspace))
  expect_identical(dim(linear$Tspace), c(11L, 4L))
  expect_true(is.matrix(contrast$Tspace))
  expect_identical(colnames(contrast$Tspace), rownames(K))
  expect_true(is.matrix(as.jfs(contrast)$Tspace))

  mixed <- flipscores(list(coef = models$first, linear = linear, contrast = contrast),
                      to_be_tested = tested, n_flips = 11, seed = 5)
  expect_true(is.matrix(mixed$Tspace))
  expect_identical(colnames(mixed$Tspace),
                   c(paste0("coef.", tested), paste0("linear.", 1:4),
                     paste0("contrast.", rownames(K))))
  expect_true(all(vapply(mixed$objects, function(x) is.matrix(x$Tspace), logical(1))))
})

test_that("legacy data-frame bindings retain values and labels as matrices", {
  old <- data.frame("x y" = 1:4, "z:test" = 5:8, check.names = FALSE)
  parts <- list("old model" = list(Tspace = old),
                linear = list(Tspace = matrix(9:16, 4L, 2L)))
  expected <- as.matrix(do.call(cbind, lapply(parts, `[[`, "Tspace")))
  expect_identical(.get_all_Tspace(parts), expected)
  names(old) <- c("same", "same")
  parts[[1]]$Tspace <- old
  expected <- as.matrix(do.call(cbind, lapply(parts, `[[`, "Tspace")))
  expect_identical(.get_all_Tspace(parts), expected)

  models <- tspace_models()
  object <- flipscores(models$first, to_be_tested = c("`x y`", "z"),
                        n_flips = 11, seed = 5)
  legacy <- object
  legacy$Tspace <- as.data.frame(object$Tspace, optional = TRUE)
  wrapped <- .as_jfs_component(legacy)
  expect_identical(wrapped$Tspace, as.matrix(legacy$Tspace))
  wrapped$Tspace <- legacy$Tspace
  expect_identical(.as_jfs_component(wrapped)$Tspace, as.matrix(legacy$Tspace))
  expect_identical(c(wrapped, object)$Tspace,
                   cbind(as.matrix(legacy$Tspace), object$Tspace))
  expect_identical(as.jfs.default(legacy)$Tspace, as.matrix(legacy$Tspace))
})

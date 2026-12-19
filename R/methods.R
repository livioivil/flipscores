#' @title Methods for flipscores objects
#'
#' @description Methods for \code{flipscores} objects.
#' The following are methods to extract and manipulate relevant information from
#' a \code{flipscores} object.
#'
#' @name flipscores-method
#' @docType methods

NULL


#' Update method for flipscores
#'
#' Ensures that \code{update()} on a \code{flipscores} object returns
#' a proper \code{flipscores} object rather than a plain \code{glm}.
#'
#' @param object A \code{flipscores} object.
#' @param ... Additional arguments to update in the call, such as
#'   \code{formula}, \code{data}, \code{family}, \code{score_type}, etc.
#'   Supports the \code{.} shorthand in formula updates, e.g.
#'   \code{formula = . ~ . + offset(.OFFSET___)}.
#' @return A \code{flipscores} object.
#' @method update flipscores
#' @export
update.flipscores <- function(object, ...) {

  call <- object$flipscores_call
  if (is.null(call))
    call <- object$call

  extras <- match.call(expand.dots = FALSE)$...

  if (length(extras) > 0) {
    # handle formula update separately using update.formula
    # to correctly resolve '.' shorthand
    if ("formula" %in% names(extras)) {
      call$formula <- stats::update.formula(formula(object),
                                            eval(extras[["formula"]],
                                                 parent.frame()))
      extras[["formula"]] <- NULL
    }
    # override remaining arguments
    for (a in names(extras))
      call[[a]] <- extras[[a]]
  }

  # evaluate in the environment of the original model's terms
  # so that variables referenced in the formula are found correctly
  env <- tryCatch(
    attr(terms(object), ".Environment"),
    error = function(e) NULL
  )
  if (is.null(env)) env <- parent.frame()

  eval(call, envir = env)
}

#' print.flipscores print method for a flipscores object.
#' @param x a flipscores object
#' @method print flipscores
#' @docType methods
#' @rdname flipscores-method
#' @export


print.flipscores <- function(x, ...) {
  cat(get_head_flip_out(x))
  cat("Call: ")
  print(.fs_display_call(x))
  cat("\nCoefficients:\n")
  print(x$coefficients)
  # print.default(x)
}

#' summary.flipscores summary method for a flipscores object.
#' @rdname flipscores-method
#' @param object a flipscores object
#' @param ... additional arguments to be passed
#' @method  summary flipscores
#' @docType methods
#' @export

summary.flipscores <- function(object, ...) {
  sum_model <- summary.glm(object = object)

  display_call <- .fs_display_call(object)

  sum_model$coefficients <- sum_model$coefficients[, c(1,1:4,4), drop=FALSE]
  sum_model$coefficients[, -1] <- NA
  sum_model$coefficients[names(object$p.values), -1] <- NA
  sum_model$coefficients[names(object$p.values), 2] <- unlist(colSums(object$scores))
  sum_model$coefficients[names(object$p.values), 3] <- attributes(object$scores)$sd
  sum_model$coefficients[, 4] <- sum_model$coefficients[, 2] / sum_model$coefficients[, 3]
  sum_model$coefficients[names(object$p.values), 5] <-
    (sum_model$coefficients[names(object$p.values), 2] / attributes(object$scores)$nrm)[]
  sum_model$coefficients[names(object$p.values), 6] <- object$p.values
  colnames(sum_model$coefficients)[c(1,2,3,4,5,6)] <- c("estimate","score", "se","z",
                                                        "pcor", "p")
  sum_model$aliased <- rep(FALSE, length(sum_model$aliased))
  sum_model$call <- display_call
  sum_model
}


#' @export
summary.fs_lm <- function(object, digits = 4, ...) {
  object$summary_table$.assign=NULL
  cat("Flip-score Linear Model\n")
  cat("Call: ")
  print(object$call)
  cat("score_type = Standardized, n_flips = ", object$n_flips,
      ", alternative = ", object$alternative, "\n\n", sep = "")
  print(object$summary_table, row.names = FALSE, digits = digits)
  invisible(object)
}

#' @export
print.fs_lm <- function(object, digits = 4, ...) {
  object#$summary_table
}

#' @export
model.matrix.fs_lm <- function(object, ...) {

  object$info$D$X
}

#########################

.fs_display_call <- function(object) {
  display_call <- object$flipscores_call
  if (is.null(display_call)) {
    display_call <- object$call
  }
  if (is.null(display_call)) {
    return(NULL)
  }

  display_call <- as.call(as.list(display_call))

  fam <- object$family
  if (!is.null(fam) && !is.null(display_call$family)) {
    display_call$family <- if (is.character(fam)) {
      fam
    } else {
      paste0(fam$family, "(link='", fam$link, "')")
    }
  }

  data_arg <- display_call$data
  if (!is.null(data_arg) && !is.symbol(data_arg)) {
    display_call$data <- as.symbol(
      paste0("data.frame_", nrow(object$model), "x", ncol(object$model))
    )
  }

  display_call
}

#' @description \code{p.adjust()} is an S3 generic for adjusting p-values in
#' flip-score results or numeric vectors.
#' @rdname jfs-methods
#' @param p A numeric vector of p-values, or an object of class
#' \code{flipscores}, \code{jfs}, \code{fs_lm}, or \code{fs_contrasts}.
#' @param object Compatibility alias for \code{p}. Supply only one of them.
#' @param method For flip-score results, \code{"maxT"} (default),
#' \code{"minP"} (also \code{"minp"}, \code{"Tippet"}, or \code{"Tippett"}),
#' or a function that takes the tail-transformed \code{Tspace} matrix and
#' returns one adjusted p-value per column. For numeric vectors, a method
#' supported by \code{\link[stats:p.adjust]{stats::p.adjust}}, defaulting
#' to \code{"holm"}.
#' @param tail argument: expresses the tail direction of the alternative hypothesis.
#' It can be "two.sided" (or 0, the default), "less" (or -1) or "greater" (or +1).
#' @param n Total number of hypotheses, used only for numeric vectors.
#' @param ... Additional arguments passed to the flip-score adjustment
#' procedure, such as \code{alphas} and \code{weights} for maxT.
#' @details After loading \code{flipscores}, use \code{p.adjust(result)}
#' to dispatch on the result's class. Flip-score methods add \code{p.adj}
#' to \code{summary_table} and retain the original object class. The default
#' method delegates numeric input to \code{stats::p.adjust()}. Calling
#' \code{stats::p.adjust()} directly does not perform S3 dispatch.
#' @return For flip-score results, the object with adjusted p-values in
#' \code{summary_table$p.adj} and the method in \code{p.adjust.method}.
#' For numeric input, a vector of adjusted p-values.
#' @docType methods
#' @export
p.adjust <- function(p, ..., object) {
  if (!missing(object)) {
    if (!missing(p))
      stop("Supply only one of 'p' and 'object'.", call. = FALSE)
    return(p.adjust(object, ...))
  }
  UseMethod("p.adjust")
}

#' @rdname jfs-methods
#' @method p.adjust default
#' @export
p.adjust.default <- function(p, method = "holm", n = length(p), ...) {
  # Let stats evaluate its default n after removing missing p-values.
  if (missing(n)) return(stats::p.adjust(p, method = method))
  stats::p.adjust(p, method = method, n = n)
}

#' @rdname jfs-methods
#' @method p.adjust flipscores
#' @export
p.adjust.flipscores <- function(p, method = "maxT", tail = 0, ...) {
  .p_adjust_flipscores(p, method = method, tail = tail, ...)
}

#' @rdname jfs-methods
#' @method p.adjust jfs
#' @export
p.adjust.jfs <- p.adjust.flipscores

#' @rdname jfs-methods
#' @method p.adjust fs_lm
#' @export
p.adjust.fs_lm <- p.adjust.flipscores

#' @rdname jfs-methods
#' @method p.adjust fs_contrasts
#' @export
p.adjust.fs_contrasts <- p.adjust.flipscores

.p_adjust_flipscores <- function(object, method = "maxT", tail = 0, ...)
{
  if(is.character(method)){
    if(method=="maxT"){
      p.adj=maxT.stepwise(.set_tail(object$Tspace, tail = tail),...)
    } else
      if(method%in%c("minp","minP","Tippet","Tippett") ) {
        p.adj=maxT.stepwise(-.t2p(object$Tspace, tail = tail),...)
      } else
        p.adj = flip.adjust(.set_tail(object$Tspace, tail = tail),
                            method = method)
  } else if(is.function(method)){
    p.adj = method(.set_tail(object$Tspace, tail = tail))
  }
  object$summary_table$p.adj <- p.adj
  object$p.adjust.method <- method
  object
}

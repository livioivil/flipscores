# (single step) Westfall and Young max-t procedure 
maxT.1step <-function(Tspace, weights = NULL){
  if (!is.null(weights)) 
    Tspace = t(weights * t(Tspace))
  
  stats=apply(Tspace,1,max)
  .t2p <- function(t)sum(t<=stats)/length(stats)
  sapply(unlist(Tspace[1,]),.t2p)
}

# (stepdown) Westfall and Young max-t procedure.
# The first row is observed and is included in the permutation counts.
# alphas remains the output grid, with the original quantile conventions.
maxT.stepwise <- function(permT, alphas = c(.001, (1:99)/1000, (1:9)/10),
                          weights = NULL, m = ncol(permT)) {
  if (is.data.frame(permT))
    permT <- as.matrix(permT)
  stopifnot(is.matrix(permT), is.numeric(permT),
            nrow(permT) >= 1L, ncol(permT) >= 1L,
            length(m) == 1L, m == ncol(permT), !anyNA(permT))
  if (!is.numeric(alphas) || !length(alphas) ||
      any(!is.finite(alphas)) || any(alphas < 0 | alphas > 1)) {
    stop("'alphas' must be a non-empty numeric vector in [0, 1].")
  }
  if (!is.null(weights)) {
    stopifnot(is.numeric(weights), length(weights) %in% c(1L, m),
              all(is.finite(weights)))
    weights <- rep_len(weights, m)
  }

  B <- nrow(permT)
  alphas <- sort(unique(floor(alphas * B) / B))
  observed <- permT[1L, ]
  if (!is.null(weights)) observed <- observed * weights
  if (anyNA(observed)) stop("Weights produce NaN test statistics.")
  ord <- order(observed, decreasing = TRUE)
  ordered <- observed[ord]

  running <- rep.int(-Inf, B)
  counts <- numeric(m)
  for (k in rev(seq_len(m))) {
    j <- ord[k]
    x <- permT[, j]
    if (!is.null(weights)) {
      x <- x * weights[j]
      if (anyNA(x)) stop("Weights produce NaN test statistics.")
    }
    running <- pmax.int(running, x)
    # Count once per group of tied observed statistics. cummax() propagates
    # that count through the group and enforces step-down monotonicity.
    if (k == 1L || ordered[k] != ordered[k - 1L])
      counts[k] <- sum(running >= ordered[k])
  }
  counts <- cummax(counts)

  # Convert exceedance counts to the original alpha grid. Quantiles of
  # 1:B recover the exact order-statistic ranks, including round(., 10)
  # and version-dependent quantile rounding, without sorting row maxima.
  cutoff <- B - stats::quantile(seq_len(B), round(1 - alphas, 10),
                                type = 1, names = FALSE)
  adjusted <- c(alphas, 1)[findInterval(counts - 1, cutoff) + 1L]
  out <- numeric(m)
  out[ord] <- adjusted
  names(out) <- if (is.null(colnames(permT))) as.character(seq_len(m)) else colnames(permT)
  out
}

# Compatibility for callers of the previous internal helper.
maxT.light <- maxT.stepwise

######################################
compute_thresholds <- function(permT,alphas){
  #out=sort(apply(permT,1,max))[floor(round((1-alphas)*nrow(permT),12))]
  quantile(apply(permT,1,max),round(1-alphas,10),type=1,names=FALSE)
}


# Run in a checkout with the patched cosi_univariate.R:
# Rscript tests/test_cosi_midpoint.R
# The isolated loader avoids the file's unconditional GitHub dependency install.
load_sym <- function(path) {
  env <- new.env(parent = globalenv())
  for (expr in parse(path)) {
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
        as.character(expr[[2]])[1] %in% c("cosi_sym", ".cosi_midpoint_key",
          ".cosi_next_double", ".cosi_midpoint_endpoint")) eval(expr, env)
  }
  env
}
patched <- load_sym(if (file.exists("patched.R")) "patched.R" else "cosi_univariate.R")
# Key and endpoint checks around a radix boundary, subnormals and overflow.
e <- 2^-51
key <- patched$.cosi_midpoint_key(2-e, 2+2*e)
stopifnot(key$hi == 4, key$lo == e,
          patched$.cosi_midpoint_endpoint(0, key$hi, key$lo, TRUE, TRUE)$value == 2,
          patched$.cosi_midpoint_endpoint(0, key$hi, key$lo, TRUE, FALSE)$value == 2+e)
tiny <- .Machine$double.xmin * .Machine$double.eps
mx <- .Machine$double.xmax
key <- patched$.cosi_midpoint_key(c(0, mx, -mx, -tiny),c(tiny,mx,-mx,0))
stopifnot(identical(key$group, c(0,1,-1,0)),
          all(key$hi == c(tiny,mx,-mx,-tiny)),
          all(key$lo == 0))
# For each fixture, compare actual returned set membership at theta=2
# against exact integer-offset comparisons and its own seeded jitter.
contains <- function(result,theta) {
  !result$empty &&
    (result$CI[1] < theta || (result$CI[1] == theta && result$closed[1])) &&
    (result$CI[2] > theta || (result$CI[2] == theta && result$closed[2]))
}
expected <- function(offsets,h,c,seed) {
  B <- length(offsets)
  set.seed(seed)
  u <- as.double(sample.int(B)) * sample(c(-1, 1), B, replace=TRUE)
  o <- order(offsets,u)
  x <- offsets[o];u <- u[o]
  ij <- which(upper.tri(matrix(0,B,B),diag=TRUE),arr.ind=TRUE)
  i <- ij[,1];j <- ij[,2]
  z <- x[i]+x[j]; t <- u[i]+u[j]
  weights <- diff(c(0,h))[j-i+1]
  A <- sum(weights[z<0 | (z==0 & t<0)])
  c<A && A<sum(weights)-c
}
set.seed(628)
for (trial in 1:1500) {
  B <- sample(2:22,1)
  offsets <- sample(c(-2,-1,0,1,2),B,replace=TRUE)
  h <- cumsum(sample(0:5,B,replace=TRUE))
  total <- sum(h)
  c <- sample(seq(-1,total),1)
  seed <- trial
  actual <- patched$cosi_sym(2+e*offsets,h,c=c,seed=seed)
  stopifnot(identical(contains(actual,2),expected(offsets,h,c,seed)))
}
cat("1,500 actual cosi_sym exact integer-reference inversion tests passed\n")

# Explicit deterministic counterexample: find a symmetric four-point sample
# and cutoff for which the uncorrected code disagrees with the exact test.
# This part is only run when an original unpatched file is supplied.
if (file.exists("original.R")) {
  original <- load_sym("original.R")
  e <- 2^-51
  # Same jitter signs and ordering are used on both functions.
  # Ranks are integers so scaling makes them fit the original runif range.
  original$runif <- function(n,min,max) {
    as.double(sample.int(n))*sample(c(-1,1),n,replace=TRUE)/(n+1)
  }
  for (trial in seq_len(1000)) {
    set.seed(trial)
    offsets <- sample(c(-2,-1,1,2),8,replace=TRUE)
    h <- 1:8
    c <- 7
    a <- original$cosi_sym(2+e*offsets,h,c=c,seed=trial)
    b <- patched$cosi_sym(2+e*offsets,h,c=c,seed=trial)
    if (!contains(a,2) && contains(b,2)) {
      stopifnot(contains(b,2)==expected(offsets,h,c,trial))
      cat("Found original failure:",paste(offsets,collapse=","),"seed",trial,"cutoff",c,
          "old",contains(a,2),"new",contains(b,2),"\n")
      break
    }
  }
  stopifnot(!contains(a,2) && contains(b,2))
}

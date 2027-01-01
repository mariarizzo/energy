## Tests for issue 11: ties in the permutation p-values of dcov.test and
## dcor.test.
##
## The p-value is (1 + M) / (1 + R), where M is the number of permuted
## statistics that are at least the observed statistic. Every target below
## is a fact of exact arithmetic about the permutation distribution, so no
## test depends on the order in which a compiler adds.
##
## The package has no testthat dependency, so each check runs inside chk(),
## which records pass or FAIL. The file stops at the end if any check failed,
## so that one run reports every check.
suppressMessages(library(energy))

results <- character(0)
chk <- function(name, expr) {
  r <- tryCatch({ stopifnot(expr); "pass" }, error = function(e) { "FAIL" })
  results[name] <<- r
}

## Run both tests on the same permutations.
both <- function(x, y, R, seed) {
  set.seed(seed)
  a <- dcov.test(x, y, R = R)
  set.seed(seed)
  b <- dcor.test(x, y, R = R)
  list(dcov = a, dcor = b)
}

## When the exact p-value over all permutations is p, the count M is
## Binomial(R, p). We accept a p-value within 5 binomial standard deviations
## of its expectation. A correct implementation fails such a check with
## probability below 1e-6.
mc_ok <- function(p_mc, p, R) {
  abs(p_mc - (1 + R * p) / (1 + R)) <= 5 * sqrt(R * p * (1 - p)) / (1 + R)
}

## The exact p-value for the permutations that were drawn, for data whose
## distances are whole numbers. Then n^2 * A[k, l] =
## n^2 a[k, l] - n rowsum[k] - n rowsum[l] + total is a whole number, so
## n^4 * S(pi) is a whole number T(pi). dcov.test returns replicates = S / n,
## so T = replicates * n^5. Two different whole numbers differ by at least
## 1, and the rounding error of a replicate is many orders of magnitude
## below that. Comparing with T_obs - 1/2 therefore separates ties from
## non-ties with no tolerance to choose. `scale` is the constant the whole
## numbers were multiplied by to make the data.
int_center <- function(d) {
  n <- nrow(d)
  rs <- rowSums(d)
  n^2 * d - n * outer(rs, rs, "+") + sum(d)
}
lattice_p <- function(res, x_int, y_int, scale = 1, index = 1) {
  n <- NROW(x_int)
  T_obs <- sum(int_center(as.matrix(dist(x_int))^index) * int_center(as.matrix(dist(y_int))^index))
  T_rep <- res$replicates * n^5 / scale
  ## a NaN replicate, or one off the whole-number grid, is an error
  stopifnot(all(is.finite(T_rep)), max(abs(T_rep - round(T_rep))) < 0.25)
  (1 + sum(T_rep > T_obs - 0.5)) / (1 + length(T_rep))
}
## TRUE when dcov.test and dcor.test both return the exact p-value.
p_both_exact <- function(x, y, R, seed, x_int, y_int, scale = 1, index = 1) {
  set.seed(seed)
  res <- suppressWarnings(dcov.test(x, y, R = R, index = index))
  set.seed(seed)
  p_dcor <- as.numeric(suppressWarnings(dcor.test(x, y, R = R, index = index))$p.value)
  pe <- lattice_p(res, x_int, y_int, scale, index)
  identical(res$p.value, pe) && identical(p_dcor, pe)
}

## ---- A. No permutation can change the statistic: the p-value is 1 ----
## With x = diag(n) every pair of units is the same distance apart, so
## permuting y against x cannot change the statistic. n = 11 is the example
## in the issue. At n = 200 each sum has 40000 products, and the rounding
## error of plain addition is far larger than at n = 11.
for (n in c(11, 200)) {
  for (nm in c("1:n", "sqrt(1:n)")) {
    y <- eval(parse(text = nm))
    r <- both(diag(n), y, 99, 1)
    chk(sprintf("A diag(%d), y = %s: dcov.test p = 1", n, nm), identical(r$dcov$p.value, 1))
    chk(sprintf("A diag(%d), y = %s: dcor.test p = 1", n, nm), identical(as.numeric(r$dcor$p.value), 1))
  }
}

## ---- B. Binary x and y: the exact p-value from integer arithmetic ----
## For binary data sum(A * B) = 4 * (D / n)^2 with the integer
## D = n * n11 - n1 * m1, where n1 = sum(x), m1 = sum(y), n11 = sum(x * y).
## Each replicate n * dCov^2 = 4 * D^2 / n^3 therefore identifies its own
## |D|, and the exact count is #{|D*| >= |D|}. The check fails if a tie is
## dropped. It also fails if a replicate with a smaller |D| is counted.
exact_binary_p <- function(x, y, res) {
  n <- length(x)
  D0 <- abs(n * sum(x * y) - sum(x) * sum(y))
  Dr <- sqrt(res$replicates * n^3 / 4)
  ## the replicates do sit on the integer grid
  stopifnot(max(abs(Dr - round(Dr))) < 1e-3)
  (1 + sum(round(Dr) >= D0)) / (1 + length(Dr))
}
binary_xy <- function(n, n1, m1, n11) {
  x <- rep(c(1, 0), c(n1, n - n1))
  y <- c(rep(c(1, 0), c(n11, n1 - n11)), rep(c(1, 0), c(m1 - n11, n - n1 - m1 + n11)))
  list(x = x, y = y)
}
## B1: n = 50, n1 = m1 = 15, n11 = 5. n1 * m1 / n = 4.5, so |D| >= 25 for
## every permutation and the observed |D| is 25. The exact p-value is 1.
d <- binary_xy(50, 15, 15, 5)
r <- both(d$x, d$y, 999, 2)
chk("B1 binary n = 50: dcov.test p = 1", identical(r$dcov$p.value, 1))
chk("B1 binary n = 50: dcor.test p = 1", identical(as.numeric(r$dcor$p.value), 1))
## B2: 78 units, x = 1 for units 1 and 78, y = 1 for units 1 and 2. About
## 5 percent of permutations tie the observed statistic, so dropped ties
## move the p-value across 0.05.
x78 <- as.numeric(1:78 %in% c(1, 78))
y78 <- as.numeric(1:78 %in% c(1, 2))
r <- both(x78, y78, 1999, 1)
pe <- exact_binary_p(x78, y78, r$dcov)
chk("B2 binary n = 78: dcov.test p exact", identical(r$dcov$p.value, pe))
chk("B2 binary n = 78: dcor.test p exact", identical(as.numeric(r$dcor$p.value), pe))
## B3: n = 401, n1 = 167, m1 = 6, n11 = 3 has D = 1203 - 1002 = 201. The
## table with n11 = 2 has D = 802 - 1002 = -200. A replicate with |D| = 200
## is 0.5 percent below the observed dCov and must not be counted.
d <- binary_xy(401, 167, 6, 3)
r <- both(d$x, d$y, 199, 3)
pe <- exact_binary_p(d$x, d$y, r$dcov)
chk("B3 binary n = 401: dcov.test p exact", identical(r$dcov$p.value, pe))
chk("B3 binary n = 401: dcor.test p exact", identical(as.numeric(r$dcor$p.value), pe))
## B4: a small p-value decided by ties. n = 200, n1 = 60, m1 = 65, n11 = 30.
d <- binary_xy(200, 60, 65, 30)
r <- both(d$x, d$y, 999, 1)
pe <- exact_binary_p(d$x, d$y, r$dcov)
chk("B4 binary n = 200: both p exact", identical(r$dcov$p.value, pe) && identical(as.numeric(r$dcor$p.value), pe))

## ---- C. A small real difference is not a tie ----
## x = diag(50) with x[1, 1] = 1 + e, and y marks unit 1. Unit 1 is then
## farther from the other units than they are from each other. Write
## a = sqrt(2) and d1 = sqrt(1 + (1 + e)^2). Then S(pi) = -2 A[m, m], where
## m is the unit that receives y = 1, and
## S(m = 1) - S(m != 1) = 4 * 48 * (d1 - a) / 50 > 0. So the replicates take
## two values, and only a permutation that leaves unit 1 in place ties the
## observed statistic. That has probability 1/50. The count must be the
## number of replicates in the upper group. A tolerance that is too wide
## counts every permutation and returns p = 1. In units of eps * L, where
## the planned tolerance is 4, the gap is about 630 for e = 1e-12, 63 for
## e = 1e-13, and 18 for e = 2^-45.
for (e in c(1e-12, 1e-13, 2^-45)) {
  x50 <- diag(50)
  x50[1, 1] <- 1 + e
  y50 <- c(1, rep(0, 49))
  r <- both(x50, y50, 999, 1)
  d1 <- sqrt(1 + (1 + e)^2)
  ## d1 - a computed without cancellation
  gap <- 4 * 48 * ((2 * e + e^2) / (d1 + sqrt(2))) / 50
  S_obs <- r$dcov$statistic * 50
  upper <- sum(r$dcov$replicates * 50 > S_obs - gap / 2)
  chk(sprintf("C near-tie e = %.3g: dcov.test p is the count of the upper group", e),
      upper >= 1 && upper < 100 && identical(r$dcov$p.value, (1 + upper) / 1000))
  chk(sprintf("C near-tie e = %.3g: dcor.test p equals dcov.test p", e),
      identical(as.numeric(r$dcor$p.value), r$dcov$p.value))
}

## ---- D. Nine points with repeated values: exact p-value 1/14 ----
## Counting all 9! = 362880 permutations in integer arithmetic gives
## 25920 / 362880 = 1/14. The next smaller value of dCov is 12.6 percent
## below the observed one. Counting its permutations as well would give
## 51840 / 362880 = 1/7.
x9 <- c(0, 0, 0, 1, 1, 1, 2, 2, 2)
y9 <- c(0, 0, 1, 0, 1, 1, 1, 2, 2)
r <- both(x9, y9, 9999, 2)
chk("D nine points: dcov.test p consistent with 1/14", mc_ok(r$dcov$p.value, 1 / 14, 9999))
chk("D nine points: dcor.test p equals dcov.test p", identical(as.numeric(r$dcor$p.value), r$dcov$p.value))
## The same data, compared with the exact count for the permutations drawn.
chk("D nine points: both p exact", p_both_exact(x9, y9, 9999, 2, x9, y9))
## With index = 2 the squared distances are whole numbers too. Here
## S = 4 * (sum((x - xbar) * (y_pi - ybar)))^2, which is exactly 0 for every
## permutation with zero covariance, so many replicates are 0.
chk("D index = 2, nine points: both p exact", p_both_exact(x9, y9, 999, 6, x9, y9, index = 2))
chk("D index = 2, x times 0.1: both p exact",
    p_both_exact(x9 * 0.1, y9, 999, 6, x9, y9, scale = 0.1^2, index = 2))
## A two-column x: three units at each corner of a 3 by 4 rectangle. The
## distances are 3, 4 and 5.
rect <- cbind(c(0, 3, 0, 3), c(0, 0, 4, 4))[rep(1:4, 3), ]
yb <- c(0, 0, 1, 0, 1, 1, 0, 0, 1, 0, 1, 1)
chk("D rectangle, matrix x: both p exact", p_both_exact(rect, yb, 999, 4, rect, yb))
chk("D rectangle times 0.1: both p exact", p_both_exact(rect * 0.1, yb, 999, 4, rect, yb, scale = 0.1))
## n = 100: x has four levels and y marks two units, so ties are frequent.
x100 <- rep(0:3, 25)
y100 <- as.numeric(1:100 %in% c(1, 2))
chk("D n = 100, whole numbers: both p exact", p_both_exact(x100, y100, 499, 8, x100, y100))
chk("D n = 100, x times 0.1, y times 0.7: both p exact",
    p_both_exact(x100 * 0.1, y100 * 0.7, 499, 8, x100, y100, scale = 0.1 * 0.7))

## ---- E. Changing the units of measurement leaves the p-value unchanged ----
## Multiplying x or y by a positive constant multiplies every statistic by
## the same constant, so with one seed the same permutations must be
## counted. Integers are stored exactly. Their multiples of 0.1, 0.7, 0.03
## and 1.1 are not, so ties that are exact for the integers are perturbed in
## the 16th digit for the multiples. Each p-value, from dcov.test and from
## dcor.test, must still equal the exact count for the whole numbers.
for (n in c(6, 8, 10)) {
  x_int <- 1:n
  for (yname in c("two values", "three values", "1:n")) {
    set.seed(100 + n)
    y_int <- sample(switch(yname, "two values" = (1:n) %% 2, "three values" = (1:n) %% 3, "1:n" = 1:n))
    ## the p-value for the whole numbers must itself be the exact count
    chk(sprintf("E n = %d, y %s: whole numbers, both p exact", n, yname),
        p_both_exact(x_int, y_int, 999, 7, x_int, y_int))
    for (mult in c(0.1, 0.7, 0.03, 1.1)) {
      chk(sprintf("E n = %d, y %s, x times %g", n, yname, mult),
          p_both_exact(x_int * mult, y_int, 999, 7, x_int, y_int, scale = mult))
      chk(sprintf("E n = %d, y %s, y times %g", n, yname, mult),
          p_both_exact(x_int, y_int * mult, 999, 7, x_int, y_int, scale = mult))
    }
  }
}

## ---- F. The observed statistic is exactly 0 ----
## Every (x, y) combination appears once, so the sample is exactly
## independent and dCov is 0. No permutation can give a smaller value, so
## the p-value is 1. The levels are not stored exactly, so a computed sum
## that is 0 in exact arithmetic can be rounding noise of either sign. No
## replicate may be NaN.
xf <- rep(c(0.1, 0.2, 0.3), each = 3)
yf <- rep(c(0.1, 0.7, 1.3), 3)
r <- suppressWarnings(both(xf, yf, 999, 5))
chk("F factorial: dcov.test p = 1", identical(r$dcov$p.value, 1))
chk("F factorial: dcor.test p = 1", identical(as.numeric(r$dcor$p.value), 1))
chk("F factorial: no NaN replicates", !anyNA(r$dcov$replicates) && !anyNA(r$dcor$replicates))
## Observed data dependent, some permutations exactly independent.
r <- suppressWarnings(both(c(0, 0, 0, 1, 1, 1), c(0, 0, 1, 1, 2, 2), 999, 1))
chk("F zero replicates: p not NA and equal",
    !is.na(r$dcor$p.value) && identical(r$dcov$p.value, as.numeric(r$dcor$p.value)))

## In exact arithmetic 288 of the 720 permutations of this data set give
## S = 0, so the check also requires that such a replicate is 0, not NaN.
x6 <- c(0, 0, 0, 1, 1, 1)
y6 <- c(0, 0, 1, 1, 2, 2)
chk("F zero replicates: both p exact", p_both_exact(x6, y6, 999, 1, x6, y6))
## A replicate whose computed sum is negative. The observed x and y are
## dependent. In 216 of the 1680 distinct arrangements of y each level of x
## meets each level of y once, so dCov is 0 in exact arithmetic. The levels
## are not stored exactly, and for these levels the computed sum is negative
## for such arrangements. The square root of a negative sum is NaN.
xg <- rep(c(0.1, 0.2, 0.3), each = 3)
yg <- c(0.3, 0.3, 0.6, 0.3, 0.6, 0.7, 0.6, 0.7, 0.7)
r <- suppressWarnings(both(xg, yg, 999, 1))
chk("F negative replicate sums: no NaN replicates", !anyNA(r$dcov$replicates) && !anyNA(r$dcor$replicates))
chk("F negative replicate sums: p-values equal, not NA",
    !is.na(r$dcov$p.value) && identical(r$dcov$p.value, as.numeric(r$dcor$p.value)))

## ---- G. Continuous data: nothing changes ----
## With continuous data no replicate ties the observed value, so the
## p-value is the plain count of replicates at or above the statistic. x
## and y are independent here, so replicates fall on both sides.
set.seed(11)
xc <- rnorm(40)
yc <- rnorm(40)
r <- both(xc, yc, 499, 4)
chk("G continuous: dcov.test p is the plain count",
    r$dcov$p.value > 0.05 && r$dcov$p.value < 0.95 &&
    identical(r$dcov$p.value, (1 + sum(r$dcov$replicates >= r$dcov$statistic)) / 500))
chk("G continuous: dcor.test p equals dcov.test p", identical(as.numeric(r$dcor$p.value), r$dcov$p.value))

## ---- H. The order of the units does not change the statistic ----
## The statistic is a sum over pairs of units, and a sum does not depend on
## the order of its terms. Listing the same units in another order must
## give the same statistic to the last bit.
set.seed(12)
o <- sample(40)
chk("H reordered units: dcov identical", identical(dcov(xc, yc), dcov(xc[o], yc[o])))
chk("H reordered units: dcor identical", identical(dcor(xc, yc), dcor(xc[o], yc[o])))

## The same with data rounded to one decimal place and 20 orders. Many
## pairs of units are then the same distance apart, and a centered distance
## that depends on which unit of a pair is listed first changes the sum.
set.seed(11)
x1 <- round(rnorm(40), 1)
y1 <- round(rnorm(40), 1)
set.seed(12)
same <- replicate(20, {
  o <- sample(40)
  identical(dcov(x1, y1), dcov(x1[o], y1[o])) && identical(dcor(x1, y1), dcor(x1[o], y1[o]))
})
chk("H one-decimal data, 20 reorderings: identical", all(same))

cat(sprintf("%-66s %s\n", names(results), results), sep = "")
if (any(results != "pass")) {
  stop("failed: ", paste(names(results)[results != "pass"], collapse = "; "))
}

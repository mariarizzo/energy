## Tests for ties in the permutation p-values of eqdist.etest, disco,
## disco.between, mvI.test, pdcov.test, pdcor.test and mutualIndep.test.
##
## Each of these tests returns the p-value (1 + M) / (1 + R). R is the
## number of permutations. When M is the number of permutations whose
## statistic is greater than or equal to the observed statistic, the test
## rejects a true null hypothesis at level alpha with probability at most
## alpha. A permutation that ties the observed statistic must therefore add
## 1 to M. If it does not, the p-value is too small.
##
## The package has no testthat dependency, so each check runs inside chk(),
## which prints a failure when it happens. The file stops at the end if any
## check failed, so that one run reports every check.
suppressMessages(library(energy))

n_pass <- 0
failed <- character(0)
## got and want are evaluated inside tryCatch, so an error in either one
## is recorded as a failure of this check and the file goes on.
chk <- function(name, got, want = TRUE) {
  msg <- tryCatch({
    if (isTRUE(all.equal(got, want, tolerance = 1e-10))) { "" } else {
      paste("got", paste(format(got, digits = 6), collapse = " "),
            "want", paste(format(want, digits = 6), collapse = " "))
    }
  }, error = function(e) { conditionMessage(e) })
  if (msg == "") { n_pass <<- n_pass + 1 } else {
    failed <<- c(failed, name)
    cat("FAIL", name, "--", msg, "\n")
  }
}
p_from <- function(M, R) { (1 + M) / (1 + R) }
## Sample j has sizes[j] units, and the first k[j] of them are ones.
make_x <- function(k, sizes) {
  unlist(lapply(seq_along(k), function(j) {
    rep(c(1, 0), c(k[j], sizes[j] - k[j]))
  }))
}

## ---- S. The test must not reject more often than its level ----
## Six units with values 1, 1, 1, 0, 0, 0 are split into two samples of 3.
## There are choose(6, 3) = 20 splits, all equally likely under the null
## hypothesis. Every statistic here is largest for the 2 splits that put
## the three ones in one sample, so the exact p-value of those splits is
## 2/20 = 0.10 and that of the other 18 is 1. A valid test at level 0.05
## rejects for none of the 20. A test that drops ties returns 1/(1 + R)
## for the 2 extreme splits, and so rejects a true null hypothesis with
## probability 0.10. For disco the F ratio of an extreme split is Inf,
## because the distances inside each sample are all 0. An infinite
## replicate ties an infinite observed statistic. For pdcov.test, z is 1
## for one unit, which leaves the statistic as it is without z.
g <- rep(1:2, each = 3)
z <- c(0, 0, 0, 0, 0, 1)
for (k1 in c(0, 3)) {
  x <- make_x(c(k1, 3 - k1), c(3, 3))
  p_S <- list(
    eqdist.etest = function() { eqdist.etest(matrix(x), c(3, 3), R = 999) },
    disco.between = function() { disco.between(x, factors = g, R = 999) },
    disco = function() { disco(x, factors = g, R = 999) },
    mvI.test = function() { mvI.test(matrix(x), matrix(g), R = 999) },
    mutualIndep.test = function() { mutualIndep.test(cbind(x, g), R = 999) },
    pdcov.test = function() { pdcov.test(x, g, z, R = 999) },
    pdcor.test = function() { pdcor.test(x, g, z, R = 999) })
  for (nm in names(p_S)) {
    set.seed(k1)
    chk(paste0("S ", nm, ", ", k1, " ones in sample 1"),
        unname(p_S[[nm]]()$p.value > 0.05))
  }
}

## ---- Recovering the permutations that a test drew ----
## The checks below compare a returned p-value with the exact count for the
## permutations that the test drew. disco, disco.between and
## mutualIndep.test draw them with boot::boot, which draws the same
## permutations for a given seed whatever the data and the statistic are.
## For a permutation i, disco gives unit u the sample label g[i[u]].
boot_perms <- function(n, R, seed) {
  set.seed(seed)
  boot::boot(matrix(0, n, 1), function(d, i) { i }, sim = "permutation",
             R = R)$t
}
## eqdist.etest draws them in C with permute() in src/utilities.c. This is
## the same loop in R. The C code does not reset the permutation between
## replicates, and neither does this function. Position u then holds unit
## p[u], so unit p[u] gets the sample label g[u].
eqdist_perms <- function(n, R, seed) {
  set.seed(seed)
  perm <- seq_len(n)
  out <- matrix(0L, R, n)
  for (b in seq_len(R)) {
    m <- n
    for (i in seq_len(n - 1)) {
      j <- floor(runif(1, 0, m)) + 1
      keep <- perm[j]
      perm[j] <- perm[m]
      perm[m] <- keep
      m <- m - 1
    }
    out[b, ] <- perm
  }
  out
}
eqdist_labels <- function(p, g) {
  lab <- g
  lab[p] <- g
  lab
}
## Both functions must reproduce what the package draws. Continuous data
## have no ties, so the p-value is the plain count over the statistics of
## the recovered permutations. With R = 0, disco.between returns the
## between component and eqdist.e the E-statistic.
set.seed(100)
x <- rnorm(30)
g <- rep(1:2, c(12, 18))
b_rep <- apply(boot_perms(30, 199, 101), 1, function(i) {
  disco.between(x, factors = g[i], R = 0)
})
set.seed(101)
chk("boot_perms gives the permutations of disco.between",
    disco.between(x, factors = g, R = 199)$p.value,
    p_from(sum(b_rep >= disco.between(x, factors = g, R = 0)), 199))
e_rep <- apply(eqdist_perms(30, 199, 101), 1, function(p) {
  eqdist.e(matrix(x[p]), c(12, 18))
})
set.seed(101)
e_C <- .C("ksampleEtest", x = as.double(x), byrow = 1L, nsamples = 2L,
          sizes = c(12L, 18L), dim = 1L, R = 199L, e0 = 0, e = double(199),
          pval = 0, PACKAGE = "energy")$e
chk("eqdist_perms gives the permutations of eqdist.etest", e_rep, e_C)

## ---- A. No permutation can change the statistic: the p-value is 1 ----
## The rows of diag(12) are 12 points that are all sqrt(2) apart. Moving
## the sample labels among such points cannot change a statistic that
## depends only on the distances, so every permutation ties the observed
## statistic. For mvI.test the same holds when x = diag(12), whatever y is.
d <- dist(diag(12))
g <- rep(1:3, each = 4)
set.seed(12)
chk("A eqdist.etest",
    eqdist.etest(d, c(4, 4, 4), distance = TRUE, R = 199)$p.value, 1)
set.seed(12)
chk("A disco.between",
    disco.between(d, factors = g, distance = TRUE, R = 199)$p.value, 1)
set.seed(12)
chk("A disco",
    unname(disco(d, factors = g, distance = TRUE, R = 199)$p.value), 1)
set.seed(12)
chk("A mvI.test", mvI.test(diag(12), matrix(1:12), R = 199)$p.value, 1)

## ---- B. Whole-number data: the order of the statistics is exact ----
## Write S_j for the sum of the distances inside sample j over ordered
## pairs, and n_j for its size. The DISCO between component is
## B = total - sum_j S_j / (2 n_j), and no permutation changes the total.
## The DISCO F ratio is B / (W / (N - k)) with W = total - B, so it
## increases with B. The E-statistic of eqdist.etest is 2 B for two
## samples and k B for k samples of equal size. So a permutation's
## statistic is at least the observed one exactly when its
## sum_j S_j / n_j is at most the observed one. inside() multiplies that
## sum by the product of the n_j. For whole-number data the distances are
## whole numbers, so R computes inside() without rounding error. Data
## a + b * x with b > 0 have the same order, because every distance is
## multiplied by b.
inside <- function(lab, d, sizes) {
  sum(sapply(seq_along(sizes), function(j) {
    (prod(sizes) / sizes[j]) * sum(d[lab == j, lab == j])
  }))
}
## The exact p-value for the drawn permutations. Each row of labs gives the
## sample labels of units 1, ..., N under one permutation.
drawn_p <- function(labs, d, g, sizes) {
  w <- apply(labs, 1, inside, d = d, sizes = sizes)
  p_from(sum(w <= inside(g, d, sizes)), nrow(labs))
}
## Check the tests on data a + b * x. The exact order comes from x.
check_B <- function(label, x, sizes, seed, a = 0, b = 1, eqdist = TRUE) {
  R <- 999
  n <- length(x)
  d <- abs(outer(x, x, "-"))
  g <- rep(seq_along(sizes), sizes)
  labs <- t(apply(boot_perms(n, R, seed), 1, function(i) { g[i] }))
  p_drawn <- drawn_p(labs, d, g, sizes)
  set.seed(seed)
  chk(paste(label, "disco.between"),
      disco.between(a + b * x, factors = g, R = R)$p.value, p_drawn)
  set.seed(seed)
  chk(paste(label, "disco"),
      unname(disco(a + b * x, factors = g, R = R)$p.value), p_drawn)
  if (eqdist) {
    labs <- t(apply(eqdist_perms(n, R, seed), 1, eqdist_labels, g = g))
    set.seed(seed)
    chk(paste(label, "eqdist.etest"),
        eqdist.etest(matrix(a + b * x), sizes, R = R)$p.value,
        drawn_p(labs, d, g, sizes))
  }
}
## B1: 20 and 20 units with 5 ones each, moved to 0.3 and 0.4. The two
## samples are alike, so the statistic is 0 in exact arithmetic, which is
## its smallest value, and the p-value is 1. R stores 0.3, 0.4 and their
## difference rounded to about 16 digits, so the computed statistic of
## disco is a rounding error near 1e-14 and not 0.
check_B("B1", make_x(c(5, 5), c(20, 20)), c(20, 20), seed = 1,
        a = 0.3, b = 0.1)
## B2: 6 and 4 ones, moved to 0.3 and 0.4. Over all permutations the
## p-value is 1 - P(k1 = 5) = 0.716, and 0.273 without the ties at k1 = 4
## and k1 = 6. B3: the data of B2 multiplied by 1e-12, because a rule for
## ties must not depend on the unit of measurement.
check_B("B2", make_x(c(6, 4), c(20, 20)), c(20, 20), seed = 2,
        a = 0.3, b = 0.1)
check_B("B3", make_x(c(6, 4), c(20, 20)), c(20, 20), seed = 3,
        a = 0.3e-12, b = 0.1e-12)
## B4: a p-value near 0.05 that the ties decide. With 8 and 2 ones the
## p-value over all permutations is P(k1 <= 2) + P(k1 >= 8) = 0.065, and
## 0.0084 without the ties.
check_B("B4", make_x(c(8, 2), c(20, 20)), c(20, 20), seed = 4)
## B5: unequal samples of 15 and 25 units with 3 and 7 ones.
check_B("B5", make_x(c(3, 7), c(15, 25)), c(15, 25), seed = 5)
## B6: the values 0, 1 and 3 in unequal samples, moved to 0.3, 0.4 and
## 0.6. With three distinct distances the sums in eqdist.etest also round
## differently from one permutation to the next.
x3 <- c(rep(c(0, 1, 3), c(7, 5, 3)), rep(c(0, 1, 3), c(9, 8, 8)))
check_B("B6", x3, c(15, 25), seed = 6, a = 0.3, b = 0.1)
## B7: three samples of 12 units with 5, 3 and 1 ones.
check_B("B7", make_x(c(5, 3, 1), c(12, 12, 12)), c(12, 12, 12), seed = 7)
## B8: three unequal samples. The E-statistic is not a multiple of B when
## three samples differ in size, so eqdist.etest is left out.
check_B("B8", make_x(c(4, 3, 1), c(8, 12, 16)), c(8, 12, 16), seed = 8,
        eqdist = FALSE)

## ---- C. A small real difference is not a tie ----
## The data of B5 with unit 1, a one in sample 1, moved to 1 + 2^-20. Every
## distance is then a multiple of 2^-20, so R still computes inside()
## without rounding error. Unit 1 adds 28 * 2^-20 to S_1 when it is in
## sample 1 and 48 * 2^-20 to S_2 when it is in sample 2. Two permutations
## with the same counts of ones therefore have statistics that differ by
## about 4 parts in 1e7 when unit 1 is in different samples. The smaller
## one is not a tie and must not be counted.
x <- make_x(c(3, 7), c(15, 25))
x[1] <- 1 + 2^-20
d <- abs(outer(x, x, "-"))
g <- rep(1:2, c(15, 25))
w <- apply(boot_perms(40, 999, 11), 1, function(i) {
  inside(g[i], d, c(15, 25))
})
w_obs <- inside(g, d, c(15, 25))
chk("C some statistics differ from the observed one by the small amount",
    any(w != w_obs & abs(w - w_obs) < 1e-3))
check_B("C", x, c(15, 25), seed = 11)

## ---- D, E. mvI.test, pdcov.test and pdcor.test with 0/1 data ----
## These tests return their replicates, so parts D and E check only how the
## replicates are counted. For data with few distinct values the statistic
## has only a few values in exact arithmetic. The computed replicates then
## fall into groups: inside a group they differ by rounding error, and two
## groups are much farther apart. We require that no two neighboring values
## are between 1e-9 and 1e-6 apart, so the groups cannot be mistaken, and
## we count the replicates in the group of the observed statistic or in a
## higher group.
grouped_p <- function(obs, reps) {
  stopifnot(all(is.finite(c(obs, reps))))
  gaps <- diff(sort(c(obs, reps)))
  stopifnot(!any(gaps > 1e-9 & gaps < 1e-6))
  p_from(sum(reps > obs - 1e-9), length(reps))
}
## x has K ones among n units, y has m ones, and n11 units have both.
tab <- function(n11, n, K, m) {
  list(x = rep(c(1, 0), c(K, n - K)),
       y = c(rep(1, n11), rep(0, K - n11),
             rep(1, m - n11), rep(0, n - K - m + n11)))
}
## D: 10 units have x = 1 and 10 have y = 1, among 40. Under independence
## we expect 10 * 10 / 40 = 2.5 units with both, which no permutation can
## give. That avoids a separate fault: when a permutation gives exactly
## the expected number, the statistic is 0 in exact arithmetic, mvI.test
## computes NaN for it, and the p-value is NA.
for (n11 in c(1, 3)) {
  tb <- tab(n11, 40, 10, 10)
  set.seed(20 + n11)
  r <- mvI.test(matrix(tb$x), matrix(tb$y), R = 999)
  chk(paste0("D mvI.test n11=", n11), r$p.value,
      grouped_p(r$estimate, r$replicates))
}
## Continuous data have no ties, and the p-value is the plain count.
set.seed(29)
r <- mvI.test(matrix(rnorm(60), 30), matrix(rnorm(30), 30), R = 199)
chk("D mvI.test continuous", r$p.value,
    p_from(sum(r$replicates >= r$estimate), 199))

## pdcor.test divides the statistic and every replicate by the same
## positive number, so its p-value must equal that of pdcov.test.
check_E <- function(label, x, y, z, R, seed) {
  set.seed(seed)
  r <- pdcov.test(x, y, z, R = R)
  set.seed(seed)
  r2 <- pdcor.test(x, y, z, R = R)
  chk(paste(label, "pdcov.test"), r$p.value,
      grouped_p(r$statistic, r$replicates))
  chk(paste(label, "pdcor.test"), r2$p.value,
      grouped_p(r$statistic, r$replicates))
}
## E1: z is 1 for one unit and 0 for the others, which leaves the
## statistic as it is without z. It has one value for each n11, so many
## permutations tie.
tb <- tab(2, 40, 10, 12)
check_E("E1", tb$x, tb$y, c(rep(0, 39), 1), R = 999, seed = 31)
## E2: z is 1 for two of 16 units. This z does change the statistic. Ties
## are rare here, so R is larger.
check_E("E2", rep(0:1, each = 8), rep(0:1, 8), c(1, rep(0, 14), 1),
        R = 1999, seed = 32)
set.seed(40)
r <- pdcov.test(rnorm(30), rnorm(30), rnorm(30), R = 199)
chk("E pdcov.test continuous", r$p.value,
    p_from(sum(r$replicates >= r$statistic), 199))

## ---- F. mutualIndep.test with two 0/1 columns ----
## With two columns the statistic is bcdcor(x1[i], x2) for a permutation i,
## and for 0/1 data it depends on i only through n11. The values of bcdcor
## at different n11 are at least 0.007 apart here, so comparing them with a
## margin of 1e-9 gives their exact order.
stat_all <- sapply(0:10, function(k) {
  tb <- tab(k, 40, 10, 12)
  bcdcor(tb$x, tb$y)
})
chk("F bcdcor values are well separated", min(diff(sort(stat_all))) > 0.007)
for (n11 in c(2, 5)) {
  tb <- tab(n11, 40, 10, 12)
  n11_rep <- apply(boot_perms(40, 999, 50 + n11), 1,
                   function(i) { sum(tb$x[i] * tb$y) })
  M <- sum(stat_all[n11_rep + 1] >= stat_all[n11 + 1] - 1e-9)
  set.seed(50 + n11)
  chk(paste0("F mutualIndep.test n11=", n11),
      mutualIndep.test(cbind(tb$x, tb$y), R = 999)$p.value, p_from(M, 999))
}

cat(n_pass, "checks passed,", length(failed), "failed\n")
if (length(failed) > 0) { stop(length(failed), " checks failed") }

## The permutation p-value (1 + M) / (1 + R), where M is the number of the
## R replicates that are greater than or equal to the observed statistic.
## A replicate that ties the observed statistic must add 1 to M. If it
## does not, the p-value is too small and the test rejects a true null
## hypothesis more often than its level.
##
## Two statistics that are equal in exact arithmetic can differ in their
## last digits, because the sums behind them are added in different
## orders. So a replicate also counts when it is below the observed
## statistic by at most tol * s. The scale s is the larger of
## abs(obs) and the mean absolute value of the finite replicates. The
## replicates are part of s because an observed statistic can be 0 in
## exact arithmetic and a rounding error when computed, and abs(obs)
## alone would then give a tolerance near 0. The default tol is
## sqrt(.Machine$double.eps), about 1.5e-8, as in all.equal().
.perm_pvalue <- function(obs, reps, tol = sqrt(.Machine$double.eps)) {
  reps <- as.vector(reps)
  finite_reps <- reps[is.finite(reps)]
  s <- abs(obs)
  if (length(finite_reps) > 0) { s <- max(s, mean(abs(finite_reps))) }
  ## An infinite observed statistic (disco's F ratio when all distances
  ## inside the samples are 0) is tied only by an infinite replicate.
  if (!is.finite(s)) { s <- 0 }
  (1 + sum(reps >= obs - tol * s)) / (1 + length(reps))
}

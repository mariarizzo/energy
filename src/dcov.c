/*
   dcov.c: distance correlation and covariance statistics
   and dCov test for multivariate independence

   Szekely, G.J., Rizzo, M.L., and Bakirov, N.K. (2007)
   "Measuring and testing dependence by correlation of distances"
   Annals of Statistics, Vol. 35 No. 6, pp. 2769-2794.

 Author: Maria L. Rizzo
 energy package
 github.com/mariarizzo/energy
 
 */

#include <R.h>
#include <Rmath.h>
#include "exact_sum.h"

void   dCOVtest(double *x, double *y, int *nrow, int *nreps,
                double *reps, double *DCOV, double *pval);
void   dCOV(double *x, double *y, int *nrow, double *DCOV);
double Akl(double **akl, double **A, int n);
static double sum_products(double **A, double **B, const int *perm, int n,
                           exact_sum *acc);
static double plain_sum_products(double **A, double **B, const int *perm,
                                 int n);
static void   dcov_stats(double **A, double **B, int n, exact_sum *acc,
                         double *raw, double *DCOV);

/* functions in utilities.c */
extern double **alloc_matrix(int r, int c);
extern int    **alloc_int_matrix(int r, int c);
extern void   free_matrix(double **matrix, int r, int c);
extern void   free_int_matrix(int **matrix, int r, int c);
extern void   permute(int *J, int n);
extern void   roworder(double *x, int *byrow, int r, int c);
extern void   Euclidean_distance(double *x, double **Dx, int n, int d);
extern void   index_distance(double **Dx, int n, double index);
extern void   vector2matrix(double *x, double **y, int N, int d, int isroworder);


void dCOVtest(double *x, double *y, int *nrow, int *nreps,
              double *reps, double *DCOV, double *pval) {
    /*  input vectors must expand to distance matrices 
        any exponent must be pre-computed in R
        computes dCov(x,y), dCor(x,y), dVar(x), dVar(y)
        V-statistic is n*dCov^2 where n*dCov^2 --> Q
        DCOV  : vector [dCov, dCor, dVar(x), dVar(y), mean(A), mean(B)]
     */
    int    i, r, M;
    int    n = nrow[0], R = nreps[0];
    int*   perm;
    double **Dx, **Dy, **A, **B;
    double dcov, S, L, tol, cutoff, screen;
    double raw[3];
    double n2 = (double) n * n;
    exact_sum acc;
    Dx = alloc_matrix(n, n);
    Dy = alloc_matrix(n, n);
  	vector2matrix(x, Dx, n, n, 1);
	  vector2matrix(y, Dy, n, n, 1);

    A = alloc_matrix(n, n);
    B = alloc_matrix(n, n);
    Akl(Dx, A, n);
    Akl(Dy, B, n);
    free_matrix(Dx, n, n);
    free_matrix(Dy, n, n);

    /* compute dCov(x,y), dCor(x,y), dVar(x), dVar(y) */
    exact_sum_init(&acc);
    dcov_stats(A, B, n, &acc, raw, DCOV);

    if (R > 0) {
        /* compute the replicates */
        if (DCOV[1] > 0.0) {
            /* A permuted sum S that equals the observed sum raw[0] in exact
               arithmetic must count. The sums are exact, but A and B were
               rounded when they were stored, and that can leave S a little
               below raw[0]. By Cauchy-Schwarz |S| <= L for every
               permutation, so L is the scale of what was added. In tests
               on data that tie in exact arithmetic the shortfall stayed
               below 1.1 * DBL_EPSILON * L, and 4 leaves a margin. */
            L = sqrt(raw[1] * raw[2]);
            tol = 4.0 * DBL_EPSILON * L;
            cutoff = raw[0] - tol;
            /* The exact sum is slow, and most permuted sums are nowhere
               near the cutoff. So we first add the products the plain way.
               A plain sum of m numbers differs from their exact sum by at
               most (m - 1) * (DBL_EPSILON / 2) * (sum of their absolute
               values) (Higham 2002, Accuracy and Stability of Numerical
               Algorithms, eq. 4.4, to first order). Here m <= n^2 and, by
               Cauchy-Schwarz, the sum of absolute values is at most L, so
               screen is more than twice that bound. A plain sum farther
               than screen from the cutoff is on the same side of the
               cutoff as the exact sum, and only the others need the exact
               sum. */
            screen = n2 * DBL_EPSILON * L;
            perm = R_Calloc(n, int);
            M = 0;
            for (i = 0; i < n; i++) {
                perm[i] = i;
            }
            GetRNGstate();
            for (r = 0; r < R; r++) {
                permute(perm, n);
                /* compare the sums themselves: the division and the square
                   root below each round once more */
                S = plain_sum_products(A, B, perm, n);
                if (S >= cutoff + screen) {
                    M++;
                } else if (S >= cutoff - screen) {
                    /* too close to call from the plain sum */
                    S = sum_products(A, B, perm, n, &acc);
                    if (S >= cutoff) {
                        M++;
                    }
                }
                dcov = S / n2;
                if (dcov < 0.0) {
                    /* S is nonnegative in exact arithmetic, so a negative
                       value is rounding error in A and B, and sqrt would
                       return NaN */
                    dcov = 0.0;
                }
                reps[r] = sqrt(dcov);
            }
            *pval = (double) (M + 1) / (double) (R + 1);
            PutRNGstate();
            R_Free(perm);
        } else {
            *pval = 1.0;
        }
    }

    exact_sum_free(&acc);
    free_matrix(A, n, n);
    free_matrix(B, n, n);
    return;
}

void dCOV(double *x, double *y, int *nrow, double *DCOV) {
  /*  input vectors must expand to distance matrices 
      any exponent must be pre-computed in R
        computes dCov(x,y), dCor(x,y), dVar(x), dVar(y)
        V-statistic is n*dCov^2 where n*dCov^2 --> Q
        DCOV  : vector [dCov, dCor, dVar(x), dVar(y)]
     */

    int    n = nrow[0];
    double **Dx, **Dy, **A, **B;
    double raw[3];
    exact_sum acc;

    Dx = alloc_matrix(n, n);
    Dy = alloc_matrix(n, n);
		vector2matrix(x, Dx, n, n, 1);
		vector2matrix(y, Dy, n, n, 1);

    A = alloc_matrix(n, n);
    B = alloc_matrix(n, n);
    Akl(Dx, A, n);
    Akl(Dy, B, n);
    free_matrix(Dx, n, n);
    free_matrix(Dy, n, n);

    /* compute dCov(x,y), dCor(x,y), dVar(x), dVar(y) */
    exact_sum_init(&acc);
    dcov_stats(A, B, n, &acc, raw, DCOV);
    exact_sum_free(&acc);

    free_matrix(A, n, n);
    free_matrix(B, n, n);
    return;
}

double Akl(double **akl, double **A, int n) {
    /* -computes the A_{kl} or B_{kl} distances from the
        distance matrix (a_{kl}) or (b_{kl}) for dCov, dCor, dVar
        dCov = mean(Akl*Bkl), dVar(X) = mean(Akl^2), etc.
    */
    int j, k;
    double *akbar;
    double abar;
    exact_sum row, all;

    exact_sum_init(&row);
    exact_sum_init(&all);
    akbar = R_Calloc(n, double);
    for (k = 0; k < n; k++) {
        /* Two units whose rows hold the same distances in a different
           order must get the same row mean, so each row sum is exact. The
           grand sum is taken over all n^2 distances and not over the
           rounded row sums, for the same reason. */
        exact_sum_reset(&row);
        for (j = 0; j < n; j++) {
            exact_sum_add(&row, akl[k][j]);
            exact_sum_add(&all, akl[k][j]);
        }
        akbar[k] = exact_sum_value(&row) / (double) n;
    }
    abar = exact_sum_value(&all) / ((double) n * (double) n);

    for (k = 0; k < n; k++) {
        for (j = k; j < n; j++) {
            /* akbar[k] + akbar[j] is the same double whichever unit is
               listed first. Subtracting the two means one after the other
               is not, and the result would then depend on the order of
               the units. */
            A[k][j] = (akl[k][j] + abar) - (akbar[k] + akbar[j]);
            A[j][k] = A[k][j];
        }
    }
    R_Free(akbar);
    exact_sum_free(&row);
    exact_sum_free(&all);
    return(abar);
}

static double sum_products(double **A, double **B, const int *perm, int n,
                           exact_sum *acc) {
    /* exact sum over k, j of A[k][j] * B[perm[k]][perm[j]], rounded once.
       perm == NULL means the identity. Each product is rounded when it is
       formed, and two permutations that give the same set of products
       then give the same sum to the last bit.

       A and B are symmetric, so the (k, j) and (j, k) products are the
       same double. We form each off-diagonal product once and add twice
       its value. Doubling a double is exact, so the sum is unchanged and
       the loop does half the work. */
    int j, k, K, J;

    exact_sum_reset(acc);
    for (k = 0; k < n; k++) {
        K = (perm == NULL) ? k : perm[k];
        exact_sum_add(acc, A[k][k] * B[K][K]);
        for (j = k + 1; j < n; j++) {
            J = (perm == NULL) ? j : perm[j];
            exact_sum_add(acc, 2.0 * (A[k][j] * B[K][J]));
        }
    }
    return exact_sum_value(acc);
}

static double plain_sum_products(double **A, double **B, const int *perm,
                                 int n) {
    /* the same products as sum_products, added the ordinary way; used
       only to decide whether a permutation needs the exact sum */
    int j, k, K, J;
    double s = 0.0;

    for (k = 0; k < n; k++) {
        K = perm[k];
        s += A[k][k] * B[K][K];
        for (j = k + 1; j < n; j++) {
            J = perm[j];
            s += 2.0 * (A[k][j] * B[K][J]);
        }
    }
    return s;
}

static void dcov_stats(double **A, double **B, int n, exact_sum *acc,
                       double *raw, double *DCOV) {
    /* raw  : [sum A*B, sum A*A, sum B*B], before any division
       DCOV : [dCov, dCor, dVar(x), dVar(y)] */
    int k;
    double V, n2 = (double) n * n;

    raw[0] = sum_products(A, B, NULL, n, acc);
    raw[1] = sum_products(A, A, NULL, n, acc);
    raw[2] = sum_products(B, B, NULL, n, acc);
    DCOV[0] = raw[0];
    DCOV[1] = 0.0;
    DCOV[2] = raw[1];
    DCOV[3] = raw[2];
    for (k = 0; k < 4; k++) {
        DCOV[k] /= n2;
        if (DCOV[k] > 0) {
            DCOV[k] = sqrt(DCOV[k]);
        } else {
            DCOV[k] = 0.0;
        }
    }
    /* compute dCor(x, y) */
    V = DCOV[2] * DCOV[3];
    if (V > DBL_EPSILON) {
        DCOV[1] = DCOV[0] / sqrt(V);
    } else {
        DCOV[1] = 0.0;
    }
}

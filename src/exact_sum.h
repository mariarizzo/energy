/*
   exact_sum.h: add doubles so that the result is the exact sum of the
   stored numbers, rounded once.

   Plain addition rounds after every term, so its result depends on the
   order of the terms. dcov.test compares sums of the same products added
   in different orders, and two such sums that are equal in exact
   arithmetic then differ in their last bits (GitHub issue 11). A sum that
   is rounded only once, at the end, cannot depend on the order.

   The accumulator keeps the running sum as a short list of doubles, the
   "partials". Their binary digits do not overlap, and their exact sum is
   the exact sum of everything added so far. This is the grow-expansion of
   Shewchuk (1997), "Adaptive precision floating-point arithmetic and fast
   robust geometric predicates", Discrete & Computational Geometry 18,
   305-363. Python's math.fsum uses the same method.

   The code relies on IEEE double arithmetic. Do not compile it with
   -ffast-math or any other flag that lets the compiler reorder additions.
*/
#ifndef ENERGY_EXACT_SUM_H
#define ENERGY_EXACT_SUM_H

typedef struct {
    double *p;   /* partials, in increasing magnitude */
    int     n;   /* number of partials in use */
    int     cap; /* allocated length of p */
} exact_sum;

void   exact_sum_init(exact_sum *s);
void   exact_sum_reset(exact_sum *s);
void   exact_sum_free(exact_sum *s);
void   exact_sum_add(exact_sum *s, double x);
double exact_sum_value(const exact_sum *s);

#endif

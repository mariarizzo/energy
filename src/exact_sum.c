/*
   exact_sum.c: see exact_sum.h.
*/
#include <R.h>
#include <math.h>
#include "exact_sum.h"

void exact_sum_init(exact_sum *s) {
    /* Doubles span about 2100 binary digits and each partial holds 53 of
       them, so about 40 partials can exist at once. 64 leaves room, and
       exact_sum_add grows the array if that were ever exceeded. */
    s->cap = 64;
    s->n = 0;
    s->p = R_Calloc(s->cap, double);
}

void exact_sum_reset(exact_sum *s) {
    s->n = 0;
}

void exact_sum_free(exact_sum *s) {
    R_Free(s->p);
    s->p = NULL;
    s->n = 0;
    s->cap = 0;
}

void exact_sum_add(exact_sum *s, double x) {
    int i = 0, j;
    double y, t, hi, lo, yr;

    for (j = 0; j < s->n; j++) {
        y = s->p[j];
        /* the two-term step below is exact only when |x| >= |y| */
        if (fabs(x) < fabs(y)) {
            t = x;
            x = y;
            y = t;
        }
        /* hi is x + y rounded, and lo is what the rounding dropped, so
           hi + lo == x + y exactly */
        hi = x + y;
        yr = hi - x;
        lo = y - yr;
        if (lo != 0.0) {
            s->p[i++] = lo;
        }
        x = hi;
    }
    s->n = i;
    if (x != 0.0) {
        if (s->n == s->cap) {
            s->cap *= 2;
            s->p = R_Realloc(s->p, s->cap, double);
        }
        s->p[s->n++] = x;
    }
}

double exact_sum_value(const exact_sum *s) {
    int n = s->n;
    double x, y, yr, hi = 0.0, lo = 0.0;

    if (n == 0) {
        return 0.0;
    }
    hi = s->p[--n];
    /* add the partials from the largest down until one addition drops
       digits; the partials not yet added are smaller than lo */
    while (n > 0) {
        x = hi;
        y = s->p[--n];
        hi = x + y;
        yr = hi - x;
        lo = y - yr;
        if (lo != 0.0) {
            break;
        }
    }
    /* hi is now the exact sum rounded to nearest, with one exception. If
       hi + lo lies exactly half way between two doubles, the partials
       below lo decide which of the two is nearer, and round-to-even may
       have picked the other one. */
    if (n > 0 && ((lo < 0.0 && s->p[n - 1] < 0.0) ||
                  (lo > 0.0 && s->p[n - 1] > 0.0))) {
        y = lo * 2.0;
        x = hi + y;
        yr = x - hi;
        if (y == yr) {
            hi = x;
        }
    }
    return hi;
}

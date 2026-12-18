/* Shared by the translation units of the core; not part of the interface of hht_core.h. */
#ifndef HHT_INTERNAL_H
#define HHT_INTERNAL_H

#include <stddef.h>

#include "hht_core.h"

/* Slack for the knots added by the boundary extension (at most 2 on each side). */
#define HHT_KNOT_SLACK 8

/* The pointers into the caller's scratch buffers that one sifting needs. */
typedef struct hht_scratch {
    double *kx, *ky, *h, *m, *cp, *dp; /* knots, spacings, second derivatives, Thomas coefficients: n + slack each */
    double *upper, *lower, *mean;      /* the two envelopes and their mean: n each */
    int64_t *maxima, *minima;          /* extrema indices: n + slack each */
} hht_scratch;

hht_scratch hht_scratch_bind(int64_t n, double *doubles, int64_t *ints);

/* Interpolation of the knots (xk, yk) at xq. nk >= 2 unless noted. Scratch: 4 * nk doubles for the cubic. */
int hht_cubic(const double *xk, const double *yk, int64_t nk, const double *xq, int64_t nq, double *out,
              double *h, double *m, double *cp, double *dp);
int hht_linear(const double *xk, const double *yk, int64_t nk, const double *xq, int64_t nq, double *out);

/* The envelope through the extrema idx[0..count) of x, over the sample times t[0..n), into out[0..n). */
int hht_envelope(const hht_scratch *w, const double *t, const double *x, int64_t n, const int64_t *idx,
                 int64_t count, const hht_options *opts, double *out);

/* One IMF of x into h (n values); *done receives the number of sifting iterations. */
int hht_sift(const hht_scratch *w, const double *t, const double *x, int64_t n, const hht_options *opts, double *h,
             int64_t *done);

double hht_sum_squares(const double *a, int64_t n);

#endif

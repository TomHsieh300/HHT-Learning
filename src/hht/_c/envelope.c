/* The envelope of one family of extrema: knots (with the mirror extension), then the chosen interpolation. */
#include "internal.h"

#define MIRRORED 2 /* extrema mirrored about each end */

/* Appends to w->kx / w->ky the extrema idx[0..count) mirrored about the first and last sample time. */
static int64_t mirrored_knots(const hht_scratch *w, const double *t, const double *x, int64_t n, const int64_t *idx,
                              int64_t count) {
    int64_t left[MIRRORED], right[MIRRORED], nl = 0, nr = 0, k = 0;
    for (int64_t j = 0; j < count && nl < MIRRORED; j++)
        if (t[idx[j]] > t[0]) left[nl++] = idx[j];
    for (int64_t j = count - 1; j >= 0 && nr < MIRRORED; j--)
        if (t[idx[j]] < t[n - 1]) right[nr++] = idx[j];
    for (int64_t j = nl - 1; j >= 0; j--) { w->kx[k] = 2.0 * t[0] - t[left[j]]; w->ky[k++] = x[left[j]]; }
    for (int64_t j = 0; j < count; j++) { w->kx[k] = t[idx[j]]; w->ky[k++] = x[idx[j]]; }
    for (int64_t j = 0; j < nr; j++) { w->kx[k] = 2.0 * t[n - 1] - t[right[j]]; w->ky[k++] = x[right[j]]; }
    return k;
}

static int64_t raw_knots(const hht_scratch *w, const double *t, const double *x, const int64_t *idx, int64_t count) {
    for (int64_t j = 0; j < count; j++) { w->kx[j] = t[idx[j]]; w->ky[j] = x[idx[j]]; }
    return count;
}

static void fill(double *out, int64_t n, double value) {
    for (int64_t j = 0; j < n; j++) out[j] = value;
}

int hht_envelope(const hht_scratch *w, const double *t, const double *x, int64_t n, const int64_t *idx,
                 int64_t count, const hht_options *opts, double *out) {
    int64_t knots;
    if (opts->boundary == HHT_BOUNDARY_MIRROR) {
        knots = mirrored_knots(w, t, x, n, idx, count);
    } else {
        knots = raw_knots(w, t, x, idx, count);
        if (knots < 2) { /* nothing to interpolate: hold the single value */
            fill(out, n, knots == 1 ? w->ky[0] : 0.0);
            return HHT_OK;
        }
    }
    if (opts->interpolation == HHT_INTERP_LINEAR) return hht_linear(w->kx, w->ky, knots, t, n, out);
    return hht_cubic(w->kx, w->ky, knots, t, n, out, w->h, w->m, w->cp, w->dp);
}

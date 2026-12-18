/* The envelope of one family of extrema: knots (with the mirror extension), then the chosen interpolation. */
#include "internal.h"

#define MIRRORED 2 /* extrema mirrored about each end */

/* The first MIRRORED extrema (as indices into t) that lie after the first sample time, nearest first. */
static int64_t first_after_start(const double *t, const int64_t *idx, int64_t count, int64_t *out) {
    int64_t found = 0;
    for (int64_t j = 0; j < count && found < MIRRORED; j++)
        if (t[idx[j]] > t[0]) out[found++] = idx[j];
    return found;
}

/* The last MIRRORED extrema that lie before the last of the n sample times, nearest first. */
static int64_t last_before_end(const double *t, int64_t n, const int64_t *idx, int64_t count, int64_t *out) {
    int64_t found = 0;
    for (int64_t j = count - 1; j >= 0 && found < MIRRORED; j--)
        if (t[idx[j]] < t[n - 1]) out[found++] = idx[j];
    return found;
}

static void put_knot(const hht_scratch *w, int64_t k, double position, double value) {
    w->kx[k] = position;
    w->ky[k] = value;
}

/* The knots of the extrema idx[0..count) with the nearest ones mirrored about both ends; returns their number. */
static int64_t mirrored_knots(const hht_scratch *w, const double *t, const double *x, int64_t n, const int64_t *idx,
                              int64_t count) {
    int64_t left[MIRRORED], right[MIRRORED], k = 0;
    int64_t n_left = first_after_start(t, idx, count, left);
    int64_t n_right = last_before_end(t, n, idx, count, right);
    for (int64_t j = n_left - 1; j >= 0; j--, k++) put_knot(w, k, 2.0 * t[0] - t[left[j]], x[left[j]]);
    for (int64_t j = 0; j < count; j++, k++) put_knot(w, k, t[idx[j]], x[idx[j]]);
    for (int64_t j = 0; j < n_right; j++, k++) put_knot(w, k, 2.0 * t[n - 1] - t[right[j]], x[right[j]]);
    return k;
}

static int64_t raw_knots(const hht_scratch *w, const double *t, const double *x, const int64_t *idx, int64_t count) {
    for (int64_t j = 0; j < count; j++) put_knot(w, j, t[idx[j]], x[idx[j]]);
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

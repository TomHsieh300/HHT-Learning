/* Sifting: one IMF out of a signal, with the SD or the Rilling stopping rule (_sift of decomposition.py). */
#include <math.h>
#include <string.h>

#include "internal.h"

double hht_sum_squares(const double *a, int64_t n) {
    double s = 0.0;
    for (int64_t i = 0; i < n; i++) s += a[i] * a[i];
    return s;
}

/* Huang's SD test: the mean envelope carries a negligible share of the energy of h. */
static int sd_converged(const double *h, const double *mean, int64_t n, double threshold) {
    double energy = hht_sum_squares(h, n);
    double sd = energy > 0.0 ? hht_sum_squares(mean, n) / energy : 0.0;
    return sd < threshold;
}

/* Sign changes between successive nonzero samples (_zero_crossings of decomposition.py). */
static int64_t zero_crossings(const double *h, int64_t n) {
    int64_t count = 0;
    int last = 0;
    for (int64_t j = 0; j < n; j++) {
        int sign = (h[j] > 0.0) - (h[j] < 0.0);
        if (sign == 0) continue;
        count += last != 0 && sign != last;
        last = sign;
    }
    return count;
}

/* Rilling-Flandrin test, sigma = |mean| / amplitude; sigma is infinite where the envelopes touch or cross. */
static int rilling_converged(const double *h, const hht_scratch *w, int64_t n, int64_t n_extrema,
                             const hht_options *opts) {
    int64_t gap = n_extrema - zero_crossings(h, n), below_theta1 = 0;
    if (gap > 1 || gap < -1) return 0;
    for (int64_t j = 0; j < n; j++) {
        double amplitude = 0.5 * (w->upper[j] - w->lower[j]);
        double sigma = amplitude > 0.0 ? fabs(w->mean[j]) / amplitude : INFINITY;
        if (!(sigma < opts->theta2)) return 0;
        below_theta1 += sigma < opts->theta1;
    }
    return (double)below_theta1 / (double)n >= 1.0 - opts->alpha;
}

static void mean_of_envelopes(const hht_scratch *w, int64_t n) {
    for (int64_t j = 0; j < n; j++) w->mean[j] = 0.5 * (w->upper[j] + w->lower[j]);
}

static int has_converged(const double *h, const hht_scratch *w, int64_t n, int64_t n_extrema, const hht_options *opts) {
    if (opts->stopping == HHT_STOP_RILLING) return rilling_converged(h, w, n, n_extrema, opts);
    return sd_converged(h, w->mean, n, opts->sd_threshold);
}

int hht_sift(const hht_scratch *w, const double *t, const double *x, int64_t n, const hht_options *opts, double *h,
             int64_t *done) {
    int64_t counts[2];
    *done = 0;
    memcpy(h, x, (size_t)n * sizeof(double));
    for (int32_t it = 0; it < opts->max_sifts; it++) {
        hht_find_extrema(h, n, w->maxima, w->minima, counts);
        if (counts[0] + counts[1] < MIN_EXTREMA) break;
        int status = hht_envelope(w, t, h, n, w->maxima, counts[0], opts, w->upper);
        if (status == HHT_OK) status = hht_envelope(w, t, h, n, w->minima, counts[1], opts, w->lower);
        if (status != HHT_OK) return status;
        mean_of_envelopes(w, n);
        int converged = has_converged(h, w, n, counts[0] + counts[1], opts);
        for (int64_t j = 0; j < n; j++) h[j] -= w->mean[j];
        (*done)++;
        if (converged) break;
    }
    return HHT_OK;
}

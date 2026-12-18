/* The phase of an analytic signal, and the frequency read from it; the same arithmetic as numpy.unwrap, numpy.gradient and numpy.median. */
#include <math.h>

#include "internal.h"

#define PI 3.14159265358979323846264338327950288
#define TWO_PI 6.28318530717958647692528676655900577

/* numpy.mod for a positive divisor: the result lies in [0, period). */
static double floor_mod(double a, double period) {
    double m = fmod(a, period);
    return m < 0.0 ? m + period : m;
}

/* The jump to add to the phase after a step of dd, so that no step is larger than pi (numpy.unwrap, period 2 pi). */
static double unwrap_correction(double dd) {
    if (fabs(dd) < PI) return 0.0;
    double wrapped = floor_mod(dd + PI, TWO_PI) - PI;
    if (wrapped == -PI && dd > 0.0) wrapped = PI;
    return wrapped - dd;
}

void hht_unwrapped_phase(const hht_cplx *z, int64_t n, double *phase) {
    double previous = atan2(z[0].im, z[0].re), shift = 0.0;
    phase[0] = previous;
    for (int64_t j = 1; j < n; j++) {
        double raw = atan2(z[j].im, z[j].re);
        shift += unwrap_correction(raw - previous);
        phase[j] = raw + shift;
        previous = raw;
    }
}

/* Central differences, one-sided at the two ends (numpy.gradient with unit spacing), then / dt / 2 pi. */
void hht_frequency(const double *phase, int64_t n, double inv_dt, double *freq) {
    freq[0] = phase[1] - phase[0];
    for (int64_t j = 1; j + 1 < n; j++) freq[j] = (phase[j + 1] - phase[j - 1]) / 2.0;
    freq[n - 1] = phase[n - 1] - phase[n - 2];
    for (int64_t j = 0; j < n; j++) freq[j] = freq[j] * inv_dt / TWO_PI;
}

void hht_phase_rate(const double *phase, int64_t n, double dt, int64_t lag, double *freq) {
    int64_t half = lag / 2;
    for (int64_t j = 0; j < n; j++) {
        int64_t lo = j - half < 0 ? 0 : j - half, hi = j + half > n - 1 ? n - 1 : j + half;
        freq[j] = (phase[hi] - phase[lo]) / ((double)(hi - lo) * dt) / TWO_PI;
    }
}

/* Moves the k-th smallest of a[0..n) to a[k], smaller or equal values before it, larger or equal after (Wirth). */
static void select_kth(double *a, int64_t n, int64_t k) {
    int64_t lo = 0, hi = n - 1;
    while (lo < hi) {
        double pivot = a[k];
        int64_t i = lo, j = hi;
        do {
            while (a[i] < pivot) i++;
            while (pivot < a[j]) j--;
            if (i <= j) {
                double swap = a[i];
                a[i++] = a[j];
                a[j--] = swap;
            }
        } while (i <= j);
        if (j < k) lo = i;
        if (k < i) hi = j;
    }
}

double hht_median(double *a, int64_t n) {
    int64_t upper = n / 2;
    select_kth(a, n, upper);
    if (n % 2 == 1) return a[upper];
    double lower = a[0];
    for (int64_t j = 1; j < upper; j++) lower = a[j] > lower ? a[j] : lower;
    return (lower + a[upper]) / 2.0;
}

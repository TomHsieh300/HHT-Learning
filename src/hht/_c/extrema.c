/* Local extrema of a sampled signal (find_extrema of decomposition.py). */
#include "internal.h"

static int sign_of(double d, int previous) {
    if (d > 0.0) return 1;
    if (d < 0.0) return -1;
    return previous; /* a flat step keeps the slope it was entered with */
}

int hht_find_extrema(const double *x, int64_t n, int64_t *mx, int64_t *mn, int64_t *counts) {
    int64_t nmax = 0, nmin = 0;
    int slope_in = 0, previous = 0;
    for (int64_t j = 0; j + 1 < n; j++) {
        int slope = sign_of(x[j + 1] - x[j], previous);
        if (j >= 1 && slope_in > 0 && slope < 0) mx[nmax++] = j;
        else if (j >= 1 && slope_in < 0 && slope > 0) mn[nmin++] = j;
        slope_in = previous = slope;
    }
    counts[0] = nmax;
    counts[1] = nmin;
    return HHT_OK;
}

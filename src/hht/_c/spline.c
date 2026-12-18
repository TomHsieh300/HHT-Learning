/* Interpolation of knots: the natural cubic spline of spline.py, and linear interpolation (np.interp). */
#include <stdlib.h>

#include "internal.h"

static int check_knots(const double *xk, int64_t nk, double *h) {
    if (nk < 2) return HHT_E_FEW_KNOTS;
    for (int64_t i = 0; i + 1 < nk; i++) {
        h[i] = xk[i + 1] - xk[i];
        if (!(h[i] > 0.0)) return HHT_E_KNOT_ORDER;
    }
    return HHT_OK;
}

/* Second derivatives m[0..nk) of the natural spline; the two ends are zero. Thomas algorithm on the interior. */
static void second_derivatives(const double *yk, int64_t nk, const double *h, double *m, double *cp, double *dp) {
    int64_t interior = nk - 2;
    m[0] = m[nk - 1] = 0.0;
    for (int64_t r = 0; r < interior; r++) {
        double a = h[r], b = 2.0 * (h[r] + h[r + 1]), c = h[r + 1];
        double d = 6.0 * ((yk[r + 2] - yk[r + 1]) / h[r + 1] - (yk[r + 1] - yk[r]) / h[r]);
        double denominator = r == 0 ? b : b - a * cp[r - 1];
        cp[r] = c / denominator;
        dp[r] = r == 0 ? d / denominator : (d - a * dp[r - 1]) / denominator;
    }
    if (interior < 1) return;
    m[interior] = dp[interior - 1];
    for (int64_t r = interior - 2; r >= 0; r--) m[r + 1] = dp[r] - cp[r] * m[r + 2];
}

/* The interval i with xk[i] <= q < xk[i+1], clipped to [0, nk-2]; `hint` is the interval of the previous query. */
static int64_t locate(const double *xk, int64_t nk, double q, int64_t hint) {
    if (q < xk[hint]) { /* backwards: binary search below the hint */
        int64_t lo = 0, hi = hint;
        while (lo < hi) {
            int64_t mid = lo + (hi - lo + 1) / 2;
            if (xk[mid] <= q) lo = mid; else hi = mid - 1;
        }
        return lo;
    }
    while (hint < nk - 2 && xk[hint + 1] <= q) hint++;
    return hint;
}

int hht_cubic(const double *xk, const double *yk, int64_t nk, const double *xq, int64_t nq, double *out,
              double *h, double *m, double *cp, double *dp) {
    int status = check_knots(xk, nk, h);
    if (status != HHT_OK) return status;
    second_derivatives(yk, nk, h, m, cp, dp);
    int64_t i = 0;
    for (int64_t j = 0; j < nq; j++) {
        double q = xq[j];
        i = locate(xk, nk, q, i);
        double width = h[i], a = (xk[i + 1] - q) / width, b = (q - xk[i]) / width;
        out[j] = a * yk[i] + b * yk[i + 1] + ((a * a * a - a) * m[i] + (b * b * b - b) * m[i + 1]) * (width * width) / 6.0;
    }
    return HHT_OK;
}

int hht_linear(const double *xk, const double *yk, int64_t nk, const double *xq, int64_t nq, double *out) {
    if (nk < 1) return HHT_E_FEW_KNOTS;
    int64_t i = 0;
    for (int64_t j = 0; j < nq; j++) {
        double q = xq[j];
        if (q <= xk[0]) { out[j] = yk[0]; continue; }
        if (q >= xk[nk - 1]) { out[j] = yk[nk - 1]; continue; }
        i = locate(xk, nk, q, i);
        out[j] = yk[i] + (yk[i + 1] - yk[i]) / (xk[i + 1] - xk[i]) * (q - xk[i]);
    }
    return HHT_OK;
}

int hht_spline(const double *xk, const double *yk, int64_t nk, const double *xq, int64_t nq, double *out,
               double *scratch) {
    if (nk < 2) return HHT_E_FEW_KNOTS;
    return hht_cubic(xk, yk, nk, xq, nq, out, scratch, scratch + nk, scratch + 2 * nk, scratch + 3 * nk);
}

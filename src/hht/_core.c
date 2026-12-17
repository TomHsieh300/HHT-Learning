/*
 * Optional compiled core of the hht package: the EMD sift loop and the CEEMD of one window.
 *
 * It is a transcription of src/hht/decomposition.py and src/hht/spline.py for the default options
 * (stopping="sd", boundary="mirror", interpolation="cubic"), with the same decisions in the same order:
 * extrema (a plateau is one extremum at its last sample), two mirrored extrema at each end, natural cubic
 * spline, the SD test on the mean envelope, the exhaustion and no-progress guards of emd().
 * The Python code stays the reference; this file only has to agree with it to rounding.
 *
 * No threads and no global state: every call allocates its own workspace, so the caller may run any number
 * of calls at once (hht/_core.py does it from Python threads, ctypes releases the GIL).
 * Build without fast-math and without floating-point contraction, or the agreement is lost.
 */
#include <math.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#define HHT_EXPORT __declspec(dllexport)
#else
#define HHT_EXPORT __attribute__((visibility("default")))
#endif

typedef struct {
    int n;
    int *mx, *mn;                                  /* extrema indices */
    double *kx, *ky, *h, *m, *cp, *dp;             /* spline knots, spacings, second derivatives, Thomas scratch */
    double *up, *lo, *mean, *hc;                   /* envelopes, their mean, the sifted signal */
} Work;

static void work_free(Work *w) {
    if (!w) return;
    free(w->mx); free(w->mn); free(w->kx); free(w->ky); free(w->h); free(w->m);
    free(w->cp); free(w->dp); free(w->up); free(w->lo); free(w->mean); free(w->hc);
    free(w);
}

static Work *work_new(int n) {
    Work *w = calloc(1, sizeof(Work));
    if (!w) return NULL;
    size_t k = (size_t)n + 8;
    w->n = n;
    w->mx = malloc(k * sizeof(int));
    w->mn = malloc(k * sizeof(int));
    double **p[] = {&w->kx, &w->ky, &w->h, &w->m, &w->cp, &w->dp, &w->up, &w->lo, &w->mean, &w->hc};
    for (int i = 0; i < 10; i++) *p[i] = malloc(k * sizeof(double));
    for (int i = 0; i < 10; i++)
        if (!*p[i]) { work_free(w); return NULL; }
    if (!w->mx || !w->mn) { work_free(w); return NULL; }
    return w;
}

/* Interior strict extrema; a run of equal samples inherits the slope it was entered with. */
static void find_extrema(const double *x, int n, int *mx, int *nmx, int *mn, int *nmn) {
    int prev = 0, s_in = 0;
    *nmx = *nmn = 0;
    for (int j = 0; j + 1 < n; j++) {
        double d = x[j + 1] - x[j];
        int s = d > 0.0 ? 1 : (d < 0.0 ? -1 : prev);
        if (j >= 1) {
            if (s_in > 0 && s < 0) mx[(*nmx)++] = j;
            else if (s_in < 0 && s > 0) mn[(*nmn)++] = j;
        }
        s_in = prev = s;
    }
}

/* Envelope through the extrema idx[0..K), mirrored about both ends, as a natural cubic spline. */
static void envelope(Work *w, const double *t, const double *x, const int *idx, int K, double *out) {
    int n = w->n, L = K < 2 ? K : 2, N = 0;
    double *kx = w->kx, *ky = w->ky, *h = w->h, *m = w->m, *cp = w->cp, *dp = w->dp;

    for (int j = L - 1; j >= 0; j--) { kx[N] = 2.0 * t[0] - t[idx[j]]; ky[N++] = x[idx[j]]; }
    for (int j = 0; j < K; j++) { kx[N] = t[idx[j]]; ky[N++] = x[idx[j]]; }
    for (int j = K - 1; j >= K - L; j--) { kx[N] = 2.0 * t[n - 1] - t[idx[j]]; ky[N++] = x[idx[j]]; }

    for (int i = 0; i + 1 < N; i++) h[i] = kx[i + 1] - kx[i];
    m[0] = m[N - 1] = 0.0;
    int M = N - 2; /* unknown second derivatives m[1..N-2] */
    if (M >= 1) {
        for (int r = 0; r < M; r++) {
            double a = h[r], b = 2.0 * (h[r] + h[r + 1]), c = h[r + 1];
            double d = 6.0 * ((ky[r + 2] - ky[r + 1]) / h[r + 1] - (ky[r + 1] - ky[r]) / h[r]);
            if (r == 0) { cp[0] = c / b; dp[0] = d / b; }
            else { double den = b - a * cp[r - 1]; cp[r] = c / den; dp[r] = (d - a * dp[r - 1]) / den; }
        }
        m[M] = dp[M - 1];
        for (int r = M - 2; r >= 0; r--) m[r + 1] = dp[r] - cp[r] * m[r + 2];
    }

    int i = 0;
    for (int j = 0; j < n; j++) {
        double q = t[j];
        while (i < N - 2 && kx[i + 1] <= q) i++;
        double hh = h[i], a = (kx[i + 1] - q) / hh, b = (q - kx[i]) / hh;
        out[j] = a * ky[i] + b * ky[i + 1] + ((a * a * a - a) * m[i] + (b * b * b - b) * m[i + 1]) * (hh * hh) / 6.0;
    }
}

static double sumsq(const double *a, int n) {
    double s = 0.0;
    for (int i = 0; i < n; i++) s += a[i] * a[i];
    return s;
}

/* One IMF of x into h (n values), by sifting until the SD test or max_sifts. */
static void sift(Work *w, const double *t, const double *x, double sd, int max_sifts, double *h) {
    int n = w->n, nmx, nmn;
    memcpy(h, x, (size_t)n * sizeof(double));
    for (int it = 0; it < max_sifts; it++) {
        find_extrema(h, n, w->mx, &nmx, w->mn, &nmn);
        if (nmx + nmn < 3) break;
        envelope(w, t, h, w->mx, nmx, w->up);
        envelope(w, t, h, w->mn, nmn, w->lo);
        double e = 0.0, me = 0.0;
        for (int j = 0; j < n; j++) {
            double mean = 0.5 * (w->up[j] + w->lo[j]);
            w->mean[j] = mean;
            e += h[j] * h[j];
            me += mean * mean;
        }
        int converged = (e > 0.0 ? me / e : 0.0) < sd;
        for (int j = 0; j < n; j++) h[j] -= w->mean[j];
        if (converged) break;
    }
}

/* emd() of decomposition.py: up to max_imfs IMFs into imfs (max_imfs * n), the residue into res; returns the count. */
static int emd_run(Work *w, const double *t, const double *x, int max_imfs, double sd, int max_sifts,
                   double *imfs, double *res) {
    int n = w->n, k = 0, a, b;
    double total = sumsq(x, n);
    memcpy(res, x, (size_t)n * sizeof(double));
    while (k < max_imfs) {
        find_extrema(res, n, w->mx, &a, w->mn, &b);
        if (a + b < 3 || sumsq(res, n) <= 1e-24 * total) break;
        double *imf = imfs + (size_t)k * n;
        sift(w, t, res, sd, max_sifts, imf);
        if (sumsq(imf, n) <= 1e-20 * sumsq(res, n)) break;
        for (int j = 0; j < n; j++) res[j] -= imf[j];
        k++;
    }
    return k;
}

/* Plain EMD for tests and for callers that only want the decomposition. Returns the number of IMFs, or -1. */
HHT_EXPORT int hht_emd(const double *x, const double *t, int n, int max_imfs, double sd, int max_sifts,
                       double *imfs, double *res) {
    Work *w = work_new(n);
    if (!w) return -1;
    int k = emd_run(w, t, x, max_imfs, sd, max_sifts, imfs, res);
    work_free(w);
    return k;
}

/*
 * `count` CEEMDs of x, one after the other. noise holds count * pairs rows of n scaled draws w; every draw is used as
 * x + w and x - w, in this order, and the IMFs are summed in this order and divided by 2 * pairs (as eemd() does,
 * padding with zeros the decompositions that gave fewer than k_max IMFs). With post != 0 the averages are then
 * post-processed (docs/_realtime.py: postprocess): out gets k_max + 1 rows per CEEMD, otherwise k_max rows.
 */
HHT_EXPORT int hht_ceemd(const double *x, const double *t, int n, const double *noise, int count, int pairs, int k_max,
                         int post, double sd, int max_sifts, double *out) {
    Work *w = work_new(n);
    size_t N = (size_t)n;
    double *y = malloc(N * sizeof(double)), *imfs = malloc((size_t)k_max * N * sizeof(double));
    double *res = malloc(N * sizeof(double)), *first = malloc(N * sizeof(double));
    double *comp = malloc(N * sizeof(double)), *carry = malloc(N * sizeof(double));
    int rc = -1;
    if (!w || !y || !imfs || !res || !first || !comp || !carry) goto done;

    int rows = post ? k_max + 1 : k_max;
    for (int r = 0; r < count; r++) {
        double *avg = out + (size_t)r * rows * N;
        memset(avg, 0, (size_t)k_max * N * sizeof(double));
        for (int p = 0; p < pairs; p++) {
            const double *wn = noise + ((size_t)r * pairs + p) * N;
            for (int s = 0; s < 2; s++) {
                for (int j = 0; j < n; j++) y[j] = s == 0 ? x[j] + wn[j] : x[j] - wn[j];
                int k = emd_run(w, t, y, k_max, sd, max_sifts, imfs, res);
                for (int i = 0; i < k; i++)
                    for (int j = 0; j < n; j++) avg[(size_t)i * N + j] += imfs[(size_t)i * N + j];
            }
        }
        double trials = 2.0 * pairs;
        for (size_t i = 0; i < (size_t)k_max * N; i++) avg[i] /= trials;
        if (!post) continue;

        memset(carry, 0, N * sizeof(double));
        for (int i = 0; i < k_max; i++) {
            for (int j = 0; j < n; j++) comp[j] = avg[(size_t)i * N + j] + carry[j];
            int k = emd_run(w, t, comp, 1, sd, max_sifts, first, res); /* only the first IMF is used */
            if (k == 0) memset(first, 0, N * sizeof(double));
            memcpy(avg + (size_t)i * N, first, N * sizeof(double));
            for (int j = 0; j < n; j++) carry[j] = comp[j] - first[j];
        }
        memcpy(avg + (size_t)k_max * N, carry, N * sizeof(double));
    }
    rc = 0;
done:
    free(y); free(imfs); free(res); free(first); free(comp); free(carry);
    work_free(w);
    return rc;
}

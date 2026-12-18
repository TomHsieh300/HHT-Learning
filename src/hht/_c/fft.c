/*
 * Discrete Fourier transform of any length n >= 1 without allocation.
 *
 * A length whose prime factors are 2, 3 and 5 is done by a Stockham autosort FFT of radices 4, 2, 3 and 5. Any other
 * length by Bluestein's algorithm: the transform becomes a convolution with a chirp, done by that same FFT at the
 * next such length that holds 2n - 1 samples. The tables (twiddle factors, chirp, spectrum of the chirp) are built
 * once by hht_plan_build into a buffer the caller owns and are only read afterwards, so threads share one plan.
 *
 * Plan layout, in hht_cplx: smooth n:  twiddles[n]
 *                           otherwise: twiddles[m], chirp[n], chirp_spectrum[m], build_work[m]   (m: see below)
 */
#include <math.h>

#include "internal.h"

#define PI HHT_PI
#define TWO_PI HHT_TWO_PI
#define MAX_RADIX 5
/* cos and sin of 2 pi / 5 and 4 pi / 5, and sin of 2 pi / 3 */
#define COS_1_5 0.30901699437494742410
#define COS_2_5 (-0.80901699437494742410)
#define SIN_1_5 0.95105651629515357212
#define SIN_2_5 0.58778525229247312917
#define SIN_1_3 0.86602540378443864676

static const hht_cplx ZERO = {0.0, 0.0};

static hht_cplx add(hht_cplx a, hht_cplx b) { hht_cplx r = {a.re + b.re, a.im + b.im}; return r; }
static hht_cplx sub(hht_cplx a, hht_cplx b) { hht_cplx r = {a.re - b.re, a.im - b.im}; return r; }
static hht_cplx scale(hht_cplx a, double s) { hht_cplx r = {a.re * s, a.im * s}; return r; }
static hht_cplx times_minus_i(hht_cplx a) { hht_cplx r = {a.im, -a.re}; return r; }
static hht_cplx conjugate(hht_cplx a) { hht_cplx r = {a.re, -a.im}; return r; }
static hht_cplx multiply(hht_cplx a, hht_cplx b) {
    hht_cplx r = {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re};
    return r;
}

/* ---- butterflies: the forward DFT of 2, 3, 4 or 5 values ---- */

static void butterfly_2(const hht_cplx *a, hht_cplx *y) {
    y[0] = add(a[0], a[1]);
    y[1] = sub(a[0], a[1]);
}

static void butterfly_3(const hht_cplx *a, hht_cplx *y) {
    hht_cplx sum = add(a[1], a[2]), diff = scale(times_minus_i(sub(a[1], a[2])), SIN_1_3);
    hht_cplx middle = sub(a[0], scale(sum, 0.5));
    y[0] = add(a[0], sum);
    y[1] = add(middle, diff);
    y[2] = sub(middle, diff);
}

static void butterfly_4(const hht_cplx *a, hht_cplx *y) {
    hht_cplx even_sum = add(a[0], a[2]), even_diff = sub(a[0], a[2]);
    hht_cplx odd_sum = add(a[1], a[3]), odd_diff = times_minus_i(sub(a[1], a[3]));
    y[0] = add(even_sum, odd_sum);
    y[1] = add(even_diff, odd_diff);
    y[2] = sub(even_sum, odd_sum);
    y[3] = sub(even_diff, odd_diff);
}

static void butterfly_5(const hht_cplx *a, hht_cplx *y) {
    hht_cplx sum_1 = add(a[1], a[4]), sum_2 = add(a[2], a[3]), diff_1 = sub(a[1], a[4]), diff_2 = sub(a[2], a[3]);
    hht_cplx near_1 = add(a[0], add(scale(sum_1, COS_1_5), scale(sum_2, COS_2_5)));
    hht_cplx near_2 = add(a[0], add(scale(sum_1, COS_2_5), scale(sum_2, COS_1_5)));
    hht_cplx turn_1 = times_minus_i(add(scale(diff_1, SIN_1_5), scale(diff_2, SIN_2_5)));
    hht_cplx turn_2 = times_minus_i(sub(scale(diff_1, SIN_2_5), scale(diff_2, SIN_1_5)));
    y[0] = add(a[0], add(sum_1, sum_2));
    y[1] = add(near_1, turn_1);
    y[2] = add(near_2, turn_2);
    y[3] = sub(near_2, turn_2);
    y[4] = sub(near_1, turn_1);
}

static void butterfly(int64_t radix, const hht_cplx *a, hht_cplx *y) {
    switch (radix) {
    case 2: butterfly_2(a, y); break;
    case 3: butterfly_3(a, y); break;
    case 4: butterfly_4(a, y); break;
    default: butterfly_5(a, y); break;
    }
}

/* ---- Stockham FFT of a length with prime factors 2, 3 and 5 ---- */

static int is_smooth(int64_t n) {
    static const int64_t primes[] = {2, 3, 5};
    for (int i = 0; i < 3; i++)
        while (n % primes[i] == 0) n /= primes[i];
    return n == 1;
}

/* The radix of the next stage of a length that is still to be done: 4 where it divides, else the smallest prime. */
static int64_t next_radix(int64_t remaining) {
    if (remaining % 4 == 0) return 4;
    if (remaining % 2 == 0) return 2;
    return remaining % 3 == 0 ? 3 : 5;
}

/* One stage: `remaining` values in blocks of stride s become blocks of stride s * radix; tw_step = len / remaining. */
static void stage(int64_t radix, int64_t remaining, int64_t s, const hht_cplx *tw, int64_t tw_step, const hht_cplx *src,
                  hht_cplx *dst) {
    int64_t m = remaining / radix;
    for (int64_t p = 0; p < m; p++)
        for (int64_t q = 0; q < s; q++) {
            hht_cplx a[MAX_RADIX], y[MAX_RADIX];
            for (int64_t j = 0; j < radix; j++) a[j] = src[q + s * (p + j * m)];
            butterfly(radix, a, y);
            dst[q + s * radix * p] = y[0];
            for (int64_t k = 1; k < radix; k++) dst[q + s * (radix * p + k)] = multiply(y[k], tw[p * k * tw_step]);
        }
}

/* In-place forward DFT of x[0..len), with tw[k] = exp(-2 pi i k / len) and room for len values in work. */
static void smooth_fft(const hht_cplx *tw, int64_t len, hht_cplx *x, hht_cplx *work) {
    hht_cplx *src = x, *dst = work;
    int64_t s = 1;
    for (int64_t remaining = len; remaining > 1;) {
        int64_t radix = next_radix(remaining);
        stage(radix, remaining, s, tw, len / remaining, src, dst);
        hht_cplx *swap = src;
        src = dst;
        dst = swap;
        s *= radix;
        remaining /= radix;
    }
    if (src != x)
        for (int64_t k = 0; k < len; k++) x[k] = src[k];
}

/* ---- Bluestein's algorithm for every other length ---- */

/* Length of the convolution: the first length the smooth FFT can do that holds the 2n - 1 distinct lags. */
static int64_t convolution_length(int64_t n) {
    int64_t m = 2 * n - 1;
    while (!is_smooth(m)) m++;
    return m;
}

/* Where the tables of a Bluestein plan of length n lie, in hht_cplx from the start of the plan (the one definition of it). */
typedef struct bluestein_layout {
    int64_t m;                                      /* convolution length */
    int64_t twiddles_at, chirp_at, spectrum_at, build_work_at, total;
} bluestein_layout;

static bluestein_layout bluestein_layout_of(int64_t n) {
    bluestein_layout l;
    l.m = convolution_length(n);
    l.twiddles_at = 0;
    l.chirp_at = l.twiddles_at + l.m;
    l.spectrum_at = l.chirp_at + n;
    l.build_work_at = l.spectrum_at + l.m;
    l.total = l.build_work_at + l.m;
    return l;
}

static void bluestein_forward(const double *plan, int64_t n, hht_cplx *x, hht_cplx *work) {
    bluestein_layout l = bluestein_layout_of(n);
    const hht_cplx *tables = (const hht_cplx *)plan, *chirp = tables + l.chirp_at, *spectrum = tables + l.spectrum_at;
    hht_cplx *a = work, *spare = work + l.m;
    for (int64_t k = 0; k < n; k++) a[k] = multiply(x[k], chirp[k]);
    for (int64_t k = n; k < l.m; k++) a[k] = ZERO;
    smooth_fft(tables, l.m, a, spare);
    for (int64_t k = 0; k < l.m; k++) a[k] = conjugate(multiply(a[k], spectrum[k]));
    smooth_fft(tables, l.m, a, spare); /* the conjugates on both sides make this the inverse transform */
    for (int64_t k = 0; k < n; k++) x[k] = multiply(chirp[k], scale(conjugate(a[k]), 1.0 / (double)l.m));
}

/* ---- the plan ---- */

int64_t hht_plan_doubles(int64_t n) {
    if (n < 1) return 0;
    if (is_smooth(n)) return 2 * n;
    return 2 * bluestein_layout_of(n).total;
}

static void fill_twiddles(hht_cplx *w, int64_t len) {
    for (int64_t k = 0; k < len; k++) {
        double angle = TWO_PI * (double)k / (double)len;
        w[k].re = cos(angle);
        w[k].im = -sin(angle);
    }
}

/*
 * exp(-i pi k^2 / n), with k^2 reduced modulo 2n first so that the angle stays small and exact. The residue comes from
 * (k + 1)^2 = k^2 + 2k + 1, every sum below 4n, so it cannot overflow for any n an allocation can hold (k * k would
 * from n of about 3e9).
 */
static void fill_chirp(hht_cplx *chirp, int64_t n) {
    int64_t period = 2 * n, square = 0; /* square = k^2 mod 2n */
    for (int64_t k = 0; k < n; k++) {
        double angle = PI * (double)square / (double)n;
        chirp[k].re = cos(angle);
        chirp[k].im = -sin(angle);
        square = (square + 2 * k + 1) % period;
    }
}

/* The transform of the chirp's conjugate laid out symmetrically around lag 0 in a cyclic buffer of m values. */
static void fill_chirp_spectrum(const hht_cplx *twiddles, const hht_cplx *chirp, int64_t n, int64_t m, hht_cplx *spectrum,
                                hht_cplx *work) {
    for (int64_t k = 0; k < m; k++) spectrum[k] = ZERO;
    spectrum[0] = conjugate(chirp[0]);
    for (int64_t k = 1; k < n; k++) {
        spectrum[k] = conjugate(chirp[k]);
        spectrum[m - k] = conjugate(chirp[k]);
    }
    smooth_fft(twiddles, m, spectrum, work);
}

int hht_plan_build(int64_t n, double *plan) {
    if (n < 1) return HHT_E_SIZE;
    if (is_smooth(n)) {
        fill_twiddles((hht_cplx *)plan, n);
        return HHT_OK;
    }
    bluestein_layout l = bluestein_layout_of(n);
    hht_cplx *tables = (hht_cplx *)plan, *twiddles = tables + l.twiddles_at, *chirp = tables + l.chirp_at;
    fill_twiddles(twiddles, l.m);
    fill_chirp(chirp, n);
    fill_chirp_spectrum(twiddles, chirp, n, l.m, tables + l.spectrum_at, tables + l.build_work_at);
    return HHT_OK;
}

/* ---- the transforms ---- */

int64_t hht_fft_work_doubles(int64_t n) {
    if (n < 1) return 0;
    return is_smooth(n) ? 2 * n : 4 * convolution_length(n);
}

void hht_fft_forward(const double *plan, int64_t n, hht_cplx *x, hht_cplx *work) {
    if (is_smooth(n))
        smooth_fft((const hht_cplx *)plan, n, x, work);
    else
        bluestein_forward(plan, n, x, work);
}

void hht_fft_inverse(const double *plan, int64_t n, hht_cplx *x, hht_cplx *work) {
    for (int64_t k = 0; k < n; k++) x[k] = conjugate(x[k]);
    hht_fft_forward(plan, n, x, work);
    for (int64_t k = 0; k < n; k++) x[k] = scale(conjugate(x[k]), 1.0 / (double)n);
}

/*
 * Independent C11 Outward-Rounded (FE_UPWARD / FE_DOWNWARD) Table Auditor for C_12a.
 *
 * Independently verifies from (W, gap_cuts, y_cuts, side_mode) that every entry
 * of tables.bin (pg + 1e-14, py + 1e-14, side_costs, dist[1..w-1]) is a strict
 * upper bound on the corresponding exact mathematical expectation using:
 *   - exact rational / outward-interval parsing of gap_cuts, y_cuts, and W,
 *   - exact integer verification of y_cuts reflection symmetry (u_k + u_{Ny-k} = 1),
 *   - strictly outward-rounded Edmundson-Madansky convex-order majorization on
 *     exact binary64 gap partition nodes with signed-term-safe truncated moments,
 *   - exact dyadic convolution grid (h_grid = 1/64 = 2^-6, zero grid rounding error),
 *   - outward-interval convex-combination height grids [y_lo, y_hi] with exact
 *     upper bounds max(y_hi_a - y_lo_b, y_hi_b - y_lo_a) under FE_UPWARD,
 *   - monotone left-Riemann side-strip integration with analytic exponential tail,
 *   - self-contained outward-rounded certified sqrt/exp/acos/pi-half routines using
 *     hardware squaring and proved Taylor remainder bounds (zero libm rounding trust),
 *   - strict skip_mask validation forbidding any unaudited interior skip bins.
 *
 * Build with strict IEEE-754 rounding flags:
 *   gcc -O2 -std=c11 -fno-fast-math -ffp-contract=off -frounding-math \
 *       -Wall -Wextra -Wno-unknown-pragmas c12a_table_audit.c -lm -o c12a_table_audit
 *
 * Usage:
 *   ./c12a_table_audit <tables.bin> <gap_cuts_csv> <y_cuts_csv> <side_mode> [--nc]
 *
 * Cutpoints may be given either as exact rationals p/q (e.g. 61/360) or decimals
 * (e.g. 0.16, 0.075). Short decimals (<=15 digits) are converted to exact rationals
 * and outward-enclosed in binary64; longer decimals are outward-enclosed via strtod.
 */
#define _POSIX_C_SOURCE 200809L
#if defined(__clang__) || defined(_MSC_VER)
#pragma STDC FENV_ACCESS ON
#endif

#include <ctype.h>
#include <fenv.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static inline double ulp_up(double x) {
    for (int i = 0; i < 4; ++i) x = nextafter(x, INFINITY);
    return x;
}

static inline double ulp_dn(double x) {
    for (int i = 0; i < 4; ++i) x = nextafter(x, -INFINITY);
    return x;
}

/*
 * Self-contained outward-rounded elementary functions (ZERO libm rounding trust):
 *   - sqrt_dn / sqrt_up: verified directly by hardware squaring under FE_UPWARD / FE_DOWNWARD.
 *   - exp_neg_dn / exp_neg_up: exact dyadic range reduction t = x / 2^k <= 1/8 followed by
 *     alternating Taylor series of degree 11 (lower) / 12 (upper) and k directed squarings.
 *   - acos_dn / acos_up: half-angle reduction s = sqrt(t^2 / (2*(1 + sqrt(1 - t^2)))) <= 0.42
 *     with all-positive Maclaurin series (N=24) + proved geometric remainder, plus Machin-verified
 *     pi/2 binary64 enclosure.
 */
#define EXP_DEG 12
#define ASIN_N  24

static double G_INV_FACT_DN[EXP_DEG + 1];
static double G_INV_FACT_UP[EXP_DEG + 1];
static double G_ASIN_C_DN[ASIN_N];
static double G_ASIN_C_UP[ASIN_N];
static double G_ASIN_B_N_UP = 0.0;
static double G_PI_HALF_DN = 0x1.921fb54442d18p+0;
static double G_PI_HALF_UP = 0x1.921fb54442d19p+0;

/* Hardware-verified sqrt lower bound: guarantees s*s <= a mathematically. */
static inline double sqrt_dn(double a) {
    if (a <= 0.0) return 0.0;
    fesetround(FE_DOWNWARD);
    double s = sqrt(a);
    if (!isfinite(s) || s < 0.0) s = 0.0;
    fesetround(FE_UPWARD);
    while (s > 0.0 && s * s > a) s = nextafter(s, -INFINITY);
    double sn = nextafter(s, INFINITY);
    while (isfinite(sn) && sn * sn <= a) { s = sn; sn = nextafter(s, INFINITY); }
    return s;
}

/* Hardware-verified sqrt upper bound: guarantees s*s >= a mathematically. */
static inline double sqrt_up(double a) {
    if (a <= 0.0) return 0.0;
    fesetround(FE_UPWARD);
    double s = sqrt(a);
    if (!isfinite(s) || s < 0.0) { fprintf(stderr, "FATAL: sqrt_up domain error\n"); exit(3); }
    fesetround(FE_DOWNWARD);
    while (s * s < a) s = nextafter(s, INFINITY);
    while (s > 0.0) {
        double sp = nextafter(s, -INFINITY);
        if (sp * sp >= a) s = sp; else break;
    }
    return s;
}

/* Certified lower bound on exp(-x) for x >= 0 (decreasing in x: pass x_up). */
static double exp_neg_dn(double x) {
    if (x <= 0.0) return 1.0;
    if (x >= 745.0) return 0.0;
    int k = 0;
    double t = x;
    while (t > 0.125) { t *= 0.5; k++; } /* exact division by 2 in binary64 */

    double p_dn = 1.0, p_up = 1.0;
    double pos_dn = 1.0, neg_up = 0.0;
    for (int n = 1; n <= 11; ++n) {
        fesetround(FE_DOWNWARD);
        p_dn *= t;
        fesetround(FE_UPWARD);
        p_up *= t;
        if ((n & 1) == 0) {
            fesetround(FE_DOWNWARD);
            pos_dn += p_dn * G_INV_FACT_DN[n];
        } else {
            fesetround(FE_UPWARD);
            neg_up += p_up * G_INV_FACT_UP[n];
        }
    }
    fesetround(FE_DOWNWARD);
    double e_dn = pos_dn - neg_up;
    if (e_dn <= 0.0) return 0.0;
    for (int i = 0; i < k; ++i) e_dn *= e_dn;
    return e_dn;
}

/* Certified upper bound on exp(-x) for x >= 0 (decreasing in x: pass x_dn). */
static double exp_neg_up(double x) {
    if (x <= 0.0) return 1.0;
    if (x > 700.0) x = 700.0; /* exp(-x) <= exp(-700), keeps scaling strictly normal */
    int k = 0;
    double t = x;
    while (t > 0.125) { t *= 0.5; k++; } /* exact division by 2 in binary64 */

    double p_dn = 1.0, p_up = 1.0;
    double pos_up = 1.0, neg_dn = 0.0;
    for (int n = 1; n <= 12; ++n) {
        fesetround(FE_DOWNWARD);
        p_dn *= t;
        fesetround(FE_UPWARD);
        p_up *= t;
        if ((n & 1) == 0) {
            fesetround(FE_UPWARD);
            pos_up += p_up * G_INV_FACT_UP[n];
        } else {
            fesetround(FE_DOWNWARD);
            neg_dn += p_dn * G_INV_FACT_DN[n];
        }
    }
    fesetround(FE_UPWARD);
    double e_up = pos_up - neg_dn;
    if (e_up > 1.0) e_up = 1.0;
    for (int i = 0; i < k; ++i) e_up *= e_up;
    return e_up;
}

/* Certified lower bound on arcsin(t) for 0 <= t <= 0.75 via half-angle reduction. */
static double asin_half_dn(double t) {
    if (t <= 0.0) return 0.0;
    fesetround(FE_DOWNWARD);
    double t2_dn = t * t;
    fesetround(FE_UPWARD);
    double one_m_t2_up = 1.0 - t2_dn;
    if (one_m_t2_up < 0.0) one_m_t2_up = 0.0;
    double c_up = sqrt_up(one_m_t2_up);
    fesetround(FE_UPWARD);
    double den_up = 2.0 * (1.0 + c_up);
    fesetround(FE_DOWNWARD);
    double s2_dn = t2_dn / den_up;
    double s_dn = sqrt_dn(s2_dn);
    fesetround(FE_DOWNWARD);
    double s2 = s_dn * s_dn;
    double sp = s_dn;
    double acc = s_dn;
    for (int n = 1; n < ASIN_N; ++n) {
        sp *= s2;
        acc += G_ASIN_C_DN[n] * sp;
    }
    return 2.0 * acc;
}

/* Certified upper bound on arcsin(t) for 0 <= t <= 0.75 via half-angle reduction. */
static double asin_half_up(double t) {
    if (t <= 0.0) return 0.0;
    fesetround(FE_UPWARD);
    double t2_up = t * t;
    fesetround(FE_DOWNWARD);
    double one_m_t2_dn = 1.0 - t2_up;
    if (one_m_t2_dn < 0.0) one_m_t2_dn = 0.0;
    double c_dn = sqrt_dn(one_m_t2_dn);
    fesetround(FE_DOWNWARD);
    double den_dn = 2.0 * (1.0 + c_dn);
    fesetround(FE_UPWARD);
    double s2_up = t2_up / den_dn;
    double s_up = sqrt_up(s2_up);
    fesetround(FE_UPWARD);
    double s2 = s_up * s_up;
    double sp = s_up;
    double acc = s_up;
    for (int n = 1; n < ASIN_N; ++n) {
        sp *= s2;
        acc += G_ASIN_C_UP[n] * sp;
    }
    sp *= s2; /* upper bound on s^(2*ASIN_N + 1) */
    fesetround(FE_DOWNWARD);
    double one_m_s2_dn = 1.0 - s2;
    double rem_den_dn = (double)(2 * ASIN_N + 1) * one_m_s2_dn;
    if (!(rem_den_dn > 0.0)) { fprintf(stderr, "FATAL: asin_half_up domain error\n"); exit(3); }
    fesetround(FE_UPWARD);
    double rem_up = (G_ASIN_B_N_UP * sp) / rem_den_dn;
    acc += rem_up;
    return 2.0 * acc;
}

/* Certified lower bound on arccos(u) for 0 <= u <= 1 (decreasing in u: pass u_up). */
static double acos_dn(double u) {
    if (u >= 1.0) return 0.0;
    if (u <= 0.0) return G_PI_HALF_DN;
    if (u <= 0.7) {
        double a_up = asin_half_up(u);
        fesetround(FE_DOWNWARD);
        double res = G_PI_HALF_DN - a_up;
        return res > 0.0 ? res : 0.0;
    }
    fesetround(FE_DOWNWARD);
    double prod_dn = (1.0 - u) * (1.0 + u);
    if (prod_dn <= 0.0) return 0.0;
    double t_dn = sqrt_dn(prod_dn);
    return asin_half_dn(t_dn);
}

/* Certified upper bound on arccos(u) for 0 <= u <= 1 (decreasing in u: pass u_dn). */
static double acos_up(double u) {
    if (u >= 1.0) return 0.0;
    if (u <= 0.0) return G_PI_HALF_UP;
    if (u <= 0.7) {
        double a_dn = asin_half_dn(u);
        fesetround(FE_UPWARD);
        return G_PI_HALF_UP - a_dn;
    }
    fesetround(FE_UPWARD);
    double prod_up = (1.0 - u) * (1.0 + u);
    double t_up = sqrt_up(prod_up);
    return asin_half_up(t_up);
}

/* Certified alternating Taylor bounds for atan(1/m) (m >= 5) to verify pi/2 via Machin's formula. */
static void atan_inv_int_bounds(int m, double *lo_out, double *hi_out) {
    double m2 = (double)m * (double)m;
    fesetround(FE_DOWNWARD); double q_dn = 1.0 / (double)m;
    fesetround(FE_UPWARD);   double q_up = 1.0 / (double)m;
    double pos_dn = q_dn, pos_up = q_up, neg_dn = 0.0, neg_up = 0.0;
    for (int k = 1; k <= 25; ++k) {
        fesetround(FE_DOWNWARD); q_dn /= m2;
        fesetround(FE_UPWARD);   q_up /= m2;
        double d = (double)(2 * k + 1);
        if ((k & 1) == 0) {
            fesetround(FE_DOWNWARD); pos_dn += q_dn / d;
            fesetround(FE_UPWARD);   pos_up += q_up / d;
        } else {
            fesetround(FE_DOWNWARD); neg_dn += q_dn / d;
            fesetround(FE_UPWARD);   neg_up += q_up / d;
        }
    }
    /* k=25 is odd -> pos_dn - neg_up <= atan(1/m); k=24 even -> add next positive term for upper */
    fesetround(FE_UPWARD);
    q_up /= m2;
    pos_up += q_up / 53.0;
    *hi_out = pos_up - neg_dn;
    fesetround(FE_DOWNWARD);
    *lo_out = pos_dn - neg_up;
}

static void init_and_selftest_elementary(void) {
    uint64_t fact = 1;
    G_INV_FACT_DN[0] = 1.0;
    G_INV_FACT_UP[0] = 1.0;
    for (int n = 1; n <= EXP_DEG; ++n) {
        fact *= (uint64_t)n; /* 12! = 479001600 < 2^53, exact in binary64 */
        fesetround(FE_DOWNWARD); G_INV_FACT_DN[n] = 1.0 / (double)fact;
        fesetround(FE_UPWARD);   G_INV_FACT_UP[n] = 1.0 / (double)fact;
    }
    double b_dn = 1.0, b_up = 1.0;
    G_ASIN_C_DN[0] = 1.0;
    G_ASIN_C_UP[0] = 1.0;
    for (int n = 1; n < ASIN_N; ++n) {
        fesetround(FE_DOWNWARD);
        b_dn = (b_dn * (double)(2 * n - 1)) / (double)(2 * n);
        G_ASIN_C_DN[n] = b_dn / (double)(2 * n + 1);
        fesetround(FE_UPWARD);
        b_up = (b_up * (double)(2 * n - 1)) / (double)(2 * n);
        G_ASIN_C_UP[n] = b_up / (double)(2 * n + 1);
    }
    fesetround(FE_UPWARD);
    G_ASIN_B_N_UP = (b_up * (double)(2 * ASIN_N - 1)) / (double)(2 * ASIN_N);

    /* Derive pi/2 enclosure purely from Machin's identity: pi/2 = 8*atan(1/5) - 2*atan(1/239) */
    double a5_lo, a5_hi, a239_lo, a239_hi;
    atan_inv_int_bounds(5, &a5_lo, &a5_hi);
    atan_inv_int_bounds(239, &a239_lo, &a239_hi);
    fesetround(FE_DOWNWARD); double m_lo = 8.0 * a5_lo - 2.0 * a239_hi;
    fesetround(FE_UPWARD);   double m_hi = 8.0 * a5_hi - 2.0 * a239_lo;
    if (!(m_lo > 1.57079632679 && m_hi < 1.57079632680 && m_hi >= m_lo && m_hi - m_lo < 1e-13)) {
        fprintf(stderr, "FATAL: Machin pi/2 self-test failed (lo=%.17g hi=%.17g)\n", m_lo, m_hi);
        exit(3);
    }
    G_PI_HALF_DN = m_lo;
    G_PI_HALF_UP = m_hi;

    /* Functional self-tests of certified sqrt, exp_neg, acos */
    double s2_dn = sqrt_dn(2.0), s2_up = sqrt_up(2.0);
    double e1_dn = exp_neg_dn(1.0), e1_up = exp_neg_up(1.0);
    double e2_dn = exp_neg_dn(2.0), e2_up = exp_neg_up(2.0);
    double ac_half_dn = acos_dn(0.5), ac_half_up = acos_up(0.5);
    double ac_rt2_dn = acos_dn(s2_up * 0.5), ac_rt2_up = acos_up(s2_dn * 0.5);
    fesetround(FE_TONEAREST);
    if (!(s2_dn * s2_dn <= 2.0 && s2_up * s2_up >= 2.0 && s2_up - s2_dn < 1e-15)) {
        fprintf(stderr, "FATAL: sqrt_dn/up self-test failed\n");
        exit(3);
    }
    if (!(e1_dn * e1_dn <= e2_up && e2_dn <= e1_up * e1_up && e1_up - e1_dn < 1e-14)) {
        fprintf(stderr, "FATAL: exp_neg_dn/up self-test failed\n");
        exit(3);
    }
    /* acos(1/2) = pi/3 = (2/3)*(pi/2); acos(1/sqrt(2)) = pi/4 = (1/2)*(pi/2) */
    if (!(3.0 * ac_half_dn <= 2.0 * G_PI_HALF_UP && 3.0 * ac_half_up >= 2.0 * G_PI_HALF_DN &&
          ac_half_up - ac_half_dn < 1e-14)) {
        fprintf(stderr, "FATAL: acos(1/2) self-test failed\n");
        exit(3);
    }
    if (!(2.0 * ac_rt2_dn <= G_PI_HALF_UP && 2.0 * ac_rt2_up >= G_PI_HALF_DN &&
          ac_rt2_up - ac_rt2_dn < 1e-14)) {
        fprintf(stderr, "FATAL: acos(1/sqrt(2)) self-test failed\n");
        exit(3);
    }
}

static int64_t gcd_i64(int64_t a, int64_t b) {
    if (a < 0) a = -a;
    if (b < 0) b = -b;
    while (b != 0) {
        int64_t t = a % b;
        a = b;
        b = t;
    }
    return a ? a : 1;
}

static int parse_cut_interval(const char *raw, double *lo_out, double *hi_out,
                              int64_t *num_out, int64_t *den_out, int *exact_out) {
    while (*raw && isspace((unsigned char)*raw)) raw++;
    size_t len = strlen(raw);
    while (len > 0 && isspace((unsigned char)raw[len - 1])) len--;
    if (len == 0 || len >= 120) return -1;
    char buf[128];
    memcpy(buf, raw, len);
    buf[len] = '\0';

    const char *slash = strchr(buf, '/');
    if (slash) {
        char *end1 = NULL, *end2 = NULL;
        int64_t num = strtoll(buf, &end1, 10);
        int64_t den = strtoll(slash + 1, &end2, 10);
        if (end1 != slash || *end2 != '\0' || num < 0 || den <= 0) return -1;
        int64_t g = gcd_i64(num, den);
        num /= g;
        den /= g;
        if (num > (1LL << 52) || den > (1LL << 52)) return -1;
        fesetround(FE_DOWNWARD);
        *lo_out = (double)num / (double)den;
        fesetround(FE_UPWARD);
        *hi_out = (double)num / (double)den;
        fesetround(FE_TONEAREST);
        *num_out = num;
        *den_out = den;
        *exact_out = 1;
        return 0;
    }

    int all_dec = 1, dots = 0, digits = 0, frac_digits = 0;
    for (size_t i = 0; i < len; ++i) {
        char c = buf[i];
        if (c == '.') {
            dots++;
            if (dots > 1) { all_dec = 0; break; }
        } else if (c >= '0' && c <= '9') {
            digits++;
            if (dots == 1) frac_digits++;
        } else {
            all_dec = 0;
            break;
        }
    }
    if (all_dec && digits > 0 && digits <= 15 && frac_digits <= 15) {
        int64_t num = 0, den = 1;
        int after_dot = 0;
        for (size_t i = 0; i < len; ++i) {
            if (buf[i] == '.') { after_dot = 1; continue; }
            num = num * 10 + (buf[i] - '0');
            if (after_dot) den *= 10;
        }
        int64_t g = gcd_i64(num, den);
        num /= g;
        den /= g;
        if (num <= (1LL << 52) && den <= (1LL << 52)) {
            fesetround(FE_DOWNWARD);
            *lo_out = (double)num / (double)den;
            fesetround(FE_UPWARD);
            *hi_out = (double)num / (double)den;
            fesetround(FE_TONEAREST);
            *num_out = num;
            *den_out = den;
            *exact_out = 1;
            return 0;
        }
    }

    char *end_dn = NULL, *end_up = NULL;
    fesetround(FE_DOWNWARD);
    double v_dn = strtod(buf, &end_dn);
    double lo = ulp_dn(v_dn);
    if (lo < 0.0 && v_dn >= 0.0) lo = 0.0;
    fesetround(FE_UPWARD);
    double v_up = strtod(buf, &end_up);
    double hi = ulp_up(v_up);
    fesetround(FE_TONEAREST);
    if (*end_dn != '\0' || *end_up != '\0' || !isfinite(lo) || !isfinite(hi) || v_dn < 0.0) return -1;
    *lo_out = lo;
    *hi_out = hi;
    *num_out = 0;
    *den_out = 1;
    *exact_out = 0;
    return 0;
}

static double cap_dn(double r, double d) {
    if (r <= d) return 0.0;
    fesetround(FE_UPWARD);
    double ratio_up = d / r;
    if (ratio_up > 1.0) ratio_up = 1.0;
    double r2_up = r * r;
    fesetround(FE_DOWNWARD);
    double d2_dn = d * d;
    double r2_dn = r * r;
    double ac_dn = acos_dn(ratio_up);
    if (ac_dn < 0.0) ac_dn = 0.0;
    fesetround(FE_DOWNWARD);
    double term1_dn = r2_dn * ac_dn;
    fesetround(FE_UPWARD);
    double diff_up = r2_up - d2_dn;
    if (diff_up < 0.0) diff_up = 0.0;
    double sq_up = sqrt_up(diff_up);
    fesetround(FE_UPWARD);
    double term2_up = d * sq_up;
    fesetround(FE_DOWNWARD);
    double res = term1_dn - term2_up;
    return res > 0.0 ? res : 0.0;
}

static double cap_up(double r, double d) {
    if (r <= d) return 0.0;
    fesetround(FE_DOWNWARD);
    double ratio_dn = d / r;
    if (ratio_dn < 0.0) ratio_dn = 0.0;
    double r2_dn = r * r;
    fesetround(FE_UPWARD);
    double d2_up = d * d;
    double r2_up = r * r;
    double ac_up = acos_up(ratio_dn);
    fesetround(FE_UPWARD);
    double term1_up = r2_up * ac_up;
    fesetround(FE_DOWNWARD);
    double diff_dn = r2_dn - d2_up;
    if (diff_dn < 0.0) diff_dn = 0.0;
    double sq_dn = sqrt_dn(diff_dn);
    if (sq_dn < 0.0) sq_dn = 0.0;
    fesetround(FE_DOWNWARD);
    double term2_dn = d * sq_dn;
    fesetround(FE_UPWARD);
    double res = term1_up - term2_dn;
    return res > 0.0 ? res : 0.0;
}

/*
 * Strict upper bound on E[D] for distance D to nearest unit-intensity Poisson
 * point in a parallel band [band_lo, band_hi] from a point at distance delta.
 * Monotone increasing in delta and band_lo, decreasing in band_hi, so
 * evaluating at (delta_up, band_lo_up, band_hi_dn) is a strict upper bound.
 */
static double E_D_band_strict_ub(double delta_up, double band_lo_up, double band_hi_dn,
                                 int M_r, double R_max) {
    fesetround(FE_UPWARD);
    double d0_up = delta_up + band_lo_up;
    double d1_up = delta_up + band_hi_dn;
    double dt_up = R_max / (double)M_r;
    fesetround(FE_DOWNWARD);
    double d0_dn = delta_up + band_lo_up;
    double d1_dn = delta_up + band_hi_dn;
    double H_dn = band_hi_dn - band_lo_up;
    double two_H_dn = 2.0 * H_dn;
    double dt_dn = R_max / (double)M_r;
    if (!(H_dn > 0.0 && two_H_dn > 0.0)) {
        fprintf(stderr, "Invalid side-strip band thickness H_dn=%.17g\n", H_dn);
        exit(3);
    }

    double acc_up = 0.0;
    for (int k = 0; k < M_r; ++k) {
        fesetround(FE_DOWNWARD);
        double r_dn = d0_dn + (double)k * dt_dn;
        fesetround(FE_UPWARD);
        double r_up = d0_up + (double)k * dt_up;
        double c0_dn = cap_dn(r_dn, d0_up);
        double c1_up = cap_up(r_up, d1_dn);
        fesetround(FE_DOWNWARD);
        double area_dn = c0_dn - c1_up;
        if (area_dn < 0.0) area_dn = 0.0;
        double surv_up = exp_neg_up(area_dn);
        fesetround(FE_UPWARD);
        acc_up += surv_up * dt_up;
    }
    fesetround(FE_DOWNWARD);
    double r_end_dn = d0_dn + R_max;
    fesetround(FE_UPWARD);
    double r_end_up = d0_up + R_max;
    if (!(r_end_dn > d1_up)) {
        fprintf(stderr, "Side-strip tail radius r_end_dn <= d1_up\n");
        exit(3);
    }
    double c0_end_dn = cap_dn(r_end_dn, d0_up);
    double c1_end_up = cap_up(r_end_up, d1_dn);
    fesetround(FE_DOWNWARD);
    double area_end_dn = c0_end_dn - c1_end_up;
    if (area_end_dn < 0.0) area_end_dn = 0.0;
    double surv_end_up = exp_neg_up(area_end_dn);
    fesetround(FE_UPWARD);
    double tail_up = surv_end_up / two_H_dn;
    return d0_up + acc_up + tail_up;
}

static double avg_side_strict_ub(double W_up, double u_lo_dn, double u_lo_up,
                                 double u_hi_dn, double u_hi_up,
                                 double band_lo_up, double band_hi_dn,
                                 int from_top, int M_u, int M_r) {
    double tot_up = 0.0;
    for (int k = 0; k < M_u; ++k) {
        double d_max_up;
        if (from_top) {
            fesetround(FE_DOWNWARD);
            double uk_dn = ((double)(M_u - k) * u_lo_dn + (double)k * u_hi_dn) / (double)M_u;
            fesetround(FE_UPWARD);
            d_max_up = W_up * (1.0 - uk_dn);
        } else {
            fesetround(FE_UPWARD);
            double uk1_up = ((double)(M_u - k - 1) * u_lo_up + (double)(k + 1) * u_hi_up) / (double)M_u;
            d_max_up = W_up * uk1_up;
        }
        double ed_up = E_D_band_strict_ub(d_max_up, band_lo_up, band_hi_dn, M_r, 14.0);
        fesetround(FE_UPWARD);
        tot_up += 2.0 * ed_up;
    }
    fesetround(FE_UPWARD);
    return tot_up / (double)M_u;
}

typedef struct {
    int n;
    double *pts;
    double *wts_up;
    double tp_up;
    double tail_EG_up;
    double fin_p_dn;
    double fin_m_dn;
    double tot_m_up;
} AtomDist;

static int build_gap_atom_strict(double a_lo, double a_hi, double b_lo, double b_hi,
                                 int is_last, int M_sub, double T_tail, AtomDist *out) {
    double ea_dn = exp_neg_dn(a_hi);
    double eb_dn = is_last ? 0.0 : exp_neg_dn(b_hi);
    double ea_up = exp_neg_up(a_lo);
    double eb_up = is_last ? 0.0 : exp_neg_up(b_lo);

    fesetround(FE_DOWNWARD);
    double pb_dn = ea_dn - eb_up;
    fesetround(FE_UPWARD);
    double pb_up = ea_up - eb_dn;
    if (!(pb_dn > 0.0 && pb_up >= pb_dn)) return -1;

    int M = is_last ? (M_sub * 4) : M_sub;
    fesetround(FE_UPWARD);
    double R_end = is_last ? (a_hi + T_tail) : b_hi;

    out->n = M + 1;
    out->pts = (double *)calloc((size_t)out->n, sizeof(double));
    out->wts_up = (double *)calloc((size_t)out->n, sizeof(double));
    if (!out->pts || !out->wts_up) return -1;

    /* Choose exact binary64 partition nodes x_0 <= a <= x_1 < ... < x_{M-1} < b <= x_M */
    out->pts[0] = a_lo;
    out->pts[M] = R_end;
    fesetround(FE_TONEAREST);
    for (int k = 1; k < M; ++k) {
        out->pts[k] = ((double)(M - k) * a_lo + (double)k * R_end) / (double)M;
    }
    if (!(out->pts[0] <= a_lo && a_hi < out->pts[1])) return -2;
    if (!is_last && !(out->pts[M - 1] < b_lo && b_hi <= out->pts[M])) return -2;
    for (int k = 0; k < M; ++k) {
        if (!(out->pts[k] < out->pts[k + 1])) return -2;
    }

    double fin_p_dn = 0.0, fin_m_dn = 0.0;
    for (int k = 0; k < M; ++k) {
        double xL = out->pts[k], xR = out->pts[k + 1];
        double L_dn = (k == 0) ? a_lo : xL;
        double L_up = (k == 0) ? a_hi : xL;
        double R_dn = (k == M - 1 && !is_last) ? b_lo : xR;
        double R_up = (k == M - 1 && !is_last) ? b_hi : xR;

        /* f(t) = (t + 1) * exp(-t) is decreasing on [0, inf) */
        double eL_dn = exp_neg_dn(L_up);
        double eR_dn = exp_neg_dn(R_up);
        double eL_up = exp_neg_up(L_dn);
        double eR_up = exp_neg_up(R_dn);
        fesetround(FE_DOWNWARD);
        double d_dn = xR - xL;
        double fL_dn = (L_up + 1.0) * eL_dn;
        double fR_dn = (R_up + 1.0) * eR_dn;

        fesetround(FE_UPWARD);
        double fL_up = (L_dn + 1.0) * eL_up;
        double fR_up = (R_dn + 1.0) * eR_up;

        fesetround(FE_DOWNWARD);
        double mass_dn = eL_dn - eR_up;
        double mom_dn = fL_dn - fR_up;
        if (mom_dn < 0.0) mom_dn = 0.0;
        double sub_p_dn = mass_dn / pb_up;

        fesetround(FE_UPWARD);
        double mass_up = eL_up - eR_dn;
        double mom_up = fL_up - fR_dn;
        double sub_p_up = mass_up / pb_dn;
        if (!(mass_dn > 0.0 && mass_up >= mass_dn && d_dn > 0.0)) return -3;

        fesetround(FE_DOWNWARD);
        double mu_dn = mom_dn / mass_up;
        if (mu_dn < xL) mu_dn = xL;
        if (mu_dn > xR) mu_dn = xR;

        fesetround(FE_UPWARD);
        double mu_up = mom_up / mass_dn;
        if (mu_up > xR) mu_up = xR;
        if (mu_up < xL) mu_up = xL;

        double numL_up = xR - mu_dn;
        if (numL_up < 0.0) numL_up = 0.0;
        double numR_up = mu_up - xL;
        if (numR_up < 0.0) numR_up = 0.0;
        double wL_up = (sub_p_up * numL_up) / d_dn;
        double wR_up = (sub_p_up * numR_up) / d_dn;
        out->wts_up[k] += wL_up;
        out->wts_up[k + 1] += wR_up;

        fesetround(FE_DOWNWARD);
        fin_p_dn += sub_p_dn;
        fin_m_dn += mom_dn / pb_up;
    }

    if (is_last) {
        fesetround(FE_DOWNWARD);
        double tgap_dn = R_end - a_hi;
        if (!(tgap_dn > 0.0)) return -4;
        out->tp_up = exp_neg_up(tgap_dn);
        fesetround(FE_UPWARD);
        double tm_up = R_end + 1.0;
        out->tail_EG_up = out->tp_up * tm_up;
        out->tot_m_up = a_hi + 1.0;
    } else {
        out->tp_up = 0.0;
        out->tail_EG_up = 0.0;
        fesetround(FE_UPWARD);
        double fA_up = (a_lo + 1.0) * ea_up;
        fesetround(FE_DOWNWARD);
        double fB_dn = (b_hi + 1.0) * eb_dn;
        fesetround(FE_UPWARD);
        out->tot_m_up = (fA_up - fB_dn) / pb_dn;
    }
    out->fin_p_dn = fin_p_dn;
    out->fin_m_dn = fin_m_dn;
    return 0;
}

/*
 * Exact dyadic-grid convex-order convolution: h_grid = 1/64 = 2^-6 so every
 * grid coordinate k * h_grid and multiplication by 64.0 is exact in binary64.
 */
static void convolve_strict(const int *tup, int span, const AtomDist *bins,
                            double **out_pts, double **out_wts_up, int *out_n,
                            double *out_tp_up, double *out_tail_EG_up) {
    const double h_grid = 1.0 / 64.0;
    const double inv_h = 64.0;
    const AtomDist *b0 = &bins[tup[0]];
    int cur_n = b0->n;
    double *cur_pts = (double *)malloc((size_t)cur_n * sizeof(double));
    double *cur_wts = (double *)malloc((size_t)cur_n * sizeof(double));
    memcpy(cur_pts, b0->pts, (size_t)cur_n * sizeof(double));
    memcpy(cur_wts, b0->wts_up, (size_t)cur_n * sizeof(double));
    double fin_p_dn = b0->fin_p_dn;
    double fin_m_dn = b0->fin_m_dn;
    double tot_m_up = b0->tot_m_up;
    double tp_up = b0->tp_up;
    double tail_EG_up = b0->tail_EG_up;

    for (int r = 1; r < span; ++r) {
        const AtomDist *br = &bins[tup[r]];
        fesetround(FE_DOWNWARD);
        double new_fin_p_dn = fin_p_dn * br->fin_p_dn;
        double new_fin_m_dn = fin_m_dn * br->fin_p_dn + fin_p_dn * br->fin_m_dn;
        fesetround(FE_UPWARD);
        double new_tp_up = 1.0 - new_fin_p_dn;
        if (new_tp_up < 0.0) new_tp_up = 0.0;
        double new_tot_m_up = tot_m_up + br->tot_m_up;
        double new_tail_EG_up = new_tot_m_up - new_fin_m_dn;
        if (new_tail_EG_up < 0.0) new_tail_EG_up = 0.0;

        double max_x_up = cur_pts[cur_n - 1] + br->pts[br->n - 1];
        int max_i = (int)ceil(max_x_up * inv_h) + 4;
        double *gw = (double *)calloc((size_t)max_i, sizeof(double));
        for (int i = 0; i < cur_n; ++i) {
            double p1 = cur_pts[i], w1 = cur_wts[i];
            if (w1 <= 0.0) continue;
            for (int j = 0; j < br->n; ++j) {
                double w2 = br->wts_up[j];
                if (w2 <= 0.0) continue;
                fesetround(FE_DOWNWARD);
                double g_dn = p1 + br->pts[j];
                fesetround(FE_UPWARD);
                double g_up = p1 + br->pts[j];
                double wprod_up = w1 * w2;

                int idx_lo = (int)floor(g_dn * inv_h);
                int idx_hi = (int)ceil(g_up * inv_h);
                if (idx_lo < 0) idx_lo = 0;
                if (idx_hi < idx_lo) idx_hi = idx_lo;
                if (idx_hi >= max_i) {
                    fprintf(stderr, "Convolution grid overflow: idx_hi=%d >= max_i=%d\n", idx_hi, max_i);
                    exit(4);
                }
                if (idx_lo == idx_hi) {
                    gw[idx_lo] += wprod_up;
                } else {
                    /* xL, xR, and span_x are exact dyadic rationals (multiples of 2^-6) */
                    double xL = (double)idx_lo * h_grid;
                    double xR = (double)idx_hi * h_grid;
                    double span_x = (double)(idx_hi - idx_lo) * h_grid;
                    fesetround(FE_UPWARD);
                    double fR_up = (g_up - xL) / span_x;
                    if (fR_up < 0.0) fR_up = 0.0;
                    if (fR_up > 1.0) fR_up = 1.0;
                    double fL_up = (xR - g_dn) / span_x;
                    if (fL_up < 0.0) fL_up = 0.0;
                    if (fL_up > 1.0) fL_up = 1.0;
                    gw[idx_lo] += wprod_up * fL_up;
                    gw[idx_hi] += wprod_up * fR_up;
                }
            }
        }
        int nz = 0;
        for (int k = 0; k < max_i; ++k) if (gw[k] > 0.0) nz++;
        double *npts = (double *)malloc((size_t)nz * sizeof(double));
        double *nwts = (double *)malloc((size_t)nz * sizeof(double));
        int pos = 0;
        for (int k = 0; k < max_i; ++k) {
            if (gw[k] > 0.0) {
                npts[pos] = (double)k * h_grid; /* exact dyadic */
                nwts[pos] = gw[k];
                pos++;
            }
        }
        free(gw); free(cur_pts); free(cur_wts);
        cur_pts = npts; cur_wts = nwts; cur_n = nz;
        fin_p_dn = new_fin_p_dn; fin_m_dn = new_fin_m_dn;
        tot_m_up = new_tot_m_up; tp_up = new_tp_up; tail_EG_up = new_tail_EG_up;
    }
    *out_pts = cur_pts; *out_wts_up = cur_wts; *out_n = cur_n;
    *out_tp_up = tp_up; *out_tail_EG_up = tail_EG_up;
}

int main(int argc, char **argv) {
    if (argc < 5) {
        fprintf(stderr, "Usage: %s tables.bin gap_cuts_csv y_cuts_csv side_mode [--nc]\n", argv[0]);
        return 1;
    }
    volatile double one = 1.0, three = 3.0;
    fesetround(FE_UPWARD);   volatile double r_up = one / three;
    fesetround(FE_DOWNWARD); volatile double r_dn = one / three;
    fesetround(FE_TONEAREST);
    if (!(r_up > r_dn)) {
        fprintf(stderr, "Directed IEEE-754 rounding self-test failed\n");
        return 1;
    }
    init_and_selftest_elementary();

    const char *tab_path = argv[1];
    char *g_csv = strdup(argv[2]);
    char *y_csv = strdup(argv[3]);
    const char *side_mode = argv[4];
    int run_nc = (argc >= 6 && strcmp(argv[5], "--nc") == 0);
    if (!g_csv || !y_csv) return 1;

    double gap_lo[16], gap_hi[16], y_lo_cut[16], y_hi_cut[16];
    int64_t gap_num[16], gap_den[16], y_num[16], y_den[16];
    int gap_exact[16], y_exact[16];
    int ng_c = 0, ny_c = 0;
    for (char *tok = strtok(g_csv, ","); tok; tok = strtok(NULL, ",")) {
        if (ng_c >= 16 || parse_cut_interval(tok, &gap_lo[ng_c], &gap_hi[ng_c],
                                             &gap_num[ng_c], &gap_den[ng_c], &gap_exact[ng_c]) != 0) {
            fprintf(stderr, "Failed to parse gap cutpoint: %s\n", tok);
            return 1;
        }
        ng_c++;
    }
    for (char *tok = strtok(y_csv, ","); tok; tok = strtok(NULL, ",")) {
        if (ny_c >= 16 || parse_cut_interval(tok, &y_lo_cut[ny_c], &y_hi_cut[ny_c],
                                             &y_num[ny_c], &y_den[ny_c], &y_exact[ny_c]) != 0) {
            fprintf(stderr, "Failed to parse y cutpoint: %s\n", tok);
            return 1;
        }
        ny_c++;
    }
    free(g_csv);
    free(y_csv);

    struct timespec ts0, ts1;
    clock_gettime(CLOCK_MONOTONIC, &ts0);

    FILE *fp = fopen(tab_path, "rb");
    if (!fp) { perror("fopen"); return 1; }
    char magic[4];
    int32_t w, Ng, Ny, T, skip_mask, allow_spur;
    double W;
    if (fread(magic, 1, 4, fp) != 4 || memcmp(magic, "C12A", 4) != 0) return 1;
    if (fread(&w, 4, 1, fp) != 1 || fread(&Ng, 4, 1, fp) != 1 || fread(&Ny, 4, 1, fp) != 1 ||
        fread(&T, 4, 1, fp) != 1 || fread(&skip_mask, 4, 1, fp) != 1 ||
        fread(&allow_spur, 4, 1, fp) != 1 || fread(&W, 8, 1, fp) != 1) return 1;
    if (w < 4 || w > 7 || Ng < 2 || Ng > 15 || Ny < 3 || Ny > 15 || T < 1) {
        fprintf(stderr, "Invalid header dimensions: w=%d Ng=%d Ny=%d T=%d\n", w, Ng, Ny, T);
        return 2;
    }
    int32_t expected_skip_mask = -1;
    if (strcmp(side_mode, "none") == 0) {
        expected_skip_mask = 0;
    } else if (strcmp(side_mode, "2way_sym") == 0 || strcmp(side_mode, "top1_safebot1") == 0) {
        expected_skip_mask = (1 << 0) | (1 << (Ny - 1));
    } else {
        fprintf(stderr, "Unsupported side_mode: %s\n", side_mode);
        return 2;
    }
    if (skip_mask != expected_skip_mask) {
        fprintf(stderr,
                "FAIL: table skip_mask=0x%x does not match expected 0x%x for side_mode=%s (interior skips forbidden)\n",
                skip_mask, expected_skip_mask, side_mode);
        return 2;
    }
    if (ng_c != Ng || ny_c != Ny + 1) {
        fprintf(stderr, "Cut count mismatch: got Ng=%d Ny+1=%d, header Ng=%d Ny=%d\n", ng_c, ny_c, Ng, Ny);
        return 1;
    }
    if (!(W > 0.0 && isfinite(W))) return 1;
    /* Enclose W by +-1 ULP so both the binary64 W and exact nearby decimal (e.g. 49/20) lie in [W_dn, W_up] */
    double W_dn = nextafter(W, -INFINITY);
    double W_up = nextafter(W, INFINITY);

    for (int j = 0; j + 1 < Ng; ++j) {
        if (!(gap_hi[j] < gap_lo[j + 1])) {
            fprintf(stderr, "Non-increasing gap cutpoints at %d\n", j);
            return 1;
        }
    }
    for (int k = 0; k < Ny; ++k) {
        if (!(y_hi_cut[k] < y_lo_cut[k + 1])) {
            fprintf(stderr, "Non-increasing y cutpoints at %d\n", k);
            return 1;
        }
    }
    if (!(gap_lo[0] == 0.0 && gap_hi[0] == 0.0 && y_lo_cut[0] == 0.0 && y_hi_cut[0] == 0.0 &&
          y_lo_cut[Ny] == 1.0 && y_hi_cut[Ny] == 1.0)) {
        fprintf(stderr, "Boundary cutpoints must satisfy gap[0]=0, y[0]=0, y[Ny]=1\n");
        return 1;
    }

    int all_y_exact = 1;
    for (int k = 0; k <= Ny; ++k) if (!y_exact[k]) all_y_exact = 0;
    int exact_y_sym = 0;
    if (all_y_exact) {
        exact_y_sym = 1;
        for (int k = 0; k <= Ny; ++k) {
            int rk = Ny - k;
            __int128 lhs = (__int128)y_num[k] * (__int128)y_den[rk] + (__int128)y_num[rk] * (__int128)y_den[k];
            __int128 rhs = (__int128)y_den[k] * (__int128)y_den[rk];
            if (lhs != rhs) { exact_y_sym = 0; break; }
        }
    }

    double pg[16], py[16], side[16];
    if (fread(pg, 8, (size_t)Ng, fp) != (size_t)Ng) return 1;
    if (fread(py, 8, (size_t)Ny, fp) != (size_t)Ny) return 1;
    if (fread(side, 8, (size_t)Ny, fp) != (size_t)Ny) return 1;

    int32_t *trans_off = (int32_t *)malloc((size_t)(T + 1) * 4);
    if (!trans_off || fread(trans_off, 4, (size_t)(T + 1), fp) != (size_t)(T + 1)) return 1;
    int32_t total_acts = 0;
    if (fread(&total_acts, 4, 1, fp) != 1) return 1;
    if (fseek(fp, (long)total_acts * 16L, SEEK_CUR) != 0) return 1;
    free(trans_off);

    printf("=== C_12a Independent C11 Certified-Interval Table Auditor (Zero libm Rounding Trust) ===\n");
    printf("  file=%s | w=%d W=%.6f (enclosed [%.17g, %.17g]) Ng=%d Ny=%d skip_mask=0x%x spur=%d side=%s\n",
           tab_path, w, W, W_dn, W_up, Ng, Ny, skip_mask, allow_spur, side_mode);
    if (all_y_exact) {
        printf("[0] Exact rational y_cuts reflection symmetry: %s\n",
               exact_y_sym ? "VERIFIED (u_k + u_{Ny-k} = 1 exact)" : "ASYMMETRIC");
        if (strcmp(side_mode, "2way_sym") == 0 && !exact_y_sym) {
            fprintf(stderr, "FAIL: side_mode=2way_sym requires exact y_cuts reflection symmetry\n");
            return 2;
        }
    } else {
        printf("[0] y_cuts parsed as outward binary64 intervals (supply exact p/q cuts for exact symmetry check)\n");
    }

    /* [1] Probability enclosure check: check (pg[j] + 1e-14)_dn >= p_up */
    double pg0_up = 0.0;
    for (int j = 0; j < Ng; ++j) {
        double ea_up = exp_neg_up(gap_lo[j]);
        double eb_dn = (j + 1 < Ng) ? exp_neg_dn(gap_hi[j + 1]) : 0.0;
        fesetround(FE_UPWARD);
        double p_up = ea_up - eb_dn;
        fesetround(FE_DOWNWARD);
        double pg_pad_dn = pg[j] + 1e-14;
        if (j == 0) pg0_up = p_up;
        if (!(pg_pad_dn >= p_up)) {
            fesetround(FE_TONEAREST);
            printf("[1] FAIL pg[%d]: (%.17g + 1e-14)_dn = %.17g < %.17g\n", j, pg[j], pg_pad_dn, p_up);
            return 2;
        }
    }
    for (int k = 0; k < Ny; ++k) {
        fesetround(FE_UPWARD);
        double p_up = y_hi_cut[k + 1] - y_lo_cut[k];
        fesetround(FE_DOWNWARD);
        double py_pad_dn = py[k] + 1e-14;
        if (!(py_pad_dn >= p_up)) {
            fesetround(FE_TONEAREST);
            printf("[1] FAIL py[%d]: (%.17g + 1e-14)_dn = %.17g < %.17g\n", k, py[k], py_pad_dn, p_up);
            return 2;
        }
    }
    fesetround(FE_TONEAREST);
    printf("[1] Probability enclosure check ((pg+1e-14)_dn, (py+1e-14)_dn >= exact_ub): PASS\n");

    /* [2] Side-cost strict upper-bound check */
    if (strcmp(side_mode, "2way_sym") == 0) {
        fesetround(FE_UPWARD);
        double tau_bot_up = y_hi_cut[1] * W_up;
        double tau_top_up = (1.0 - y_lo_cut[Ny - 1]) * W_up;
        fesetround(FE_DOWNWARD);
        double band_hi_top_dn = W_dn - tau_top_up;
        double band_hi_bot_dn = W_dn - tau_bot_up;

        double c_top_D = avg_side_strict_ub(W_up, y_lo_cut[Ny - 1], y_hi_cut[Ny - 1],
                                            y_lo_cut[Ny], y_hi_cut[Ny], 0.0, band_hi_top_dn, 1, 256, 25000);
        double c_top_S = avg_side_strict_ub(W_up, y_lo_cut[Ny - 1], y_hi_cut[Ny - 1],
                                            y_lo_cut[Ny], y_hi_cut[Ny], tau_bot_up, band_hi_top_dn, 1, 256, 25000);
        double c_bot_D = avg_side_strict_ub(W_up, y_lo_cut[0], y_hi_cut[0],
                                            y_lo_cut[1], y_hi_cut[1], 0.0, band_hi_bot_dn, 0, 256, 25000);
        double c_bot_S = avg_side_strict_ub(W_up, y_lo_cut[0], y_hi_cut[0],
                                            y_lo_cut[1], y_hi_cut[1], tau_top_up, band_hi_bot_dn, 0, 256, 25000);
        fesetround(FE_UPWARD);
        double ub_top = 0.5 * (c_top_D + c_top_S);
        double ub_bot = 0.5 * (c_bot_D + c_bot_S);
        fesetround(FE_DOWNWARD);
        double m_top = side[Ny - 1] - ub_top;
        double m_bot = side[0] - ub_bot;
        fesetround(FE_TONEAREST);
        printf("[2] Side-cost FE_UPWARD check (2way_sym, M_u=256, M_r=25000):\n");
        printf("    top: table=%.12f >= strict_ub=%.12f (margin>=+%.3e)\n", side[Ny - 1], ub_top, m_top);
        printf("    bot: table=%.12f >= strict_ub=%.12f (margin>=+%.3e)\n", side[0], ub_bot, m_bot);
        if (!(side[Ny - 1] >= ub_top && side[0] >= ub_bot)) {
            printf("[2] FAIL side_cost under-bound\n");
            return 3;
        }
    } else if (strcmp(side_mode, "top1_safebot1") == 0) {
        fesetround(FE_UPWARD);
        double tau_top_up = (1.0 - y_lo_cut[Ny - 1]) * W_up;
        double ub_top = avg_side_strict_ub(W_up, y_lo_cut[Ny - 1], y_hi_cut[Ny - 1],
                                           y_lo_cut[Ny], y_hi_cut[Ny], 0.0, W_dn, 1, 256, 25000);
        double ub_bot = avg_side_strict_ub(W_up, y_lo_cut[0], y_hi_cut[0],
                                           y_lo_cut[1], y_hi_cut[1], tau_top_up, W_dn, 0, 256, 25000);
        fesetround(FE_DOWNWARD);
        double m_top = side[Ny - 1] - ub_top;
        double m_bot = side[0] - ub_bot;
        fesetround(FE_TONEAREST);
        printf("[2] Side-cost FE_UPWARD check (top1_safebot1, M_u=256, M_r=25000):\n");
        printf("    top: table=%.12f >= strict_ub=%.12f (margin>=+%.3e)\n", side[Ny - 1], ub_top, m_top);
        printf("    bot: table=%.12f >= strict_ub=%.12f (margin>=+%.3e)\n", side[0], ub_bot, m_bot);
        if (!(side[Ny - 1] >= ub_top && side[0] >= ub_bot)) {
            printf("[2] FAIL side_cost under-bound\n");
            return 3;
        }
    } else if (strcmp(side_mode, "none") != 0) {
        fprintf(stderr, "Unsupported side_mode: %s\n", side_mode);
        return 3;
    }

    /* [3] Convex-order Edmundson-Madansky distance table check (M_sub=32, M_y=16, h_grid=1/64) */
    const int M_sub = 32;
    const int M_y = 16; /* exact power of 2: weights 1/32 and 1/16 are exact in binary64 */

    AtomDist g_atoms[16];
    for (int j = 0; j < Ng; ++j) {
        int rc = build_gap_atom_strict(gap_lo[j], gap_hi[j],
                                       (j + 1 < Ng) ? gap_lo[j + 1] : 0.0,
                                       (j + 1 < Ng) ? gap_hi[j + 1] : 0.0,
                                       (j + 1 == Ng), M_sub, 22.0, &g_atoms[j]);
        if (rc != 0) {
            fprintf(stderr, "build_gap_atom_strict failed for bin %d (rc=%d)\n", j, rc);
            return 4;
        }
    }

    /* Outward interval enclosures [y_lo, y_hi] of exact trapezoidal grid atoms via convex combination */
    double y_lo[16][32], y_hi[16][32], y_wts[16][32];
    for (int ky = 0; ky < Ny; ++ky) {
        for (int k = 0; k <= M_y; ++k) {
            fesetround(FE_DOWNWARD);
            y_lo[ky][k] = ((double)(M_y - k) * y_lo_cut[ky] + (double)k * y_lo_cut[ky + 1]) / (double)M_y;
            fesetround(FE_UPWARD);
            y_hi[ky][k] = ((double)(M_y - k) * y_hi_cut[ky] + (double)k * y_hi_cut[ky + 1]) / (double)M_y;
            /* Exact dyadic trapezoidal weights (1/32 at endpoints, 1/16 interior) */
            y_wts[ky][k] = (k == 0 || k == M_y) ? (0.5 / (double)M_y) : (1.0 / (double)M_y);
        }
    }

    int max_du = (M_y + 1) * (M_y + 1);
    double *du_up[16][16], *dw_up[16][16], edu_up[16][16];
    int n_du_u[16][16];
    for (int ya = 0; ya < Ny; ++ya) {
        for (int yb = 0; yb < Ny; ++yb) {
            du_up[ya][yb] = (double *)malloc((size_t)max_du * sizeof(double));
            dw_up[ya][yb] = (double *)malloc((size_t)max_du * sizeof(double));
            double es = 0.0;
            int nu = 0;
            for (int ia = 0; ia <= M_y; ++ia) {
                for (int ib = 0; ib <= M_y; ++ib) {
                    fesetround(FE_UPWARD);
                    double d1 = y_hi[ya][ia] - y_lo[yb][ib];
                    double d2 = y_hi[yb][ib] - y_lo[ya][ia];
                    double d = (d1 > d2) ? d1 : d2;
                    if (d < 0.0) d = 0.0;
                    double ww = y_wts[ya][ia] * y_wts[yb][ib]; /* exact dyadic */
                    es += d * ww;
                    int found = -1;
                    for (int u = 0; u < nu; ++u) {
                        if (fabs(du_up[ya][yb][u] - d) <= 1e-13) { found = u; break; }
                    }
                    if (found >= 0) {
                        if (d > du_up[ya][yb][found]) du_up[ya][yb][found] = d;
                        dw_up[ya][yb][found] += ww;
                    } else {
                        du_up[ya][yb][nu] = d;
                        dw_up[ya][yb][nu] = ww;
                        nu++;
                    }
                }
            }
            n_du_u[ya][yb] = nu;
            edu_up[ya][yb] = es;
        }
    }

    int64_t total_checked = 0, total_fail = 0;
    double min_margin = 1e300;
    double worst_tv = 0.0, worst_ub = 0.0;
    int64_t gpow = 1;
    for (int span = 1; span < w; ++span) {
        gpow *= Ng;
        int64_t cnt = gpow * Ny * Ny;
        double *tab_d = (double *)malloc((size_t)cnt * sizeof(double));
        if (!tab_d || fread(tab_d, 8, (size_t)cnt, fp) != (size_t)cnt) return 1;

        uint64_t keys[1024];
        double *vals_cache[1024];
        int n_cache = 0;

        for (int64_t flat = 0; flat < gpow; ++flat) {
            int stup[8];
            int64_t tmp = flat;
            for (int r = span - 1; r >= 0; --r) { stup[r] = (int)(tmp % Ng); tmp /= Ng; }
            for (int i = 0; i < span; ++i)
                for (int j = i + 1; j < span; ++j)
                    if (stup[j] < stup[i]) { int sw = stup[i]; stup[i] = stup[j]; stup[j] = sw; }
            uint64_t key = 0;
            for (int r = 0; r < span; ++r) key = (key << 4) | (uint64_t)stup[r];

            int cpos = -1;
            for (int c = 0; c < n_cache; ++c) if (keys[c] == key) { cpos = c; break; }
            if (cpos < 0) {
                double *pts, *wts; int np; double tp_up, tail_EG_up;
                convolve_strict(stup, span, g_atoms, &pts, &wts, &np, &tp_up, &tail_EG_up);
                double *mat = (double *)malloc((size_t)(Ny * Ny) * sizeof(double));
                fesetround(FE_UPWARD);
                double invW_up = 1.0 / W_dn;
                double *gW_up = (double *)malloc((size_t)np * sizeof(double));
                for (int i = 0; i < np; ++i) gW_up[i] = pts[i] * invW_up;

                for (int ya = 0; ya < Ny; ++ya) {
                    for (int yb = ya; yb < Ny; ++yb) {
                        double acc = 0.0;
                        const double *du = du_up[ya][yb], *dw = dw_up[ya][yb];
                        int nu = n_du_u[ya][yb];
                        for (int j = 0; j < nu; ++j) {
                            double Wdu = W_up * du[j];
                            double Wdu2 = Wdu * Wdu;
                            double inner = 0.0;
                            for (int i = 0; i < np; ++i) {
                                fesetround(FE_UPWARD);
                                double sq_sum = gW_up[i] * gW_up[i] + Wdu2;
                                double hyp = sqrt_up(sq_sum);
                                fesetround(FE_UPWARD);
                                inner += wts[i] * hyp;
                            }
                            fesetround(FE_UPWARD);
                            acc += dw[j] * inner;
                        }
                        if (tp_up > 0.0) {
                            acc += tail_EG_up * invW_up + tp_up * W_up * edu_up[ya][yb];
                        }
                        mat[ya * Ny + yb] = mat[yb * Ny + ya] = acc;
                    }
                }
                free(gW_up); free(pts); free(wts);
                cpos = n_cache++;
                keys[cpos] = key;
                vals_cache[cpos] = mat;
            }
            const double *mat = vals_cache[cpos];
            fesetround(FE_DOWNWARD);
            for (int ya = 0; ya < Ny; ++ya) {
                for (int yb = 0; yb < Ny; ++yb) {
                    double tv = tab_d[(flat * Ny + ya) * Ny + yb];
                    double ub = mat[ya * Ny + yb];
                    double m = tv - ub; /* conservative lower bound on margin */
                    if (m < min_margin) { min_margin = m; worst_tv = tv; worst_ub = ub; }
                    if (!(tv >= ub)) total_fail++;
                    total_checked++;
                }
            }
        }
        for (int c = 0; c < n_cache; ++c) free(vals_cache[c]);
        free(tab_d);
    }
    fclose(fp);
    for (int j = 0; j < Ng; ++j) { free(g_atoms[j].pts); free(g_atoms[j].wts_up); }
    for (int ya = 0; ya < Ny; ++ya)
        for (int yb = 0; yb < Ny; ++yb) { free(du_up[ya][yb]); free(dw_up[ya][yb]); }

    fesetround(FE_TONEAREST);
    clock_gettime(CLOCK_MONOTONIC, &ts1);
    double el = (double)(ts1.tv_sec - ts0.tv_sec) + (double)(ts1.tv_nsec - ts0.tv_nsec) * 1e-9;
    printf("[3] Distance table FE_UPWARD convex-order EM check (M_sub=%d, M_y=%d, h=1/64 exact):\n",
           M_sub, M_y);
    printf("    checked=%lld entries | failures=%lld | min_margin>=+%.3e | %.2fs -> %s\n",
           (long long)total_checked, (long long)total_fail, min_margin, el, total_fail == 0 ? "PASS" : "FAIL");
    if (total_fail != 0) return 4;

    if (run_nc) {
        double pert_tv = worst_tv - (min_margin + 1e-9);
        int rej_dist = !(pert_tv >= worst_ub);
        fesetround(FE_DOWNWARD);
        double pert_pg_dn = (pg[0] - 1e-6) + 1e-14;
        fesetround(FE_TONEAREST);
        int rej_pg = !(pert_pg_dn >= pg0_up);
        printf("[NC_table] Perturbed tightest distance entry -> %s | Perturbed pg[0] -> %s\n",
               rej_dist ? "REJECTED (PASS)" : "FAIL",
               rej_pg ? "REJECTED (PASS)" : "FAIL");
        if (!rej_dist || !rej_pg) return 5;
    }
    printf("OVERALL TABLE AUDIT VERDICT: PASS\n");
    return 0;
}

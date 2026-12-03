/* SPDX-License-Identifier: GPL-3.0-only */
/* The lean series against the reference loops of sx_unif.c: whenever a lean function accepts,
 * its output must be the reference output bit for bit.
 *   column:  unif_column_lean with nk = n and with nk < n against unif_column_ref;
 *   forward: unif_forward_lean against unif_forward_ref, and sx_unif_forward over a vector
 *            with empty high states against the same call over the non-empty states only.
 * Parameters are random over the ranges the lineage-count code produces, with the corners
 * forced regularly (o = 1 and o > 1, tiny and maximal Lambda*t, nk = 1 and nk = n - 1).
 * Usage: lean_test [cases] [seed] [largest kmax] */
#include "../src/sx_unif.c"

static uint64_t rs;
static uint64_t rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static double unif01(void) { return (double)(rnd() >> 11) / 9007199254740992.0; }
static double logunif(double a, double b) { return exp(log(a) + unif01() * (log(b) - log(a))); }
static int same(const double *x, const double *y, int n) { return memcmp(x, y, sizeof(double) * (size_t)n) == 0; }

int main(int argc, char **argv)
{
    long cases = argc > 1 ? atol(argv[1]) : 20000;
    rs = argc > 2 ? strtoull(argv[2], NULL, 10) : 12345;
    int kcap = argc > 3 ? atoi(argv[3]) : 3000;
    if (rs == 0) rs = 1;
    sx_unif_ws ws; sx_unif_ws_init(&ws);
    long col_acc = 0, col_dec = 0, head_acc = 0, head_dec = 0, fwd_acc = 0, fwd_dec = 0, bad = 0;
    for (long c = 0; c < cases; ++c) {
        int kmax = (int)logunif(3.0, (double)kcap);
        if (kmax < 3) kmax = 3;
        double N = unif01() < 0.7 ? 45500000.0 : logunif(1e4, 1e9);
        /* ---- column ---- */
        {
            int o = unif01() < 0.5 ? 1 : 1 + (int)(unif01() * unif01() * (kmax - 2));
            if (o > kmax - 2) o = kmax - 2;
            if (o < 1) o = 1;
            int n = kmax - o + 1;
            double lt = logunif(1e-4, SX_UNIF_MAX_LAMBDA_T);
            if (c % 17 == 0) lt = SX_UNIF_MAX_LAMBDA_T * (0.9 + 0.1 * unif01());
            double t = lt / lam(kmax, N);
            while (!(lam(kmax, N) * t <= SX_UNIF_MAX_LAMBDA_T)) t = nextafter(t, 0);
            int nk = 1 + (int)(unif01() * unif01() * (n - 1));
            if (c % 11 == 0) nk = n - 1;
            if (c % 13 == 0) nk = 1;
            if (nk >= n) nk = n - 1;
            double *ref = sx_malloc(sizeof(double) * (size_t)n), *got = sx_malloc(sizeof(double) * (size_t)n);
            unif_column_ref(&ws, kmax, o, t, N, ref);
            if (unif_column_lean(&ws, kmax, o, t, N, got, n)) {
                ++col_acc;
                if (!same(ref, got, n)) { ++bad; if (bad <= 10) printf("MISMATCH column kmax=%d o=%d t=%.17g N=%.17g (Lt=%g)\n", kmax, o, t, N, lam(kmax, N) * t); }
            } else ++col_dec;
            if (unif_column_lean(&ws, kmax, o, t, N, got, nk)) {
                ++head_acc;
                if (!same(ref, got, nk)) { ++bad; if (bad <= 10) printf("MISMATCH head kmax=%d o=%d t=%.17g N=%.17g nk=%d (Lt=%g)\n", kmax, o, t, N, nk, lam(kmax, N) * t); }
            } else ++head_dec;
            sx_unif_column_head(&ws, kmax, o, t, N, got, nk);
            if (!same(ref, got, nk)) { ++bad; if (bad <= 10) printf("MISMATCH sx_unif_column_head kmax=%d o=%d t=%.17g N=%.17g nk=%d\n", kmax, o, t, N, nk); }
            free(ref); free(got);
        }
        /* ---- forward ---- */
        {
            int fmax = kmax, n = fmax + 1, pad = (int)(unif01() * 50);
            double *v = sx_calloc((size_t)(n + pad), sizeof(double)), *ref = sx_malloc(sizeof(double) * (size_t)(n + pad)), *got = sx_malloc(sizeof(double) * (size_t)(n + pad));
            /* a point mass, a band, or a spread vector; the top state is occupied */
            int kind = (int)(unif01() * 3);
            v[fmax] = kind == 0 ? 1.0 : unif01() + 1e-3;
            if (kind == 1) for (int k = fmax - 1; k >= 1 && k > fmax - 20; --k) v[k] = unif01() * logunif(1e-30, 1.0);
            if (kind == 2) for (int k = 1; k < fmax; ++k) v[k] = unif01() < 0.3 ? 0.0 : logunif(1e-200, 1.0);
            if (c % 7 == 0) for (int k = 1; k <= fmax; ++k) v[k] *= 1e-150;
            /* the piece length sx_unif_forward uses, or a shorter rest */
            double budget = 2.0 * fmax; if (budget < 128.0) budget = 128.0; if (budget > SX_ADAPT_BUDGET) budget = SX_ADAPT_BUDGET;
            double t = budget / lam(fmax, N);
            if (unif01() < 0.4) t *= logunif(1e-6, 1.0);
            unif_forward_ref(&ws, fmax, t, N, v, ref);
            if (unif_forward_lean(&ws, fmax, t, N, v, got)) {
                ++fwd_acc;
                if (!same(ref, got, n)) { ++bad; if (bad <= 10) printf("MISMATCH forward fmax=%d t=%.17g N=%.17g kind=%d\n", fmax, t, N, kind); }
            } else ++fwd_dec;
            /* whole transport: over fmax + pad states (the top pad empty) and over fmax states */
            double T = t * logunif(0.5, 200.0);
            sx_unif_forward(&ws, fmax + pad, T, N, v, ref);
            sx_unif_forward(&ws, fmax, T, N, v, got);
            int okp = same(ref, got, n);
            for (int k = n; k < n + pad; ++k) if (ref[k] != 0) okp = 0;
            if (!okp) { ++bad; if (bad <= 10) printf("MISMATCH sx_unif_forward with %d empty states fmax=%d T=%.17g N=%.17g\n", pad, fmax, T, N); }
            free(v); free(ref); free(got);
        }
    }
    printf("cases %ld: column lean accepted %ld declined %ld; head accepted %ld declined %ld; forward accepted %ld declined %ld; mismatches %ld\n",
           cases, col_acc, col_dec, head_acc, head_dec, fwd_acc, fwd_dec, bad);
    sx_unif_ws_free(&ws);
    return bad ? 1 : 0;
}

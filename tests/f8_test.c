/* SPDX-License-Identifier: GPL-3.0-only */
/* sx_buf_put_f8 and sx_buf_put_int against printf("%.8f") and printf("%d"): the characters must be
 * the same for every value.  Values: random bit patterns (all exponents, both signs, subnormals),
 * branch-length-like magnitudes, the exact ties of the 8th decimal (odd multiples of 2^-9) and
 * their neighbours, carries into the next digit and the next integer, integers, powers of two
 * and of ten and their neighbours, the limits.
 * Usage: f8_test [size: millions of random values of each kind, default 20] [seed] */
#include "../src/sx_common.h"
#include <inttypes.h>

static uint64_t rs = 88172645463325252ULL;
static uint64_t rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static double unif01(void) { return (double)(rnd() >> 11) / 9007199254740992.0; }

static long n_checked = 0, n_bad = 0;
static sx_buf buf;

static void check(double x)
{
    char ref[512];
    snprintf(ref, sizeof ref, "%.8f", x);
    sx_buf_clear(&buf);
    sx_buf_put_f8(&buf, x);
    ++n_checked;
    if (strlen(ref) != buf.len || memcmp(ref, buf.data, buf.len) != 0 || buf.data[buf.len] != 0) {
        if (++n_bad <= 20) printf("MISMATCH %a: printf \"%s\", sx_buf_put_f8 \"%.*s\"\n", x, ref, (int)buf.len, buf.data);
    }
}
static void around(double x)
{
    double lo = x, hi = x;
    check(x); check(-x);
    for (int i = 0; i < 3; ++i) { lo = nextafter(lo, -INFINITY); hi = nextafter(hi, INFINITY); check(lo); check(hi); check(-lo); check(-hi); }
}

int main(int argc, char **argv)
{
    long millions = argc > 1 ? atol(argv[1]) : 20;
    if (argc > 2) rs = strtoull(argv[2], NULL, 10) | 1;
    sx_buf_init(&buf);
    /* the limits and the special values */
    double special[] = { 0.0, -0.0, DBL_MIN, DBL_TRUE_MIN, DBL_MAX, INFINITY, NAN, 0.5, 1.0, 1e-8, 5e-9, 4.999999999e-9, 1.5e-8, 2.5e-8,
                         9007199254740991.0, 9007199254740992.0, 9007199254740993.0, 4503599627370496.0, 4503599627370495.5, 1e15, 1e16, 1e17, 1e22, 123456789.123456789, 0.99999999, 0.999999995, 0.999999994999, 99999999.999999995 };
    for (size_t i = 0; i < sizeof special / sizeof *special; ++i) around(special[i]);
    /* powers of two and of ten */
    for (int e = -1080; e <= 1023; ++e) around(ldexp(1.0, e));
    for (int e = -30; e <= 30; ++e) around(pow(10.0, e));
    /* exact ties of the 8th decimal: odd multiples of 2^-9, small and large, and their neighbours */
    for (long k = 1; k < 2000001; k += 2) around((double)k / 512.0);
    for (long i = 0; i < millions * 100000L; ++i) { double k = (double)((rnd() >> 12) | 1); around(k / 512.0); }      /* up to 2^52 / 512 */
    /* multiples of 10^-8 and of half of it, as the nearest doubles */
    for (long i = 0; i < millions * 100000L; ++i) { double k = (double)(rnd() >> (12 + rnd() % 40)); around(k * 1e-8); around((k + 0.5) * 1e-8); around(k / 1e8); around((2 * k + 1) / 2e8); }
    /* carries: values that round up into the next digit, the next integer or the next power of ten */
    for (long i = 0; i < millions * 50000L; ++i) {
        double k = (double)(rnd() >> (20 + rnd() % 44));
        around(k + 0.999999995); around(k + 0.99999999); around(k - 5e-9); around(k + 0.5e-8);
        double p10 = pow(10.0, (double)(rnd() % 16));
        around(p10 - 5e-9); around(p10 - 1e-8); around(p10 * (1.0 - 5e-17));
        double d = (double)(rnd() % 100000000u) * 1e-8;      /* d.dddddddd then a 4, a 5 or a 6 */
        around(k + d + 4e-9); around(k + d + 5e-9); around(k + d + 6e-9);
    }
    /* subnormals and the smallest normal numbers */
    for (long i = 0; i < millions * 50000L; ++i) { uint64_t u = rnd() >> (12 + rnd() % 52); double x; memcpy(&x, &u, sizeof x); check(x); check(-x); u |= (uint64_t)(1 + rnd() % 3) << 52; memcpy(&x, &u, sizeof x); check(x); }
    /* integers */
    for (long i = 0; i < millions * 50000L; ++i) around((double)(rnd() >> (11 + rnd() % 52)));
    /* random bit patterns and branch-length-like magnitudes */
    for (long i = 0; i < millions * 1000000L; ++i) {
        uint64_t u = rnd(); double x; memcpy(&x, &u, sizeof x);
        check(x);
        check(exp(log(1e-14) + unif01() * (log(1e12) - log(1e-14))));
        check(unif01() * 100.0);
    }
    /* integers through "%d" */
    long ibad = 0;
    for (long i = 0; i < 5000000; ++i) {
        int v = i < 100000 ? (int)i - 50000 : (int)(rnd() >> (32 + rnd() % 32)) * ((rnd() & 1) ? 1 : -1);
        if (i == 100000) v = INT_MAX;
        if (i == 100001) v = INT_MIN;
        char ref[32]; snprintf(ref, sizeof ref, "%d", v);
        sx_buf_clear(&buf); sx_buf_put_int(&buf, v);
        if (strlen(ref) != buf.len || memcmp(ref, buf.data, buf.len) != 0) { if (++ibad <= 10) printf("MISMATCH %%d of %d: \"%.*s\"\n", v, (int)buf.len, buf.data); }
    }
    printf("%%.8f: %ld values, %ld mismatches; %%d: 5000000 values, %ld mismatches\n", n_checked, n_bad, ibad);
    return (n_bad || ibad) ? 1 : 0;
}

/* SPDX-License-Identifier: GPL-3.0-only */
/* The compat-mode MPFR sampler against its form in release 1.0.0: the sampled waiting time must
 * be the same double, bit for bit, for every input.  The release functions are kept below
 * unchanged (suffix _rel); the current ones keep the time-independent parts of the
 * distribution function across the evaluations of a root search and carry the coefficient of
 * mpfr_original_prob_coal from term to term.
 * Usage: compat_mpfr_test [cases] [seed] [largest number of lineages] */
#include "../src/sx_coal.c"

static double mpfr_original_prob_coal_rel(int i_lin, int o_lin, double bound_time, int Ne, int precision)
{
    mpfr_t sum, c, c_mult, n_sum, fact;
    int i = 0, j = 0;
    double sum_ret = 0;
    mpfr_inits2(precision, sum, c, c_mult, n_sum, fact, (mpfr_ptr)0);
    mpfr_set_si(sum, 0, MPFR_RNDN);
    for (i = o_lin; i <= i_lin; ++i) {
        mpfr_set_si(c, 1, MPFR_RNDN);
        for (j = 0; j < i; ++j) {
            mpfr_set_si(c_mult, (o_lin + j) * (i_lin - j), MPFR_RNDN);
            mpfr_div_si(c_mult, c_mult, i_lin + j, MPFR_RNDN);
            mpfr_mul(c, c, c_mult, MPFR_RNDN);
        }
        mpfr_set_si(n_sum, -i * (i - 1), MPFR_RNDN);
        mpfr_mul_d(n_sum, n_sum, bound_time, MPFR_RNDN);
        mpfr_div_si(n_sum, n_sum, 2 * Ne, MPFR_RNDN);
        mpfr_exp(n_sum, n_sum, MPFR_RNDN);
        mpfr_mul_si(n_sum, n_sum, 2 * i - 1, MPFR_RNDN);
        mpfr_mul(n_sum, n_sum, c, MPFR_RNDN);
        mpfr_fac_ui(fact, (unsigned long)(i - o_lin), MPFR_RNDN);
        mpfr_div(n_sum, n_sum, fact, MPFR_RNDN);
        mpfr_fac_ui(fact, (unsigned long)o_lin, MPFR_RNDN);
        mpfr_div(n_sum, n_sum, fact, MPFR_RNDN);
        mpfr_div_si(n_sum, n_sum, i + o_lin - 1, MPFR_RNDN);
        if ((i - o_lin) % 2 == 0) mpfr_add(sum, sum, n_sum, MPFR_RNDN);
        else mpfr_sub(sum, sum, n_sum, MPFR_RNDN);
    }
    sum_ret = mpfr_get_ld(sum, MPFR_RNDN);
    mpfr_clears(sum, c, c_mult, n_sum, fact, (mpfr_ptr)0);
    return sum_ret;
}


typedef struct {
    int i_lin, o_lin, pop_size, precision;
    int out_of_precision;
    double bound_time, density;
    mpfr_ptr lambda_i, lambda_o, initC, out_sum;
    /* temporaries (allocated once per chain) */
    mpfr_t lambda_k, sum, dif_lambdas, nsum, t2, Cx, C;
} mpfr_ctx_rel;

static double sample_cdf_mpfr_rel(double w_time, void *vctx)
{
    mpfr_ctx_rel *cx = vctx;
    double bound_time = cx->bound_time, density = cx->density, cprob = 0;
    int k = 0, k1 = 0, i_lin = cx->i_lin, o_lin = cx->o_lin, pop_size = cx->pop_size;
    k1 = o_lin - 1;
    if (w_time <= 0) return w_time - density;
    else if (w_time >= bound_time) return 1 - density + (w_time - bound_time);
    else {
        mpfr_set(cx->C, cx->initC, MPFR_RNDN);
        mpfr_mul_d(cx->sum, cx->lambda_o, bound_time, MPFR_RNDN);
        mpfr_exp(cx->sum, cx->sum, MPFR_RNDN);
        mpfr_mul(cx->sum, cx->sum, cx->C, MPFR_RNDN);
        mpfr_sub(cx->dif_lambdas, cx->lambda_i, cx->lambda_o, MPFR_RNDN);
        mpfr_div(cx->sum, cx->sum, cx->dif_lambdas, MPFR_RNDN);
        mpfr_mul_d(cx->t2, cx->dif_lambdas, w_time, MPFR_RNDN);
        mpfr_exp(cx->t2, cx->t2, MPFR_RNDN);
        mpfr_sub_si(cx->t2, cx->t2, 1, MPFR_RNDN);
        mpfr_mul(cx->sum, cx->sum, cx->t2, MPFR_RNDN);
        for (k = o_lin + 1; k < i_lin; ++k) {
            ++k1;
            mpfr_set_si(cx->lambda_k, -k * k1, MPFR_RNDN);
            mpfr_div_si(cx->lambda_k, cx->lambda_k, 2 * pop_size, MPFR_RNDN);
            mpfr_set_si(cx->Cx, (o_lin + k1) * (i_lin - 1 - k1), MPFR_RNDN);
            mpfr_div_si(cx->Cx, cx->Cx, i_lin - 1 + k1, MPFR_RNDN);
            mpfr_div_si(cx->Cx, cx->Cx, o_lin - k, MPFR_RNDN);
            mpfr_mul(cx->C, cx->C, cx->Cx, MPFR_RNDN);
            mpfr_mul_d(cx->nsum, cx->lambda_k, bound_time, MPFR_RNDN);
            mpfr_exp(cx->nsum, cx->nsum, MPFR_RNDN);
            mpfr_sub(cx->dif_lambdas, cx->lambda_i, cx->lambda_k, MPFR_RNDN);
            mpfr_mul_d(cx->t2, cx->dif_lambdas, w_time, MPFR_RNDN);
            mpfr_exp(cx->t2, cx->t2, MPFR_RNDN);
            mpfr_sub_si(cx->t2, cx->t2, 1, MPFR_RNDN);
            mpfr_mul(cx->nsum, cx->nsum, cx->t2, MPFR_RNDN);
            mpfr_div(cx->nsum, cx->nsum, cx->dif_lambdas, MPFR_RNDN);
            mpfr_mul_si(cx->nsum, cx->nsum, 2 * k - 1, MPFR_RNDN);
            mpfr_div_si(cx->nsum, cx->nsum, k1 + o_lin, MPFR_RNDN);
            mpfr_mul(cx->nsum, cx->nsum, cx->C, MPFR_RNDN);
            mpfr_add(cx->sum, cx->sum, cx->nsum, MPFR_RNDN);
        }
        mpfr_mul(cx->sum, cx->sum, cx->out_sum, MPFR_RNDN);
        cprob = mpfr_get_d(cx->sum, MPFR_RNDN);
        if (cprob > 1 || cprob < 0) {
            if (!sx_mpfr_rescue) sx_check(SX_UNEXPECTED_VALUE, "MPFR out of precision!!!! That options must be completely out of sense\n");
            cx->out_of_precision = 1;
        }
        return cprob - density;
    }
}

static double mpfr_sample_once_rel(int i_lin, int o_lin, double bound_time, int pop_size, double brent_epsilon, double density, int verbosity, int precision, int *out_of_precision)
{
    mpfr_t lambda_i, lambda_o, C0, Cx, out_sum, fact;
    int i = 0;
    double result = 0;
    mpfr_inits2(precision, lambda_i, lambda_o, C0, Cx, out_sum, fact, (mpfr_ptr)0);
    mpfr_set_si(lambda_i, -i_lin * (i_lin - 1), MPFR_RNDN);
    mpfr_set_si(lambda_o, -o_lin * (o_lin - 1), MPFR_RNDN);
    mpfr_div_si(lambda_i, lambda_i, 2 * pop_size, MPFR_RNDN);
    mpfr_div_si(lambda_o, lambda_o, 2 * pop_size, MPFR_RNDN);
    mpfr_set_si(C0, 1, MPFR_RNDN);
    for (i = 0; i < o_lin; ++i) {
        mpfr_set_si(Cx, (o_lin + i) * (i_lin - i - 1), MPFR_RNDN);
        mpfr_div_si(Cx, Cx, i_lin - 1 + i, MPFR_RNDN);
        mpfr_mul(C0, C0, Cx, MPFR_RNDN);
    }
    mpfr_set(out_sum, lambda_i, MPFR_RNDN);
    mpfr_div_d(out_sum, out_sum, mpfr_original_prob_coal_rel(i_lin, o_lin, bound_time, pop_size, precision), MPFR_RNDN);
    mpfr_fac_ui(fact, (unsigned long)o_lin, MPFR_RNDN);
    mpfr_div(out_sum, out_sum, fact, MPFR_RNDN);
    mpfr_mul_si(out_sum, out_sum, -1, MPFR_RNDN);

    mpfr_ctx_rel cx;
    cx.i_lin = i_lin; cx.o_lin = o_lin; cx.pop_size = pop_size; cx.precision = precision; cx.out_of_precision = 0;
    cx.bound_time = bound_time; cx.density = density;
    cx.lambda_i = lambda_i; cx.lambda_o = lambda_o; cx.initC = C0; cx.out_sum = out_sum;
    mpfr_inits2(precision, cx.lambda_k, cx.sum, cx.dif_lambdas, cx.t2, cx.Cx, cx.nsum, cx.C, (mpfr_ptr)0);
    long rc = brent_root(sample_cdf_mpfr_rel, &cx, 0.0, bound_time, (float)brent_epsilon, &result, verbosity);
    if (!cx.out_of_precision) sx_check(rc, "Error rooting the MPFRCDFCoalTimeFromXtoYLineages\n");
    *out_of_precision = cx.out_of_precision;
    mpfr_clears(cx.lambda_k, cx.sum, cx.dif_lambdas, cx.t2, cx.Cx, cx.nsum, cx.C, (mpfr_ptr)0);
    mpfr_clears(Cx, fact, lambda_i, lambda_o, C0, out_sum, (mpfr_ptr)0);
    return result;
}


static uint64_t rs = 88172645463325252ULL;
static uint64_t rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static double unif01(void) { return (double)(rnd() >> 11) / 9007199254740992.0; }

int main(int argc, char **argv)
{
    long cases = argc > 1 ? atol(argv[1]) : 2000;
    if (argc > 2) rs = strtoull(argv[2], NULL, 10) | 1;
    int imax = argc > 3 ? atoi(argv[3]) : 60;
    long bad = 0, oop = 0;
    sx_mpfr_rescue = 1;     /* out-of-precision cases return instead of stopping the program */
    for (long c = 0; c < cases; ++c) {
        int i_lin = 2 + (int)(unif01() * (imax - 1)), o_lin = 1 + (int)(unif01() * (i_lin - 1));
        int pop = (int)exp(log(1e3) + unif01() * (log(5e8) - log(1e3)));
        /* branch lengths from a small fraction of a coalescent unit to several units */
        double bound = 2.0 * pop * exp(log(1e-5) + unif01() * (log(3.0) - log(1e-5)));
        double u = unif01(); if (u <= 0) u = 0.5;
        int prec = (c % 9 == 0) ? 1024 : 512;
        int o1 = 0, o2 = 0;
        double x = mpfr_sample_once(i_lin, o_lin, bound, pop, 0.0001, u, 0, prec, &o1);
        double y = mpfr_sample_once_rel(i_lin, o_lin, bound, pop, 0.0001, u, 0, prec, &o2);
        double p = mpfr_original_prob_coal(i_lin, o_lin, bound, pop, prec), q = mpfr_original_prob_coal_rel(i_lin, o_lin, bound, pop, prec);
        if (o1 || o2) ++oop;
        if (o1 != o2 || memcmp(&x, &y, sizeof x) != 0 || memcmp(&p, &q, sizeof p) != 0) {
            if (++bad <= 10) printf("MISMATCH i=%d o=%d bound=%.17g pop=%d u=%.17g prec=%d: %a / %a, prob %a / %a\n", i_lin, o_lin, bound, pop, u, prec, x, y, p, q);
        }
    }
    printf("compat MPFR sampler: %ld cases (%ld out of precision in both), %ld mismatches\n", cases, oop, bad);
    return bad ? 1 : 0;
}

/* SPDX-License-Identifier: GPL-3.0-only */
#include "sx_common.h"

int MAX_IT = 10000;
int MAX_NAME = 100;
int MAX_LEAVES = 1000;
int NUM_BUFFER = 20;
int IO_BUFFER = 1000;
char TEST_CHAR = 7;
double FLOAT_PRECISION = 0.001;
int sx_verbosity = 1;

void sx_limits_from_env(void)
{
    const char *b;
    if ((b = getenv("SIMPHY_MAXIT")) != NULL) sscanf(b, "%u", (unsigned *)&MAX_IT);
    if ((b = getenv("SIMPHY_MAXNAME")) != NULL) sscanf(b, "%u", (unsigned *)&MAX_NAME);
    if ((b = getenv("SIMPHY_MAXLEAVES")) != NULL) sscanf(b, "%u", (unsigned *)&MAX_LEAVES);
    if ((b = getenv("SIMPHY_NUMBUFFER")) != NULL) sscanf(b, "%u", (unsigned *)&NUM_BUFFER);
    if ((b = getenv("SIMPHY_TESTCHAR")) != NULL) sscanf(b, "%c", &TEST_CHAR);
    if ((b = getenv("SIMPHY_IOBUFFER")) != NULL) sscanf(b, "%u", (unsigned *)&IO_BUFFER);
    if ((b = getenv("SIMPHY_FLOATPREC")) != NULL) sscanf(b, "%lf", &FLOAT_PRECISION);
}

void sx_check(long code, const char *msg)
{
    const char *m = msg ? msg : "";
    switch (code) {
    case SX_NO_ERROR:
        return;
    case SX_MEM_ERROR:
        fprintf(stderr, "\nDynamic memory error %s\n", m); break;
    case SX_IO_ERROR:
        fprintf(stderr, "\nIO_error %s\n", m); break;
    case SX_LOOP_ERROR:
        fprintf(stderr, "\nError: Infinite loop %s\n", m); break;
    case SX_SETTINGS_ERROR:
        fprintf(stderr, "\nSettings error: %s\nExecute simphy-x with the option -h in order to print the usage information\n", m); break;
    case SX_UNEXPECTED_VALUE:
        fprintf(stderr, "\nError: Unexpected value has been reached %s\n", m); break;
    case SX_DB_ERROR:
        fprintf(stderr, "\nError with the DB manipulation %s\n", m); break;
    case SX_TERMINATE_NOERROR:
        fflush(stdout); exit(EXIT_SUCCESS);
    default:
        return; /* pointer-like values: no error */
    }
    fflush(stdout);
    fflush(stderr);
    exit(EXIT_FAILURE);
}

void sx_fatal(const char *fmt, ...)
{
    va_list ap;
    va_start(ap, fmt);
    fputc('\n', stderr);
    vfprintf(stderr, fmt, ap);
    fputc('\n', stderr);
    va_end(ap);
    fflush(stdout);
    fflush(stderr);
    exit(EXIT_FAILURE);
}

void *sx_malloc(size_t n)
{
    void *p = malloc(n ? n : 1);
    if (!p) sx_fatal("Dynamic memory error (malloc %zu bytes)", n);
    return p;
}
void *sx_calloc(size_t n, size_t sz)
{
    void *p = calloc(n ? n : 1, sz ? sz : 1);
    if (!p) sx_fatal("Dynamic memory error (calloc %zu x %zu bytes)", n, sz);
    return p;
}
void *sx_realloc(void *p, size_t n)
{
    void *q = realloc(p, n ? n : 1);
    if (!q) sx_fatal("Dynamic memory error (realloc %zu bytes)", n);
    return q;
}

long sx_count_intdigits(long val, int sign)
{
    long d = 1, c;
    if (val >= 0) for (c = 10; c <= val; c *= 10) d++;
    else for (c = -10; c >= val; c *= 10) d++;
    return (sign && c < 0) ? ++d : d;
}

/* ---- buffer ---- */
void sx_buf_init(sx_buf *b) { b->data = NULL; b->len = b->cap = 0; }
void sx_buf_free(sx_buf *b) { free(b->data); b->data = NULL; b->len = b->cap = 0; }
void sx_buf_clear(sx_buf *b) { b->len = 0; }
void sx_buf_shrink(sx_buf *b) { if (b->data && b->cap > b->len + 1) { b->data = sx_realloc(b->data, b->len + 1); b->cap = b->len + 1; } }
void sx_buf_reserve(sx_buf *b, size_t extra)
{
    if (b->len + extra + 1 > b->cap) {
        size_t nc = b->cap ? b->cap : 4096;
        while (nc < b->len + extra + 1) nc *= 2;
        b->data = sx_realloc(b->data, nc);
        b->cap = nc;
    }
}
void sx_buf_putc(sx_buf *b, char c)
{
    sx_buf_reserve(b, 1);
    b->data[b->len++] = c;
    b->data[b->len] = 0;
}
void sx_buf_puts(sx_buf *b, const char *s)
{
    size_t n = strlen(s);
    sx_buf_reserve(b, n);
    memcpy(b->data + b->len, s, n);
    b->len += n;
    b->data[b->len] = 0;
}
void sx_buf_printf(sx_buf *b, const char *fmt, ...)
{
    va_list ap;
    va_start(ap, fmt);
    sx_buf_reserve(b, 64);
    int n = vsnprintf(b->data + b->len, b->cap - b->len, fmt, ap);
    va_end(ap);
    if (n < 0) sx_fatal("vsnprintf failure");
    if ((size_t)n >= b->cap - b->len) {
        sx_buf_reserve(b, (size_t)n + 1);
        va_start(ap, fmt);
        vsnprintf(b->data + b->len, b->cap - b->len, fmt, ap);
        va_end(ap);
    }
    b->len += (size_t)n;
}
void sx_buf_put_int(sx_buf *b, int v)
{
    char t[16]; int n = 0;
    unsigned u = v < 0 ? 0u - (unsigned)v : (unsigned)v;
    do { t[n++] = (char)('0' + u % 10); u /= 10; } while (u);
    sx_buf_reserve(b, (size_t)n + 1);
    if (v < 0) b->data[b->len++] = '-';
    while (n) b->data[b->len++] = t[--n];
    b->data[b->len] = 0;
}

/* printf("%.8f") writes the exact value of the double rounded to 8 decimals, ties to even.  For
 * |x| < 2^53 that rounding is done here in integers: x = m * 2^-s with m < 2^53, so
 * x * 10^8 = m * 10^8 / 2^s with m * 10^8 < 2^80, and the quotient is rounded on the exact
 * remainder.  Most of the time of writing a tree went into printf's general conversion.
 * tests/f8_test.c compares the two on every kind of value. */
void sx_buf_put_f8(sx_buf *b, double x)
{
    double a = fabs(x);
    if (!(a < 9007199254740992.0)) { sx_buf_printf(b, "%.8f", x); return; }   /* 2^53 and above, infinities, NaN */
    int e;
    double fr = frexp(a, &e);                       /* a = fr * 2^e with fr in [0.5, 1), or a = 0 */
    uint64_t m = (uint64_t)ldexp(fr, 53);           /* a = m * 2^(e - 53) */
    int s = 53 - e;                                 /* >= 0 because a < 2^53 */
    unsigned __int128 p = (unsigned __int128)m * 100000000u, q;
    if (s == 0) q = p;
    else if (s > 100) q = 0;                        /* p < 2^80 is below half of 2^s */
    else {
        unsigned __int128 half = (unsigned __int128)1 << (s - 1), rem = p & ((half << 1) - 1);
        q = p >> s;
        if (rem > half || (rem == half && (q & 1))) ++q;
    }
    uint64_t ip = (uint64_t)(q / 100000000u), fp = (uint64_t)(q % 100000000u);
    char t[24]; int n = 0;
    do { t[n++] = (char)('0' + ip % 10); ip /= 10; } while (ip);
    sx_buf_reserve(b, (size_t)n + 11);
    if (signbit(x)) b->data[b->len++] = '-';
    while (n) b->data[b->len++] = t[--n];
    b->data[b->len++] = '.';
    for (int i = 7; i >= 0; --i) { b->data[b->len + (size_t)i] = (char)('0' + fp % 10); fp /= 10; }
    b->len += 8;
    b->data[b->len] = 0;
}

int sx_buf_write_file(const sx_buf *b, const char *path)
{
    FILE *f = fopen(path, "w");
    if (!f) return SX_IO_ERROR;
    if (b->len && fwrite(b->data, 1, b->len, f) != b->len) { fclose(f); return SX_IO_ERROR; }
    fclose(f);
    return SX_NO_ERROR;
}
int sx_buf_append_file(const sx_buf *b, FILE *f)
{
    if (b->len && fwrite(b->data, 1, b->len, f) != b->len) return SX_IO_ERROR;
    return SX_NO_ERROR;
}

static __thread sx_buf *out_capture = NULL;
void sx_out_capture(sx_buf *b) { out_capture = b; }
sx_buf *sx_out_current(void) { return out_capture; }
void sx_out(const char *fmt, ...)
{
    va_list ap;
    va_start(ap, fmt);
    if (out_capture) {
        va_list ap2; va_copy(ap2, ap);
        sx_buf_reserve(out_capture, 256);
        int n = vsnprintf(out_capture->data + out_capture->len, out_capture->cap - out_capture->len, fmt, ap);
        if (n >= 0 && (size_t)n >= out_capture->cap - out_capture->len) {
            sx_buf_reserve(out_capture, (size_t)n + 1);
            n = vsnprintf(out_capture->data + out_capture->len, out_capture->cap - out_capture->len, fmt, ap2);
        }
        va_end(ap2);
        if (n > 0) out_capture->len += (size_t)n;
    } else {
        vprintf(fmt, ap);
    }
    va_end(ap);
}

void sx_buf_append_nonl(sx_buf *dst, const sx_buf *src)
{
    size_t n = src->len;
    while (n > 0 && src->data[n - 1] == '\n') --n;
    sx_buf_reserve(dst, n);
    memcpy(dst->data + dst->len, src->data, n);
    dst->len += n; dst->data[dst->len] = 0;
}

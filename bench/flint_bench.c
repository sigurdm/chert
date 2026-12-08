/* SPDX-License-Identifier: MIT OR Apache-2.0 */
/*
 * Black-box reference FLINT 3.1.3 benchmark driver (paired with `bench/chert_bench.zig`).
 * Uses ONLY documented public FLINT C APIs; never shipped with or linked into `chert`.
 */
#define _POSIX_C_SOURCE 200809L

#include <flint/flint.h>
#include <flint/fmpq.h>
#include <flint/fmpq_mat.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>
#include <flint/fmpz_mpoly.h>
#include <flint/fmpz_mpoly_factor.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_factor.h>
#include <flint/nmod.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_factor.h>
#include <flint/ulong_extras.h>

#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef struct {
    uint64_t state;
} BenchRng;

static uint64_t rng_next_u64(BenchRng *r) {
    r->state = r->state * UINT64_C(6364136223846793005) + UINT64_C(1442695040888963407);
    return r->state;
}

static int64_t rng_next_i64_range(BenchRng *r, int64_t bound) {
    uint64_t span = (uint64_t)(2 * bound + 1);
    return (int64_t)((rng_next_u64(r) >> 17) % span) - bound;
}

static int should_run(const char *filter, const char *name) {
    if (!filter) return 1;
    return strstr(name, filter) != NULL;
}

static int64_t now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (int64_t)ts.tv_sec * INT64_C(1000000000) + (int64_t)ts.tv_nsec;
}

static int cmp_i64(const void *a, const void *b) {
    int64_t x = *(const int64_t *)a;
    int64_t y = *(const int64_t *)b;
    return (x > y) - (x < y);
}

static void emit_bench(const char *name, int64_t *times_ns, size_t n, uint64_t checksum) {
    qsort(times_ns, n, sizeof(int64_t), cmp_i64);
    double med_us = (double)times_ns[n / 2] / 1000.0;
    printf("BENCH %s %.2f %" PRIu64 "\n", name, med_us, checksum);
    fflush(stdout);
}

static uint64_t fmpz_mod_p(const fmpz_t x) {
    return (uint64_t)fmpz_fdiv_ui(x, 1000000007UL);
}

static uint64_t nmod_poly_hash(const nmod_poly_t p) {
    slong len = nmod_poly_length(p);
    uint64_t h = (uint64_t)len;
    for (slong i = 0; i < len; i++) {
        h = h * UINT64_C(1099511628211) ^ (uint64_t)nmod_poly_get_coeff_ui(p, i);
    }
    return h;
}

static uint64_t fmpz_poly_hash(const fmpz_poly_t p) {
    slong len = fmpz_poly_length(p);
    uint64_t h = (uint64_t)len;
    fmpz_t c;
    fmpz_init(c);
    for (slong i = 0; i < len; i++) {
        fmpz_poly_get_coeff_fmpz(c, p, i);
        h = h * UINT64_C(1099511628211) ^ fmpz_mod_p(c);
    }
    fmpz_clear(c);
    return h;
}

static uint64_t fmpq_poly_hash(const fmpq_poly_t p) {
    slong len = fmpq_poly_length(p);
    uint64_t h = (uint64_t)len;
    fmpz_t c;
    fmpz_init(c);
    for (slong i = 0; i < len; i++) {
        fmpq_poly_get_coeff_fmpz(c, p, i);
        h = h * UINT64_C(1099511628211) ^ fmpz_mod_p(c);
    }
    fmpz_clear(c);
    uint64_t dv = fmpz_mod_p(fmpq_poly_denref(p));
    return h * UINT64_C(1099511628211) ^ dv;
}

static uint64_t fmpz_mpoly_hash(const fmpz_mpoly_t p, const fmpz_mpoly_ctx_t ctx, slong nv) {
    slong len = fmpz_mpoly_length(p, ctx);
    uint64_t h = (uint64_t)len;
    ulong exps[8];
    fmpz_t c;
    fmpz_init(c);
    for (slong t = 0; t < len; t++) {
        fmpz_mpoly_get_term_coeff_fmpz(c, p, t, ctx);
        fmpz_mpoly_get_term_exp_ui(exps, p, t, ctx);
        h = h * UINT64_C(1099511628211) ^ fmpz_mod_p(c);
        for (slong v = 0; v < nv; v++) h = h * UINT64_C(1099511628211) ^ (uint64_t)exps[v];
    }
    fmpz_clear(c);
    return h;
}

static uint64_t nmod_mat_hash(const nmod_mat_t m) {
    slong nr = nmod_mat_nrows(m);
    slong nc = nmod_mat_ncols(m);
    uint64_t h = (uint64_t)nr * UINT64_C(31) + (uint64_t)nc;
    for (slong r = 0; r < nr; r++) {
        for (slong c = 0; c < nc; c++) {
            h = h * UINT64_C(1099511628211) ^ (uint64_t)nmod_mat_get_entry(m, r, c);
        }
    }
    return h;
}

static uint64_t fmpz_mat_hash(const fmpz_mat_t m) {
    slong nr = fmpz_mat_nrows(m);
    slong nc = fmpz_mat_ncols(m);
    uint64_t h = (uint64_t)nr * UINT64_C(31) + (uint64_t)nc;
    for (slong r = 0; r < nr; r++) {
        for (slong c = 0; c < nc; c++) {
            h = h * UINT64_C(1099511628211) ^ fmpz_mod_p(fmpz_mat_entry(m, r, c));
        }
    }
    return h;
}

static void make_big_int(fmpz_t out, BenchRng *rng, size_t nchunks60) {
    fmpz_zero(out);
    int neg = (int)(rng_next_u64(rng) & 1);
    fmpz_t tmp;
    fmpz_init(tmp);
    for (size_t i = 0; i < nchunks60; i++) {
        fmpz_mul_2exp(out, out, 60);
        uint64_t limb = (rng_next_u64(rng) >> 4) | UINT64_C(1);
        fmpz_set_ui(tmp, (ulong)limb);
        fmpz_add(out, out, tmp);
    }
    if (neg) fmpz_neg(out, out);
    fmpz_clear(tmp);
}

static void add_mpoly_terms(fmpz_mpoly_t out, const fmpz_mpoly_ctx_t ctx, slong nv,
                            const int64_t *cs, const uint32_t *es, size_t nterms) {
    fmpz_mpoly_zero(out, ctx);
    fmpz_mpoly_t term;
    fmpz_mpoly_init(term, ctx);
    fmpz_t c;
    fmpz_init(c);
    ulong exps[8];
    for (size_t i = 0; i < nterms; i++) {
        if (cs[i] == 0) continue;
        fmpz_set_si(c, (slong)cs[i]);
        for (slong v = 0; v < nv; v++) exps[v] = (ulong)es[i * (size_t)nv + (size_t)v];
        fmpz_mpoly_set_coeff_fmpz_ui(term, c, exps, ctx);
        fmpz_mpoly_add(out, out, term, ctx);
        fmpz_mpoly_zero(term, ctx);
    }
    fmpz_clear(c);
    fmpz_mpoly_clear(term, ctx);
}

int main(int argc, char **argv) {
    const char *filter = NULL;
    for (int i = 1; i < argc; i++) {
        if (strncmp(argv[i], "--filter=", 9) == 0) {
            filter = argv[i] + 9;
        }
    }

    const ulong prime_p = UINT64_C(1152921504606846883);

    /* =========================================================================
     * Layer 0: Ground Rings & Primes
     * ========================================================================= */
    if (should_run(filter, "int_mul_small")) {
        const size_t N = 500;
        BenchRng rng = {101};
        fmpz_t as[500], bs[500], out;
        fmpz_init(out);
        for (size_t i = 0; i < N; i++) {
            fmpz_init(as[i]);
            fmpz_init(bs[i]);
            fmpz_set_si(as[i], (slong)rng_next_i64_range(&rng, INT64_C(1000000000000)));
            fmpz_set_si(bs[i], (slong)rng_next_i64_range(&rng, INT64_C(1000000000000)));
        }
        int64_t times[15];
        uint64_t chk = 0;
        for (size_t it = 0; it < 16; it++) {
            uint64_t h = 0;
            int64_t t0 = now_ns();
            for (size_t i = 0; i < N; i++) {
                fmpz_mul(out, as[i], bs[i]);
                h = h * UINT64_C(1099511628211) ^ fmpz_mod_p(out);
            }
            int64_t t1 = now_ns();
            chk = h;
            if (it > 0) times[it - 1] = t1 - t0;
        }
        emit_bench("int_mul_small", times, 15, chk);
        for (size_t i = 0; i < N; i++) {
            fmpz_clear(as[i]);
            fmpz_clear(bs[i]);
        }
        fmpz_clear(out);
    }

    {
        const size_t chunks_arr[2] = {4, 34};
        const size_t count_arr[2] = {200, 50};
        const char *names[2] = {"int_mul_256b", "int_mul_2048b"};
        const size_t iters_arr[2] = {11, 11};
        for (int k = 0; k < 2; k++) {
            if (!should_run(filter, names[k])) continue;
            BenchRng rng = {120 + chunks_arr[k]};
            size_t cnt = count_arr[k];
            fmpz_t *as = (fmpz_t *)malloc(cnt * sizeof(fmpz_t));
            fmpz_t *bs = (fmpz_t *)malloc(cnt * sizeof(fmpz_t));
            for (size_t i = 0; i < cnt; i++) {
                fmpz_init(as[i]);
                fmpz_init(bs[i]);
                make_big_int(as[i], &rng, chunks_arr[k]);
                make_big_int(bs[i], &rng, chunks_arr[k]);
            }
            fmpz_t out;
            fmpz_init(out);
            int64_t times[16];
            uint64_t chk = 0;
            for (size_t it = 0; it <= iters_arr[k]; it++) {
                uint64_t h = 0;
                int64_t t0 = now_ns();
                for (size_t i = 0; i < cnt; i++) {
                    fmpz_mul(out, as[i], bs[i]);
                    h = h * UINT64_C(1099511628211) ^ fmpz_mod_p(out);
                }
                int64_t t1 = now_ns();
                chk = h;
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench(names[k], times, iters_arr[k], chk);
            for (size_t i = 0; i < cnt; i++) {
                fmpz_clear(as[i]);
                fmpz_clear(bs[i]);
            }
            free(as);
            free(bs);
            fmpz_clear(out);
        }
    }

    if (should_run(filter, "int_gcd_small")) {
        const size_t N = 500;
        BenchRng rng = {141};
        fmpz_t as[500], bs[500], out;
        fmpz_init(out);
        for (size_t i = 0; i < N; i++) {
            fmpz_init(as[i]);
            fmpz_init(bs[i]);
            fmpz_set_si(as[i], (slong)rng_next_i64_range(&rng, INT64_C(1000000000000000)));
            fmpz_set_si(bs[i], (slong)rng_next_i64_range(&rng, INT64_C(1000000000000000)));
        }
        int64_t times[11];
        uint64_t chk = 0;
        for (size_t it = 0; it < 12; it++) {
            uint64_t h = 0;
            int64_t t0 = now_ns();
            for (size_t i = 0; i < N; i++) {
                fmpz_gcd(out, as[i], bs[i]);
                h = h * UINT64_C(1099511628211) ^ fmpz_mod_p(out);
            }
            int64_t t1 = now_ns();
            chk = h;
            if (it > 0) times[it - 1] = t1 - t0;
        }
        emit_bench("int_gcd_small", times, 11, chk);
        for (size_t i = 0; i < N; i++) {
            fmpz_clear(as[i]);
            fmpz_clear(bs[i]);
        }
        fmpz_clear(out);
    }

    if (should_run(filter, "int_gcd_512b")) {
        const size_t N = 100;
        BenchRng rng = {151};
        fmpz_t as[100], bs[100], out;
        fmpz_init(out);
        for (size_t i = 0; i < N; i++) {
            fmpz_init(as[i]);
            fmpz_init(bs[i]);
            make_big_int(as[i], &rng, 9);
            make_big_int(bs[i], &rng, 9);
        }
        int64_t times[11];
        uint64_t chk = 0;
        for (size_t it = 0; it < 12; it++) {
            uint64_t h = 0;
            int64_t t0 = now_ns();
            for (size_t i = 0; i < N; i++) {
                fmpz_gcd(out, as[i], bs[i]);
                h = h * UINT64_C(1099511628211) ^ fmpz_mod_p(out);
            }
            int64_t t1 = now_ns();
            chk = h;
            if (it > 0) times[it - 1] = t1 - t0;
        }
        emit_bench("int_gcd_512b", times, 11, chk);
        for (size_t i = 0; i < N; i++) {
            fmpz_clear(as[i]);
            fmpz_clear(bs[i]);
        }
        fmpz_clear(out);
    }

    if (should_run(filter, "rat_add_small") || should_run(filter, "rat_mul_small")) {
        const size_t N = 500;
        BenchRng rng = {161};
        fmpq_t as[500], bs[500], out;
        fmpq_init(out);
        for (size_t i = 0; i < N; i++) {
            fmpq_init(as[i]);
            fmpq_init(bs[i]);
            int64_t na = rng_next_i64_range(&rng, 1000000);
            uint64_t da = (rng_next_u64(&rng) >> 17) % 1000000 + 1;
            int64_t nb = rng_next_i64_range(&rng, 1000000);
            uint64_t db = (rng_next_u64(&rng) >> 17) % 1000000 + 1;
            fmpq_set_si(as[i], (slong)na, (ulong)da);
            fmpq_set_si(bs[i], (slong)nb, (ulong)db);
        }
        int64_t times[11];
        uint64_t chk = 0;
        if (should_run(filter, "rat_add_small")) {
            for (size_t it = 0; it < 12; it++) {
                uint64_t h = 0;
                int64_t t0 = now_ns();
                for (size_t i = 0; i < N; i++) {
                    fmpq_add(out, as[i], bs[i]);
                    h = h * UINT64_C(1099511628211) ^ fmpz_mod_p(fmpq_numref(out)) ^ fmpz_mod_p(fmpq_denref(out));
                }
                int64_t t1 = now_ns();
                chk = h;
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench("rat_add_small", times, 11, chk);
        }
        if (should_run(filter, "rat_mul_small")) {
            for (size_t it = 0; it < 12; it++) {
                uint64_t h = 0;
                int64_t t0 = now_ns();
                for (size_t i = 0; i < N; i++) {
                    fmpq_mul(out, as[i], bs[i]);
                    h = h * UINT64_C(1099511628211) ^ fmpz_mod_p(fmpq_numref(out)) ^ fmpz_mod_p(fmpq_denref(out));
                }
                int64_t t1 = now_ns();
                chk = h;
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench("rat_mul_small", times, 11, chk);
        }
        for (size_t i = 0; i < N; i++) {
            fmpq_clear(as[i]);
            fmpq_clear(bs[i]);
        }
        fmpq_clear(out);
    }

    if (should_run(filter, "primes_is_prime_60b")) {
        const size_t N = 200;
        BenchRng rng = {171};
        uint64_t vals[200];
        for (size_t i = 0; i < N; i++) vals[i] = ((rng_next_u64(&rng) >> 4) | (UINT64_C(1) << 59)) | 1;
        int64_t times[11];
        uint64_t chk = 0;
        for (size_t it = 0; it < 12; it++) {
            uint64_t h = 0;
            int64_t t0 = now_ns();
            for (size_t idx = 0; idx < N; idx++) {
                if (n_is_prime(vals[idx])) h = h * UINT64_C(1099511628211) ^ (uint64_t)(idx + 1);
            }
            int64_t t1 = now_ns();
            chk = h;
            if (it > 0) times[it - 1] = t1 - t0;
        }
        emit_bench("primes_is_prime_60b", times, 11, chk);
    }

    /* =========================================================================
     * Layer 1A: Modular Polynomials (nmod_poly)
     * ========================================================================= */
    {
        const size_t degs[5] = {16, 64, 256, 1024, 4096};
        const char *names[5] = {"pmod_mul_16", "pmod_mul_64", "pmod_mul_256", "pmod_mul_1024", "pmod_mul_4096"};
        const size_t iters[5] = {31, 25, 15, 9, 5};
        for (int k = 0; k < 5; k++) {
            if (!should_run(filter, names[k])) continue;
            BenchRng rng = {1001 + degs[k]};
            nmod_poly_t a, b, prod;
            nmod_poly_init(a, prime_p);
            nmod_poly_init(b, prime_p);
            nmod_poly_init(prod, prime_p);
            for (size_t i = 0; i <= degs[k]; i++) {
                nmod_poly_set_coeff_ui(a, (slong)i, rng_next_u64(&rng) % prime_p);
                nmod_poly_set_coeff_ui(b, (slong)i, rng_next_u64(&rng) % prime_p);
            }
            int64_t times[32];
            uint64_t chk = 0;
            for (size_t it = 0; it <= iters[k]; it++) {
                int64_t t0 = now_ns();
                nmod_poly_mul(prod, a, b);
                int64_t t1 = now_ns();
                chk = nmod_poly_hash(prod);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench(names[k], times, iters[k], chk);
            nmod_poly_clear(a);
            nmod_poly_clear(b);
            nmod_poly_clear(prod);
        }
    }

    {
        const size_t degs[3] = {64, 256, 1024};
        const char *names[3] = {"pmod_divrem_64", "pmod_divrem_256", "pmod_divrem_1024"};
        const size_t iters[3] = {21, 11, 7};
        for (int k = 0; k < 3; k++) {
            if (!should_run(filter, names[k])) continue;
            BenchRng rng = {1501 + degs[k]};
            nmod_poly_t a, b, q, r;
            nmod_poly_init(a, prime_p);
            nmod_poly_init(b, prime_p);
            nmod_poly_init(q, prime_p);
            nmod_poly_init(r, prime_p);
            for (size_t i = 0; i <= 2 * degs[k]; i++) nmod_poly_set_coeff_ui(a, (slong)i, rng_next_u64(&rng) % prime_p);
            for (size_t i = 0; i <= degs[k]; i++) nmod_poly_set_coeff_ui(b, (slong)i, rng_next_u64(&rng) % prime_p);
            if (nmod_poly_get_coeff_ui(b, (slong)degs[k]) == 0) nmod_poly_set_coeff_ui(b, (slong)degs[k], 1);
            int64_t times[32];
            uint64_t chk = 0;
            for (size_t it = 0; it <= iters[k]; it++) {
                int64_t t0 = now_ns();
                nmod_poly_divrem(q, r, a, b);
                int64_t t1 = now_ns();
                chk = nmod_poly_hash(q) ^ (nmod_poly_hash(r) * UINT64_C(1099511628211));
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench(names[k], times, iters[k], chk);
            nmod_poly_clear(a);
            nmod_poly_clear(b);
            nmod_poly_clear(q);
            nmod_poly_clear(r);
        }
    }

    {
        const size_t halfs[3] = {16, 64, 256};
        const char *names[3] = {"pmod_gcd_32", "pmod_gcd_128", "pmod_gcd_512"};
        const size_t iters[3] = {21, 11, 5};
        for (int k = 0; k < 3; k++) {
            if (!should_run(filter, names[k])) continue;
            uint64_t seed = (halfs[k] == 64) ? 2001 : (2001 + halfs[k]);
            BenchRng rng = {seed};
            nmod_poly_t g0, a0, b0, a, b, g;
            nmod_poly_init(g0, prime_p);
            nmod_poly_init(a0, prime_p);
            nmod_poly_init(b0, prime_p);
            nmod_poly_init(a, prime_p);
            nmod_poly_init(b, prime_p);
            nmod_poly_init(g, prime_p);
            for (slong i = 0; i <= (slong)halfs[k]; i++) {
                nmod_poly_set_coeff_ui(g0, i, rng_next_u64(&rng) % prime_p);
                nmod_poly_set_coeff_ui(a0, i, rng_next_u64(&rng) % prime_p);
                nmod_poly_set_coeff_ui(b0, i, rng_next_u64(&rng) % prime_p);
            }
            nmod_poly_mul(a, a0, g0);
            nmod_poly_mul(b, b0, g0);
            int64_t times[32];
            uint64_t chk = 0;
            for (size_t it = 0; it <= iters[k]; it++) {
                int64_t t0 = now_ns();
                nmod_poly_gcd(g, a, b);
                int64_t t1 = now_ns();
                chk = nmod_poly_hash(g);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench(names[k], times, iters[k], chk);
            nmod_poly_clear(g0);
            nmod_poly_clear(a0);
            nmod_poly_clear(b0);
            nmod_poly_clear(a);
            nmod_poly_clear(b);
            nmod_poly_clear(g);
        }
    }

    {
        const size_t degs[2] = {64, 256};
        const char *names[2] = {"pmod_gcdext_64", "pmod_gcdext_256"};
        const size_t iters[2] = {15, 7};
        for (int k = 0; k < 2; k++) {
            if (!should_run(filter, names[k])) continue;
            BenchRng rng = {2401 + degs[k]};
            nmod_poly_t a, b, g, s, t;
            nmod_poly_init(a, prime_p);
            nmod_poly_init(b, prime_p);
            nmod_poly_init(g, prime_p);
            nmod_poly_init(s, prime_p);
            nmod_poly_init(t, prime_p);
            for (size_t i = 0; i <= degs[k]; i++) {
                nmod_poly_set_coeff_ui(a, (slong)i, rng_next_u64(&rng) % prime_p);
                nmod_poly_set_coeff_ui(b, (slong)i, rng_next_u64(&rng) % prime_p);
            }
            int64_t times[20];
            uint64_t chk = 0;
            for (size_t it = 0; it <= iters[k]; it++) {
                int64_t t0 = now_ns();
                nmod_poly_xgcd(g, s, t, a, b);
                int64_t t1 = now_ns();
                chk = nmod_poly_hash(g) ^ (nmod_poly_hash(s) * UINT64_C(1099511628211)) ^ (nmod_poly_hash(t) * UINT64_C(31));
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench(names[k], times, iters[k], chk);
            nmod_poly_clear(a);
            nmod_poly_clear(b);
            nmod_poly_clear(g);
            nmod_poly_clear(s);
            nmod_poly_clear(t);
        }
    }

    {
        const size_t degs[2] = {32, 128};
        const char *names[2] = {"pmod_resultant_32", "pmod_resultant_128"};
        const size_t iters[2] = {21, 9};
        for (int k = 0; k < 2; k++) {
            if (!should_run(filter, names[k])) continue;
            BenchRng rng = {2701 + degs[k]};
            nmod_poly_t a, b;
            nmod_poly_init(a, prime_p);
            nmod_poly_init(b, prime_p);
            for (size_t i = 0; i <= degs[k]; i++) {
                nmod_poly_set_coeff_ui(a, (slong)i, rng_next_u64(&rng) % prime_p);
                nmod_poly_set_coeff_ui(b, (slong)i, rng_next_u64(&rng) % prime_p);
            }
            int64_t times[24];
            uint64_t chk = 0;
            for (size_t it = 0; it <= iters[k]; it++) {
                int64_t t0 = now_ns();
                ulong r = nmod_poly_resultant(a, b);
                int64_t t1 = now_ns();
                chk = (uint64_t)r;
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench(names[k], times, iters[k], chk);
            nmod_poly_clear(a);
            nmod_poly_clear(b);
        }
    }

    {
        const size_t degs[4] = {16, 32, 64, 32};
        const ulong ps[4] = {65537, 65537, 65537, prime_p};
        const char *names[4] = {"pmod_factor_16", "pmod_factor_32", "pmod_factor_64", "pmod_factor_32_60b"};
        const size_t iters[4] = {11, 7, 5, 5};
        const uint64_t seeds[4] = {3016, 3001, 3064, 3132};
        for (int k = 0; k < 4; k++) {
            if (!should_run(filter, names[k])) continue;
            BenchRng rng = {seeds[k]};
            nmod_poly_t f;
            nmod_poly_init(f, ps[k]);
            for (size_t i = 0; i < degs[k]; i++) nmod_poly_set_coeff_ui(f, (slong)i, rng_next_u64(&rng) % ps[k]);
            nmod_poly_set_coeff_ui(f, (slong)degs[k], 1);
            int64_t times[16];
            uint64_t chk = 0;
            for (size_t it = 0; it <= iters[k]; it++) {
                nmod_poly_factor_t fac;
                nmod_poly_factor_init(fac);
                int64_t t0 = now_ns();
                nmod_poly_factor(fac, f);
                int64_t t1 = now_ns();
                chk = (uint64_t)fac->num;
                nmod_poly_factor_clear(fac);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench(names[k], times, iters[k], chk);
            nmod_poly_clear(f);
        }
    }

    /* =========================================================================
     * Layer 1B: Integer Polynomials (fmpz_poly)
     * ========================================================================= */
    {
        const size_t degs[4] = {16, 64, 256, 1024};
        const char *names[4] = {"pint_mul_16", "pint_mul_64", "pint_mul_256", "pint_mul_1024"};
        const size_t iters[4] = {31, 25, 11, 5};
        for (int k = 0; k < 4; k++) {
            if (!should_run(filter, names[k])) continue;
            BenchRng rng = {4001 + degs[k]};
            fmpz_poly_t a, b, prod;
            fmpz_poly_init(a);
            fmpz_poly_init(b);
            fmpz_poly_init(prod);
            for (size_t i = 0; i <= degs[k]; i++) {
                fmpz_poly_set_coeff_si(a, (slong)i, (slong)rng_next_i64_range(&rng, 1000000000));
                fmpz_poly_set_coeff_si(b, (slong)i, (slong)rng_next_i64_range(&rng, 1000000000));
            }
            int64_t times[32];
            uint64_t chk = 0;
            for (size_t it = 0; it <= iters[k]; it++) {
                int64_t t0 = now_ns();
                fmpz_poly_mul(prod, a, b);
                int64_t t1 = now_ns();
                chk = fmpz_poly_hash(prod);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench(names[k], times, iters[k], chk);
            fmpz_poly_clear(a);
            fmpz_poly_clear(b);
            fmpz_poly_clear(prod);
        }
    }

    if (should_run(filter, "pint_mul_bigc_64")) {
        BenchRng rng = {4201};
        fmpz_poly_t a, b, prod;
        fmpz_poly_init(a);
        fmpz_poly_init(b);
        fmpz_poly_init(prod);
        fmpz_t c;
        fmpz_init(c);
        for (slong i = 0; i <= 64; i++) {
            make_big_int(c, &rng, 4);
            fmpz_poly_set_coeff_fmpz(a, i, c);
            make_big_int(c, &rng, 4);
            fmpz_poly_set_coeff_fmpz(b, i, c);
        }
        int64_t times[11];
        uint64_t chk = 0;
        for (size_t it = 0; it < 12; it++) {
            int64_t t0 = now_ns();
            fmpz_poly_mul(prod, a, b);
            int64_t t1 = now_ns();
            chk = fmpz_poly_hash(prod);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        emit_bench("pint_mul_bigc_64", times, 11, chk);
        fmpz_clear(c);
        fmpz_poly_clear(a);
        fmpz_poly_clear(b);
        fmpz_poly_clear(prod);
    }

    {
        const size_t degs[2] = {64, 256};
        const char *names[2] = {"pint_divexact_64", "pint_divexact_256"};
        const size_t iters[2] = {15, 7};
        for (int k = 0; k < 2; k++) {
            if (!should_run(filter, names[k])) continue;
            BenchRng rng = {4401 + degs[k]};
            fmpz_poly_t a, b, prod, q;
            fmpz_poly_init(a);
            fmpz_poly_init(b);
            fmpz_poly_init(prod);
            fmpz_poly_init(q);
            for (size_t i = 0; i <= degs[k]; i++) {
                fmpz_poly_set_coeff_si(a, (slong)i, (slong)rng_next_i64_range(&rng, 10000));
                fmpz_poly_set_coeff_si(b, (slong)i, (slong)rng_next_i64_range(&rng, 10000));
            }
            if (fmpz_is_zero(fmpz_poly_get_coeff_ptr(b, (slong)degs[k]))) fmpz_poly_set_coeff_si(b, (slong)degs[k], 1);
            fmpz_poly_mul(prod, a, b);
            int64_t times[16];
            uint64_t chk = 0;
            for (size_t it = 0; it <= iters[k]; it++) {
                int64_t t0 = now_ns();
                if (!fmpz_poly_divides(q, prod, b)) abort();
                int64_t t1 = now_ns();
                chk = fmpz_poly_hash(q);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench(names[k], times, iters[k], chk);
            fmpz_poly_clear(a);
            fmpz_poly_clear(b);
            fmpz_poly_clear(prod);
            fmpz_poly_clear(q);
        }
    }

    {
        const size_t halfs[3] = {8, 32, 64};
        const char *names[3] = {"pint_gcd_16", "pint_gcd_64", "pint_gcd_128"};
        const size_t iters[3] = {21, 11, 7};
        for (int k = 0; k < 3; k++) {
            if (!should_run(filter, names[k])) continue;
            uint64_t seed = (halfs[k] == 32) ? 5001 : (5001 + halfs[k]);
            BenchRng rng = {seed};
            fmpz_poly_t g0, a0, b0, a, b, g;
            fmpz_poly_init(g0);
            fmpz_poly_init(a0);
            fmpz_poly_init(b0);
            fmpz_poly_init(a);
            fmpz_poly_init(b);
            fmpz_poly_init(g);
            for (slong i = 0; i <= (slong)halfs[k]; i++) {
                fmpz_poly_set_coeff_si(g0, i, (slong)rng_next_i64_range(&rng, 1000));
                fmpz_poly_set_coeff_si(a0, i, (slong)rng_next_i64_range(&rng, 1000));
                fmpz_poly_set_coeff_si(b0, i, (slong)rng_next_i64_range(&rng, 1000));
            }
            fmpz_poly_set_coeff_si(g0, (slong)halfs[k], 3);
            fmpz_poly_set_coeff_si(a0, (slong)halfs[k], 5);
            fmpz_poly_set_coeff_si(b0, (slong)halfs[k], 7);
            fmpz_poly_mul(a, a0, g0);
            fmpz_poly_mul(b, b0, g0);
            int64_t times[24];
            uint64_t chk = 0;
            for (size_t it = 0; it <= iters[k]; it++) {
                int64_t t0 = now_ns();
                fmpz_poly_gcd(g, a, b);
                int64_t t1 = now_ns();
                chk = fmpz_poly_hash(g);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench(names[k], times, iters[k], chk);
            fmpz_poly_clear(g0);
            fmpz_poly_clear(a0);
            fmpz_poly_clear(b0);
            fmpz_poly_clear(a);
            fmpz_poly_clear(b);
            fmpz_poly_clear(g);
        }
    }

    {
        const size_t degs[3] = {8, 16, 32};
        const char *names[3] = {"pint_resultant_8", "pint_resultant_16", "pint_resultant_32"};
        const size_t iters[3] = {15, 11, 7};
        for (int k = 0; k < 3; k++) {
            if (!should_run(filter, names[k])) continue;
            BenchRng rng = {5401 + degs[k]};
            fmpz_poly_t a, b;
            fmpz_poly_init(a);
            fmpz_poly_init(b);
            for (size_t i = 0; i <= degs[k]; i++) {
                fmpz_poly_set_coeff_si(a, (slong)i, (slong)rng_next_i64_range(&rng, 50));
                fmpz_poly_set_coeff_si(b, (slong)i, (slong)rng_next_i64_range(&rng, 50));
            }
            if (fmpz_is_zero(fmpz_poly_get_coeff_ptr(a, (slong)degs[k]))) fmpz_poly_set_coeff_si(a, (slong)degs[k], 1);
            if (fmpz_is_zero(fmpz_poly_get_coeff_ptr(b, (slong)degs[k]))) fmpz_poly_set_coeff_si(b, (slong)degs[k], 1);
            fmpz_t r;
            fmpz_init(r);
            int64_t times[16];
            uint64_t chk = 0;
            for (size_t it = 0; it <= iters[k]; it++) {
                int64_t t0 = now_ns();
                fmpz_poly_resultant(r, a, b);
                int64_t t1 = now_ns();
                chk = fmpz_mod_p(r);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench(names[k], times, iters[k], chk);
            fmpz_clear(r);
            fmpz_poly_clear(a);
            fmpz_poly_clear(b);
        }
    }

    if (should_run(filter, "pint_compose_32")) {
        BenchRng rng = {5601};
        fmpz_poly_t a, b, r;
        fmpz_poly_init(a);
        fmpz_poly_init(b);
        fmpz_poly_init(r);
        for (slong i = 0; i <= 32; i++) fmpz_poly_set_coeff_si(a, i, (slong)rng_next_i64_range(&rng, 20));
        for (slong i = 0; i <= 3; i++) fmpz_poly_set_coeff_si(b, i, (slong)rng_next_i64_range(&rng, 5));
        if (fmpz_is_zero(fmpz_poly_get_coeff_ptr(b, 3))) fmpz_poly_set_coeff_si(b, 3, 1);
        int64_t times[11];
        uint64_t chk = 0;
        for (size_t it = 0; it < 12; it++) {
            int64_t t0 = now_ns();
            fmpz_poly_compose(r, a, b);
            int64_t t1 = now_ns();
            chk = fmpz_poly_hash(r);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        emit_bench("pint_compose_32", times, 11, chk);
        fmpz_poly_clear(a);
        fmpz_poly_clear(b);
        fmpz_poly_clear(r);
    }

    {
        const size_t degs[2] = {64, 256};
        const char *names[2] = {"pint_taylor_shift_64", "pint_taylor_shift_256"};
        const size_t iters[2] = {15, 7};
        for (int k = 0; k < 2; k++) {
            if (!should_run(filter, names[k])) continue;
            BenchRng rng = {5701 + degs[k]};
            fmpz_poly_t a, r;
            fmpz_poly_init(a);
            fmpz_poly_init(r);
            for (size_t i = 0; i <= degs[k]; i++) fmpz_poly_set_coeff_si(a, (slong)i, (slong)rng_next_i64_range(&rng, 100));
            fmpz_t sc;
            fmpz_init_set_si(sc, 3);
            int64_t times[16];
            uint64_t chk = 0;
            for (size_t it = 0; it <= iters[k]; it++) {
                int64_t t0 = now_ns();
                fmpz_poly_taylor_shift(r, a, sc);
                int64_t t1 = now_ns();
                chk = fmpz_poly_hash(r);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench(names[k], times, iters[k], chk);
            fmpz_clear(sc);
            fmpz_poly_clear(a);
            fmpz_poly_clear(r);
        }
    }

    if (should_run(filter, "pint_sqfree_32")) {
        BenchRng rng = {5801};
        fmpz_poly_t f1, f2, f3, f2_2, f3_3, t12, f;
        fmpz_poly_init(f1);
        fmpz_poly_init(f2);
        fmpz_poly_init(f3);
        fmpz_poly_init(f2_2);
        fmpz_poly_init(f3_3);
        fmpz_poly_init(t12);
        fmpz_poly_init(f);
        for (slong i = 0; i < 6; i++) {
            fmpz_poly_set_coeff_si(f1, i, (slong)rng_next_i64_range(&rng, 10));
            fmpz_poly_set_coeff_si(f2, i, (slong)rng_next_i64_range(&rng, 10));
            fmpz_poly_set_coeff_si(f3, i, (slong)rng_next_i64_range(&rng, 10));
        }
        fmpz_poly_set_coeff_si(f1, 5, 1);
        fmpz_poly_set_coeff_si(f2, 5, 2);
        fmpz_poly_set_coeff_si(f3, 5, 3);
        fmpz_poly_pow(f2_2, f2, 2);
        fmpz_poly_pow(f3_3, f3, 3);
        fmpz_poly_mul(t12, f1, f2_2);
        fmpz_poly_mul(f, t12, f3_3);

        int64_t times[11];
        uint64_t chk = 0;
        for (size_t it = 0; it < 12; it++) {
            fmpz_poly_factor_t sf;
            fmpz_poly_factor_init(sf);
            int64_t t0 = now_ns();
            fmpz_poly_factor_squarefree(sf, f);
            int64_t t1 = now_ns();
            uint64_t h = (uint64_t)sf->num;
            for (slong i = 0; i < sf->num; i++) {
                h = h * UINT64_C(1099511628211) ^ ((uint64_t)fmpz_poly_length(sf->p + i) * 17 + (uint64_t)sf->exp[i]);
            }
            chk = h;
            fmpz_poly_factor_clear(sf);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        emit_bench("pint_sqfree_32", times, 11, chk);
        fmpz_poly_clear(f1);
        fmpz_poly_clear(f2);
        fmpz_poly_clear(f3);
        fmpz_poly_clear(f2_2);
        fmpz_poly_clear(f3_3);
        fmpz_poly_clear(t12);
        fmpz_poly_clear(f);
    }

    if (should_run(filter, "pint_factor_16") || should_run(filter, "pint_factor_sd8")) {
        BenchRng rng = {6001};
        fmpz_poly_t f, fi;
        fmpz_poly_init(f);
        fmpz_poly_init(fi);
        fmpz_poly_one(f);
        for (int k = 0; k < 4; k++) {
            fmpz_poly_zero(fi);
            for (slong i = 0; i < 4; i++) fmpz_poly_set_coeff_si(fi, i, (slong)rng_next_i64_range(&rng, 15));
            int64_t c4 = rng_next_i64_range(&rng, 3);
            if (c4 == 0) c4 = 1;
            fmpz_poly_set_coeff_si(fi, 4, (slong)c4);
            fmpz_poly_mul(f, f, fi);
        }
        int64_t times[7];
        uint64_t chk = 0;
        if (should_run(filter, "pint_factor_16")) {
            for (size_t it = 0; it < 8; it++) {
                fmpz_poly_factor_t fac;
                fmpz_poly_factor_init(fac);
                int64_t t0 = now_ns();
                fmpz_poly_factor(fac, f);
                int64_t t1 = now_ns();
                chk = (uint64_t)fac->num;
                fmpz_poly_factor_clear(fac);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench("pint_factor_16", times, 7, chk);
        }
        if (should_run(filter, "pint_factor_sd8")) {
            fmpz_poly_zero(f);
            fmpz_poly_set_coeff_si(f, 0, 576);
            fmpz_poly_set_coeff_si(f, 2, -960);
            fmpz_poly_set_coeff_si(f, 4, 352);
            fmpz_poly_set_coeff_si(f, 6, -40);
            fmpz_poly_set_coeff_si(f, 8, 1);
            for (size_t it = 0; it < 8; it++) {
                fmpz_poly_factor_t fac;
                fmpz_poly_factor_init(fac);
                int64_t t0 = now_ns();
                fmpz_poly_factor(fac, f);
                int64_t t1 = now_ns();
                chk = (uint64_t)fac->num;
                fmpz_poly_factor_clear(fac);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench("pint_factor_sd8", times, 7, chk);
        }
        fmpz_poly_clear(f);
        fmpz_poly_clear(fi);
    }

    if (should_run(filter, "pint_factor_24")) {
        BenchRng rng = {6024};
        fmpz_poly_t f, fi;
        fmpz_poly_init(f);
        fmpz_poly_init(fi);
        fmpz_poly_one(f);
        for (int k = 0; k < 4; k++) {
            fmpz_poly_zero(fi);
            for (slong i = 0; i < 6; i++) fmpz_poly_set_coeff_si(fi, i, (slong)rng_next_i64_range(&rng, 12));
            int64_t c6 = rng_next_i64_range(&rng, 2);
            if (c6 == 0) c6 = 1;
            fmpz_poly_set_coeff_si(fi, 6, (slong)c6);
            fmpz_poly_mul(f, f, fi);
        }
        int64_t times[5];
        uint64_t chk = 0;
        for (size_t it = 0; it < 6; it++) {
            fmpz_poly_factor_t fac;
            fmpz_poly_factor_init(fac);
            int64_t t0 = now_ns();
            fmpz_poly_factor(fac, f);
            int64_t t1 = now_ns();
            chk = (uint64_t)fac->num;
            fmpz_poly_factor_clear(fac);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        emit_bench("pint_factor_24", times, 5, chk);
        fmpz_poly_clear(f);
        fmpz_poly_clear(fi);
    }

    /* =========================================================================
     * Layer 1C: Rational Polynomials & Power Series (fmpq_poly)
     * ========================================================================= */
    if (should_run(filter, "prat_mul_64") || should_run(filter, "prat_divrem_64")) {
        BenchRng rng = {7001};
        fmpq_poly_t a, b, ab, p, q, r;
        fmpq_poly_init(a);
        fmpq_poly_init(b);
        fmpq_poly_init(ab);
        fmpq_poly_init(p);
        fmpq_poly_init(q);
        fmpq_poly_init(r);
        fmpq_t rc;
        fmpq_init(rc);
        for (slong i = 0; i <= 64; i++) {
            int64_t na = rng_next_i64_range(&rng, 200);
            uint64_t da = (rng_next_u64(&rng) >> 17) % 13 + 1;
            fmpq_set_si(rc, (slong)na, (ulong)da);
            fmpq_poly_set_coeff_fmpq(a, i, rc);
            int64_t nb = rng_next_i64_range(&rng, 200);
            uint64_t db = (rng_next_u64(&rng) >> 17) % 13 + 1;
            fmpq_set_si(rc, (slong)nb, (ulong)db);
            fmpq_poly_set_coeff_fmpq(b, i, rc);
        }
        fmpq_poly_mul(ab, a, b);
        int64_t times[15];
        uint64_t chk = 0;
        if (should_run(filter, "prat_mul_64")) {
            for (size_t it = 0; it < 16; it++) {
                int64_t t0 = now_ns();
                fmpq_poly_mul(p, a, b);
                int64_t t1 = now_ns();
                chk = fmpq_poly_hash(p);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench("prat_mul_64", times, 15, chk);
        }
        if (should_run(filter, "prat_divrem_64")) {
            for (size_t it = 0; it < 16; it++) {
                int64_t t0 = now_ns();
                fmpq_poly_divrem(q, r, ab, b);
                int64_t t1 = now_ns();
                chk = fmpq_poly_hash(q) ^ (fmpq_poly_hash(r) * UINT64_C(1099511628211));
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench("prat_divrem_64", times, 15, chk);
        }
        fmpq_clear(rc);
        fmpq_poly_clear(a);
        fmpq_poly_clear(b);
        fmpq_poly_clear(ab);
        fmpq_poly_clear(p);
        fmpq_poly_clear(q);
        fmpq_poly_clear(r);
    }

    if (should_run(filter, "prat_gcd_32") || should_run(filter, "prat_gcdext_32")) {
        BenchRng rng = {7051};
        fmpq_poly_t g0, a0, b0, a, b, g, s, t;
        fmpq_poly_init(g0);
        fmpq_poly_init(a0);
        fmpq_poly_init(b0);
        fmpq_poly_init(a);
        fmpq_poly_init(b);
        fmpq_poly_init(g);
        fmpq_poly_init(s);
        fmpq_poly_init(t);
        for (slong i = 0; i < 17; i++) {
            fmpq_poly_set_coeff_si(g0, i, (slong)rng_next_i64_range(&rng, 30));
            fmpq_poly_set_coeff_si(a0, i, (slong)rng_next_i64_range(&rng, 30));
            fmpq_poly_set_coeff_si(b0, i, (slong)rng_next_i64_range(&rng, 30));
        }
        fmpq_poly_set_coeff_si(g0, 16, 1);
        fmpq_poly_set_coeff_si(a0, 16, 2);
        fmpq_poly_set_coeff_si(b0, 16, 3);
        fmpq_poly_mul(a, a0, g0);
        fmpq_poly_mul(b, b0, g0);
        int64_t times[11];
        uint64_t chk = 0;
        if (should_run(filter, "prat_gcd_32")) {
            for (size_t it = 0; it < 12; it++) {
                int64_t t0 = now_ns();
                fmpq_poly_gcd(g, a, b);
                int64_t t1 = now_ns();
                chk = fmpq_poly_hash(g);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench("prat_gcd_32", times, 11, chk);
        }
        if (should_run(filter, "prat_gcdext_32")) {
            for (size_t it = 0; it < 12; it++) {
                int64_t t0 = now_ns();
                fmpq_poly_xgcd(g, s, t, a, b);
                int64_t t1 = now_ns();
                chk = fmpq_poly_hash(g) ^ (fmpq_poly_hash(s) * UINT64_C(1099511628211)) ^ (fmpq_poly_hash(t) * UINT64_C(31));
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench("prat_gcdext_32", times, 11, chk);
        }
        fmpq_poly_clear(g0);
        fmpq_poly_clear(a0);
        fmpq_poly_clear(b0);
        fmpq_poly_clear(a);
        fmpq_poly_clear(b);
        fmpq_poly_clear(g);
        fmpq_poly_clear(s);
        fmpq_poly_clear(t);
    }

    {
        fmpq_poly_t f, g, res;
        fmpq_poly_init(f);
        fmpq_poly_init(g);
        fmpq_poly_init(res);
        fmpq_poly_set_coeff_si(f, 1, 1);
        fmpq_poly_set_coeff_si(f, 2, -2);
        fmpq_poly_set_coeff_si(f, 3, 3);
        fmpq_poly_set_coeff_si(f, 4, -1);

        fmpq_poly_set_coeff_si(g, 0, 1);
        fmpq_poly_set_coeff_si(g, 1, 2);
        fmpq_poly_set_coeff_si(g, 2, -1);
        fmpq_poly_set_coeff_si(g, 3, 3);
        fmpq_poly_set_coeff_si(g, 4, -2);
        fmpq_poly_set_coeff_si(g, 5, 1);

        {
            const slong ns[3] = {16, 64, 256};
            const char *names[3] = {"prat_inv_16", "prat_inv_64", "prat_inv_256"};
            const size_t iters[3] = {21, 9, 5};
            for (int k = 0; k < 3; k++) {
                if (!should_run(filter, names[k])) continue;
                int64_t times[24];
                uint64_t chk = 0;
                for (size_t it = 0; it <= iters[k]; it++) {
                    int64_t t0 = now_ns();
                    fmpq_poly_inv_series(res, g, ns[k]);
                    int64_t t1 = now_ns();
                    chk = fmpq_poly_hash(res);
                    if (it > 0) times[it - 1] = t1 - t0;
                }
                emit_bench(names[k], times, iters[k], chk);
            }
        }
        {
            const slong ns[3] = {16, 48, 128};
            const char *names[3] = {"prat_exp_16", "prat_exp_48", "prat_exp_128"};
            const size_t iters[3] = {21, 9, 5};
            for (int k = 0; k < 3; k++) {
                if (!should_run(filter, names[k])) continue;
                int64_t times[24];
                uint64_t chk = 0;
                for (size_t it = 0; it <= iters[k]; it++) {
                    int64_t t0 = now_ns();
                    fmpq_poly_exp_series(res, f, ns[k]);
                    int64_t t1 = now_ns();
                    chk = fmpq_poly_hash(res);
                    if (it > 0) times[it - 1] = t1 - t0;
                }
                emit_bench(names[k], times, iters[k], chk);
            }
        }
        {
            const slong ns[2] = {16, 64};
            const char *names[2] = {"prat_log_16", "prat_log_64"};
            const size_t iters[2] = {21, 9};
            for (int k = 0; k < 2; k++) {
                if (!should_run(filter, names[k])) continue;
                int64_t times[24];
                uint64_t chk = 0;
                for (size_t it = 0; it <= iters[k]; it++) {
                    int64_t t0 = now_ns();
                    fmpq_poly_log_series(res, g, ns[k]);
                    int64_t t1 = now_ns();
                    chk = fmpq_poly_hash(res);
                    if (it > 0) times[it - 1] = t1 - t0;
                }
                emit_bench(names[k], times, iters[k], chk);
            }
        }
        {
            const slong ns[2] = {16, 64};
            const char *names[2] = {"prat_sqrt_16", "prat_sqrt_64"};
            const size_t iters[2] = {21, 9};
            for (int k = 0; k < 2; k++) {
                if (!should_run(filter, names[k])) continue;
                int64_t times[24];
                uint64_t chk = 0;
                for (size_t it = 0; it <= iters[k]; it++) {
                    int64_t t0 = now_ns();
                    fmpq_poly_sqrt_series(res, g, ns[k]);
                    int64_t t1 = now_ns();
                    chk = fmpq_poly_hash(res);
                    if (it > 0) times[it - 1] = t1 - t0;
                }
                emit_bench(names[k], times, iters[k], chk);
            }
        }
        {
            const char *names[8] = {"prat_sin_48", "prat_cos_48", "prat_tan_48", "prat_asin_48",
                                    "prat_atan_48", "prat_sinh_48", "prat_cosh_48", "prat_tanh_48"};
            for (int k = 0; k < 8; k++) {
                if (!should_run(filter, names[k])) continue;
                int64_t times[9];
                uint64_t chk = 0;
                for (size_t it = 0; it < 10; it++) {
                    int64_t t0 = now_ns();
                    switch (k) {
                        case 0: fmpq_poly_sin_series(res, f, 48); break;
                        case 1: fmpq_poly_cos_series(res, f, 48); break;
                        case 2: fmpq_poly_tan_series(res, f, 48); break;
                        case 3: fmpq_poly_asin_series(res, f, 48); break;
                        case 4: fmpq_poly_atan_series(res, f, 48); break;
                        case 5: fmpq_poly_sinh_series(res, f, 48); break;
                        case 6: fmpq_poly_cosh_series(res, f, 48); break;
                        case 7: fmpq_poly_tanh_series(res, f, 48); break;
                    }
                    int64_t t1 = now_ns();
                    chk = fmpq_poly_hash(res);
                    if (it > 0) times[it - 1] = t1 - t0;
                }
                emit_bench(names[k], times, 9, chk);
            }
        }
        if (should_run(filter, "prat_compose_ser_32")) {
            fmpq_poly_t p;
            fmpq_poly_init(p);
            fmpq_poly_inv_series(p, g, 32);
            int64_t times[9];
            uint64_t chk = 0;
            for (size_t it = 0; it < 10; it++) {
                int64_t t0 = now_ns();
                fmpq_poly_compose_series(res, p, f, 32);
                int64_t t1 = now_ns();
                chk = fmpq_poly_hash(res);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench("prat_compose_ser_32", times, 9, chk);
            fmpq_poly_clear(p);
        }
        if (should_run(filter, "prat_revert_ser_24")) {
            int64_t times[9];
            uint64_t chk = 0;
            for (size_t it = 0; it < 10; it++) {
                int64_t t0 = now_ns();
                fmpq_poly_revert_series(res, f, 24);
                int64_t t1 = now_ns();
                chk = fmpq_poly_hash(res);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench("prat_revert_ser_24", times, 9, chk);
        }
        if (should_run(filter, "prat_legendre_32")) {
            int64_t times[15];
            uint64_t chk = 0;
            for (size_t it = 0; it < 16; it++) {
                int64_t t0 = now_ns();
                fmpq_poly_legendre_p(res, 32);
                int64_t t1 = now_ns();
                chk = fmpq_poly_hash(res);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench("prat_legendre_32", times, 15, chk);
        }
        if (should_run(filter, "prat_chebyshev_t_64")) {
            fmpz_poly_t zt;
            fmpz_poly_init(zt);
            int64_t times[15];
            uint64_t chk = 0;
            for (size_t it = 0; it < 16; it++) {
                int64_t t0 = now_ns();
                fmpz_poly_chebyshev_t(zt, 64);
                fmpq_poly_set_fmpz_poly(res, zt);
                int64_t t1 = now_ns();
                chk = fmpq_poly_hash(res);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench("prat_chebyshev_t_64", times, 15, chk);
            fmpz_poly_clear(zt);
        }
        fmpq_poly_clear(f);
        fmpq_poly_clear(g);
        fmpq_poly_clear(res);
    }

    /* =========================================================================
     * Layer 2: Sparse Multivariate Polynomials (fmpz_mpoly)
     * ========================================================================= */
    {
        const slong nvs[3] = {2, 3, 4};
        const size_t nts[3] = {20, 35, 60};
        const uint32_t max_es[3] = {8, 6, 5};
        const char *mul_names[3] = {"mpint_mul_2v_sm", "mpint_mul_3v", "mpint_mul_4v_lg"};
        const char *div_names[3] = {"mpint_divexact_2v_sm", "mpint_divexact_3v", "mpint_divexact_4v_lg"};
        const uint64_t seeds[3] = {8101, 8001, 8201};
        const size_t iters[3] = {15, 11, 7};
        for (int k = 0; k < 3; k++) {
            if (!should_run(filter, mul_names[k]) && !should_run(filter, div_names[k])) continue;
            fmpz_mpoly_ctx_t ctx;
            fmpz_mpoly_ctx_init(ctx, nvs[k], ORD_DEGREVLEX);
            BenchRng rng = {seeds[k]};
            size_t nt = nts[k];
            size_t nv = (size_t)nvs[k];
            int64_t *ca = (int64_t *)malloc(nt * sizeof(int64_t));
            int64_t *cb = (int64_t *)malloc(nt * sizeof(int64_t));
            uint32_t *ea = (uint32_t *)malloc(nt * nv * sizeof(uint32_t));
            uint32_t *eb = (uint32_t *)malloc(nt * nv * sizeof(uint32_t));
            for (size_t i = 0; i < nt; i++) {
                ca[i] = rng_next_i64_range(&rng, 20);
                cb[i] = rng_next_i64_range(&rng, 20);
                for (size_t v = 0; v < nv; v++) {
                    ea[i * nv + v] = (uint32_t)((rng_next_u64(&rng) >> 17) % max_es[k]);
                    eb[i * nv + v] = (uint32_t)((rng_next_u64(&rng) >> 17) % max_es[k]);
                }
            }
            fmpz_mpoly_t a, b, prod_ref, p, q;
            fmpz_mpoly_init(a, ctx);
            fmpz_mpoly_init(b, ctx);
            fmpz_mpoly_init(prod_ref, ctx);
            fmpz_mpoly_init(p, ctx);
            fmpz_mpoly_init(q, ctx);
            add_mpoly_terms(a, ctx, nvs[k], ca, ea, nt);
            add_mpoly_terms(b, ctx, nvs[k], cb, eb, nt);
            fmpz_mpoly_mul(prod_ref, a, b, ctx);

            int64_t times[16];
            uint64_t chk = 0;
            if (should_run(filter, mul_names[k])) {
                for (size_t it = 0; it <= iters[k]; it++) {
                    int64_t t0 = now_ns();
                    fmpz_mpoly_mul(p, a, b, ctx);
                    int64_t t1 = now_ns();
                    chk = fmpz_mpoly_hash(p, ctx, nvs[k]);
                    if (it > 0) times[it - 1] = t1 - t0;
                }
                emit_bench(mul_names[k], times, iters[k], chk);
            }
            if (should_run(filter, div_names[k])) {
                for (size_t it = 0; it <= iters[k]; it++) {
                    int64_t t0 = now_ns();
                    if (!fmpz_mpoly_divides(q, prod_ref, a, ctx)) abort();
                    int64_t t1 = now_ns();
                    chk = fmpz_mpoly_hash(q, ctx, nvs[k]);
                    if (it > 0) times[it - 1] = t1 - t0;
                }
                emit_bench(div_names[k], times, iters[k], chk);
            }
            free(ca);
            free(cb);
            free(ea);
            free(eb);
            fmpz_mpoly_clear(a, ctx);
            fmpz_mpoly_clear(b, ctx);
            fmpz_mpoly_clear(prod_ref, ctx);
            fmpz_mpoly_clear(p, ctx);
            fmpz_mpoly_clear(q, ctx);
            fmpz_mpoly_ctx_clear(ctx);
        }
    }

    if (should_run(filter, "mpint_gcd_2v")) {
        fmpz_mpoly_ctx_t ctx;
        fmpz_mpoly_ctx_init(ctx, 2, ORD_DEGREVLEX);
        fmpz_mpoly_t gb, p1, p2, gp1, gp2, gres;
        fmpz_mpoly_init(gb, ctx);
        fmpz_mpoly_init(p1, ctx);
        fmpz_mpoly_init(p2, ctx);
        fmpz_mpoly_init(gp1, ctx);
        fmpz_mpoly_init(gp2, ctx);
        fmpz_mpoly_init(gres, ctx);
        const int64_t gbc[5] = {3, -2, 5, -1, 4};
        const uint32_t gbe[10] = {3, 1, 1, 3, 2, 2, 1, 0, 0, 0};
        const int64_t p1c[4] = {2, 1, -3, 7};
        const uint32_t p1e[8] = {3, 0, 1, 2, 0, 3, 0, 0};
        const int64_t p2c[4] = {5, -4, 1, -2};
        const uint32_t p2e[8] = {2, 1, 0, 3, 3, 0, 0, 0};
        add_mpoly_terms(gb, ctx, 2, gbc, gbe, 5);
        add_mpoly_terms(p1, ctx, 2, p1c, p1e, 4);
        add_mpoly_terms(p2, ctx, 2, p2c, p2e, 4);
        fmpz_mpoly_mul(gp1, gb, p1, ctx);
        fmpz_mpoly_mul(gp2, gb, p2, ctx);
        int64_t times[11];
        uint64_t chk = 0;
        for (size_t it = 0; it < 12; it++) {
            int64_t t0 = now_ns();
            if (!fmpz_mpoly_gcd(gres, gp1, gp2, ctx)) abort();
            int64_t t1 = now_ns();
            chk = fmpz_mpoly_hash(gres, ctx, 2);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        emit_bench("mpint_gcd_2v", times, 11, chk);
        fmpz_mpoly_clear(gb, ctx);
        fmpz_mpoly_clear(p1, ctx);
        fmpz_mpoly_clear(p2, ctx);
        fmpz_mpoly_clear(gp1, ctx);
        fmpz_mpoly_clear(gp2, ctx);
        fmpz_mpoly_clear(gres, ctx);
        fmpz_mpoly_ctx_clear(ctx);
    }

    if (should_run(filter, "mpint_gcd_3v")) {
        fmpz_mpoly_ctx_t ctx;
        fmpz_mpoly_ctx_init(ctx, 3, ORD_DEGREVLEX);
        fmpz_mpoly_t gb, p1, p2, gp1, gp2, gres;
        fmpz_mpoly_init(gb, ctx);
        fmpz_mpoly_init(p1, ctx);
        fmpz_mpoly_init(p2, ctx);
        fmpz_mpoly_init(gp1, ctx);
        fmpz_mpoly_init(gp2, ctx);
        fmpz_mpoly_init(gres, ctx);
        const int64_t gbc[4] = {2, -3, 1, 5};
        const uint32_t gbe[12] = {2, 1, 0, 0, 2, 1, 1, 0, 2, 0, 0, 0};
        const int64_t p1c[4] = {1, 2, -1, 3};
        const uint32_t p1e[12] = {2, 0, 1, 0, 1, 2, 1, 1, 0, 0, 0, 1};
        const int64_t p2c[4] = {3, -1, 2, -4};
        const uint32_t p2e[12] = {1, 2, 0, 2, 0, 0, 0, 1, 2, 0, 0, 0};
        add_mpoly_terms(gb, ctx, 3, gbc, gbe, 4);
        add_mpoly_terms(p1, ctx, 3, p1c, p1e, 4);
        add_mpoly_terms(p2, ctx, 3, p2c, p2e, 4);
        fmpz_mpoly_mul(gp1, gb, p1, ctx);
        fmpz_mpoly_mul(gp2, gb, p2, ctx);
        int64_t times[11];
        uint64_t chk = 0;
        for (size_t it = 0; it < 12; it++) {
            int64_t t0 = now_ns();
            if (!fmpz_mpoly_gcd(gres, gp1, gp2, ctx)) abort();
            int64_t t1 = now_ns();
            chk = fmpz_mpoly_hash(gres, ctx, 3);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        emit_bench("mpint_gcd_3v", times, 11, chk);
        fmpz_mpoly_clear(gb, ctx);
        fmpz_mpoly_clear(p1, ctx);
        fmpz_mpoly_clear(p2, ctx);
        fmpz_mpoly_clear(gp1, ctx);
        fmpz_mpoly_clear(gp2, ctx);
        fmpz_mpoly_clear(gres, ctx);
        fmpz_mpoly_ctx_clear(ctx);
    }

    if (should_run(filter, "mpint_factor_2v")) {
        fmpz_mpoly_ctx_t ctx;
        fmpz_mpoly_ctx_init(ctx, 2, ORD_DEGREVLEX);
        fmpz_mpoly_t mf1, mf2, mf3, m12, m123;
        fmpz_mpoly_init(mf1, ctx);
        fmpz_mpoly_init(mf2, ctx);
        fmpz_mpoly_init(mf3, ctx);
        fmpz_mpoly_init(m12, ctx);
        fmpz_mpoly_init(m123, ctx);
        const int64_t mf1c[4] = {1, -2, 3, 1};
        const uint32_t mf1e[8] = {2, 0, 1, 1, 0, 2, 0, 0};
        const int64_t mf2c[4] = {2, 1, -1, 5};
        const uint32_t mf2e[8] = {2, 1, 0, 2, 1, 0, 0, 0};
        const int64_t mf3c[3] = {1, 3, -2};
        const uint32_t mf3e[6] = {1, 0, 0, 1, 0, 0};
        add_mpoly_terms(mf1, ctx, 2, mf1c, mf1e, 4);
        add_mpoly_terms(mf2, ctx, 2, mf2c, mf2e, 4);
        add_mpoly_terms(mf3, ctx, 2, mf3c, mf3e, 3);
        fmpz_mpoly_mul(m12, mf1, mf2, ctx);
        fmpz_mpoly_mul(m123, m12, mf3, ctx);
        int64_t ftimes[7];
        uint64_t chk = 0;
        for (size_t it = 0; it < 8; it++) {
            fmpz_mpoly_factor_t fac;
            fmpz_mpoly_factor_init(fac, ctx);
            int64_t t0 = now_ns();
            if (!fmpz_mpoly_factor(fac, m123, ctx)) abort();
            int64_t t1 = now_ns();
            chk = (uint64_t)fmpz_mpoly_factor_length(fac, ctx);
            fmpz_mpoly_factor_clear(fac, ctx);
            if (it > 0) ftimes[it - 1] = t1 - t0;
        }
        emit_bench("mpint_factor_2v", ftimes, 7, chk);
        fmpz_mpoly_clear(mf1, ctx);
        fmpz_mpoly_clear(mf2, ctx);
        fmpz_mpoly_clear(mf3, ctx);
        fmpz_mpoly_clear(m12, ctx);
        fmpz_mpoly_clear(m123, ctx);
        fmpz_mpoly_ctx_clear(ctx);
    }

    if (should_run(filter, "mpint_factor_3v")) {
        fmpz_mpoly_ctx_t ctx;
        fmpz_mpoly_ctx_init(ctx, 3, ORD_DEGREVLEX);
        fmpz_mpoly_t mf1, mf2, mf3, m12, m123;
        fmpz_mpoly_init(mf1, ctx);
        fmpz_mpoly_init(mf2, ctx);
        fmpz_mpoly_init(mf3, ctx);
        fmpz_mpoly_init(m12, ctx);
        fmpz_mpoly_init(m123, ctx);
        const int64_t mf1c[4] = {1, 1, 1, 1};
        const uint32_t mf1e[12] = {1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0};
        const int64_t mf2c[4] = {1, -1, 2, -1};
        const uint32_t mf2e[12] = {2, 0, 0, 0, 2, 0, 0, 0, 1, 0, 0, 0};
        const int64_t mf3c[3] = {2, -1, 3};
        const uint32_t mf3e[9] = {1, 0, 0, 0, 1, 0, 0, 0, 2};
        add_mpoly_terms(mf1, ctx, 3, mf1c, mf1e, 4);
        add_mpoly_terms(mf2, ctx, 3, mf2c, mf2e, 4);
        add_mpoly_terms(mf3, ctx, 3, mf3c, mf3e, 3);
        fmpz_mpoly_mul(m12, mf1, mf2, ctx);
        fmpz_mpoly_mul(m123, m12, mf3, ctx);
        int64_t ftimes[5];
        uint64_t chk = 0;
        for (size_t it = 0; it < 6; it++) {
            fmpz_mpoly_factor_t fac;
            fmpz_mpoly_factor_init(fac, ctx);
            int64_t t0 = now_ns();
            if (!fmpz_mpoly_factor(fac, m123, ctx)) abort();
            int64_t t1 = now_ns();
            chk = (uint64_t)fmpz_mpoly_factor_length(fac, ctx);
            fmpz_mpoly_factor_clear(fac, ctx);
            if (it > 0) ftimes[it - 1] = t1 - t0;
        }
        emit_bench("mpint_factor_3v", ftimes, 5, chk);
        fmpz_mpoly_clear(mf1, ctx);
        fmpz_mpoly_clear(mf2, ctx);
        fmpz_mpoly_clear(mf3, ctx);
        fmpz_mpoly_clear(m12, ctx);
        fmpz_mpoly_clear(m123, ctx);
        fmpz_mpoly_ctx_clear(ctx);
    }

    /* =========================================================================
     * Layer 3: Exact Dense Matrices (nmod_mat, fmpz_mat, fmpq_mat)
     * ========================================================================= */
    {
        const slong ns[3] = {32, 64, 128};
        const char *names[3] = {"matmod_mul_32", "matmod_mul_64", "matmod_mul_128"};
        const size_t iters[3] = {15, 9, 5};
        for (int k = 0; k < 3; k++) {
            if (!should_run(filter, names[k])) continue;
            slong n = ns[k];
            BenchRng rng = {8601 + (uint64_t)n};
            nmod_mat_t a, b, prod;
            nmod_mat_init(a, n, n, prime_p);
            nmod_mat_init(b, n, n, prime_p);
            nmod_mat_init(prod, n, n, prime_p);
            for (slong r = 0; r < n; r++) {
                for (slong c = 0; c < n; c++) {
                    nmod_mat_set_entry(a, r, c, rng_next_u64(&rng) % prime_p);
                    nmod_mat_set_entry(b, r, c, rng_next_u64(&rng) % prime_p);
                }
            }
            int64_t times[16];
            uint64_t chk = 0;
            for (size_t it = 0; it <= iters[k]; it++) {
                int64_t t0 = now_ns();
                nmod_mat_mul(prod, a, b);
                int64_t t1 = now_ns();
                chk = nmod_mat_hash(prod);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench(names[k], times, iters[k], chk);
            nmod_mat_clear(a);
            nmod_mat_clear(b);
            nmod_mat_clear(prod);
        }
    }

    {
        const slong ns[2] = {32, 64};
        const char *names[2] = {"matmod_det_32", "matmod_det_64"};
        const size_t iters[2] = {15, 9};
        for (int k = 0; k < 2; k++) {
            if (!should_run(filter, names[k])) continue;
            slong n = ns[k];
            BenchRng rng = {8701 + (uint64_t)n};
            nmod_mat_t a;
            nmod_mat_init(a, n, n, prime_p);
            for (slong r = 0; r < n; r++) {
                for (slong c = 0; c < n; c++) {
                    nmod_mat_set_entry(a, r, c, rng_next_u64(&rng) % prime_p);
                }
            }
            int64_t times[16];
            uint64_t chk = 0;
            for (size_t it = 0; it <= iters[k]; it++) {
                int64_t t0 = now_ns();
                ulong d = nmod_mat_det(a);
                int64_t t1 = now_ns();
                chk = (uint64_t)d;
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench(names[k], times, iters[k], chk);
            nmod_mat_clear(a);
        }
    }

    {
        const slong ns[3] = {16, 32, 64};
        const char *names[3] = {"matint_mul_16", "matint_mul_32", "matint_mul_64"};
        const size_t iters[3] = {21, 11, 5};
        for (int k = 0; k < 3; k++) {
            if (!should_run(filter, names[k])) continue;
            slong n = ns[k];
            BenchRng rng = {8801 + (uint64_t)n};
            fmpz_mat_t a, b, prod;
            fmpz_mat_init(a, n, n);
            fmpz_mat_init(b, n, n);
            fmpz_mat_init(prod, n, n);
            for (slong r = 0; r < n; r++) {
                for (slong c = 0; c < n; c++) {
                    fmpz_set_si(fmpz_mat_entry(a, r, c), (slong)rng_next_i64_range(&rng, 1000));
                    fmpz_set_si(fmpz_mat_entry(b, r, c), (slong)rng_next_i64_range(&rng, 1000));
                }
            }
            int64_t times[24];
            uint64_t chk = 0;
            for (size_t it = 0; it <= iters[k]; it++) {
                int64_t t0 = now_ns();
                fmpz_mat_mul(prod, a, b);
                int64_t t1 = now_ns();
                chk = fmpz_mat_hash(prod);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench(names[k], times, iters[k], chk);
            fmpz_mat_clear(a);
            fmpz_mat_clear(b);
            fmpz_mat_clear(prod);
        }
    }

    {
        const slong ns[4] = {8, 16, 24, 40};
        const char *names[4] = {"matint_det_8", "matint_det_16", "matint_det_24", "matint_det_40"};
        const size_t iters[4] = {21, 11, 7, 5};
        for (int k = 0; k < 4; k++) {
            if (!should_run(filter, names[k])) continue;
            slong n = ns[k];
            BenchRng rng = {9001 + (uint64_t)n};
            fmpz_mat_t m;
            fmpz_mat_init(m, n, n);
            for (slong r = 0; r < n; r++) {
                for (slong c = 0; c < n; c++) {
                    fmpz_set_si(fmpz_mat_entry(m, r, c), (slong)rng_next_i64_range(&rng, 100));
                }
            }
            int64_t times[24];
            uint64_t chk = 0;
            fmpz_t d;
            fmpz_init(d);
            for (size_t it = 0; it <= iters[k]; it++) {
                int64_t t0 = now_ns();
                fmpz_mat_det(d, m);
                int64_t t1 = now_ns();
                chk = fmpz_mod_p(d);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench(names[k], times, iters[k], chk);
            fmpz_clear(d);
            fmpz_mat_clear(m);
        }
    }

    {
        const slong ns[2] = {12, 24};
        const char *names[2] = {"matint_charpoly_12", "matint_charpoly_24"};
        const size_t iters[2] = {11, 5};
        for (int k = 0; k < 2; k++) {
            if (!should_run(filter, names[k])) continue;
            slong n = ns[k];
            BenchRng rng = {9201 + (uint64_t)n};
            fmpz_mat_t m;
            fmpz_mat_init(m, n, n);
            for (slong r = 0; r < n; r++) {
                for (slong c = 0; c < n; c++) {
                    fmpz_set_si(fmpz_mat_entry(m, r, c), (slong)rng_next_i64_range(&rng, 20));
                }
            }
            fmpz_poly_t cp;
            fmpz_poly_init(cp);
            int64_t times[16];
            uint64_t chk = 0;
            for (size_t it = 0; it <= iters[k]; it++) {
                int64_t t0 = now_ns();
                fmpz_mat_charpoly(cp, m);
                int64_t t1 = now_ns();
                chk = fmpz_poly_hash(cp);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench(names[k], times, iters[k], chk);
            fmpz_poly_clear(cp);
            fmpz_mat_clear(m);
        }
    }

    {
        const slong ns[2] = {16, 24};
        const char *names[2] = {"matint_rref_16", "matint_rref_24"};
        const size_t iters[2] = {11, 7};
        nmod_t hmod;
        nmod_init(&hmod, 1000000007UL);
        for (int k = 0; k < 2; k++) {
            if (!should_run(filter, names[k])) continue;
            slong n = ns[k];
            slong nc = n + 4;
            BenchRng rng = {9301 + (uint64_t)n};
            fmpz_mat_t m, res;
            fmpz_mat_init(m, n, nc);
            fmpz_mat_init(res, n, nc);
            for (slong r = 0; r < n; r++) {
                for (slong c = 0; c < nc; c++) {
                    fmpz_set_si(fmpz_mat_entry(m, r, c), (slong)rng_next_i64_range(&rng, 50));
                }
            }
            fmpz_t den;
            fmpz_init(den);
            int64_t times[16];
            uint64_t chk = 0;
            for (size_t it = 0; it <= iters[k]; it++) {
                int64_t t0 = now_ns();
                slong rank = fmpz_mat_rref(res, den, m);
                int64_t t1 = now_ns();
                ulong inv_den = nmod_inv((ulong)fmpz_mod_p(den), hmod);
                uint64_t h = (uint64_t)rank;
                for (slong r = 0; r < n; r++) {
                    for (slong c = 0; c < nc; c++) {
                        ulong v = nmod_mul((ulong)fmpz_mod_p(fmpz_mat_entry(res, r, c)), inv_den, hmod);
                        h = h * UINT64_C(1099511628211) ^ (uint64_t)v;
                    }
                }
                chk = h;
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench(names[k], times, iters[k], chk);
            fmpz_clear(den);
            fmpz_mat_clear(m);
            fmpz_mat_clear(res);
        }
    }

    {
        const slong ns[3] = {8, 12, 24};
        const char *names[3] = {"matrat_solve_8", "matrat_solve_12", "matrat_solve_24"};
        const size_t iters[3] = {15, 11, 7};
        const uint64_t seeds[3] = {9508, 9501, 9524};
        for (int k = 0; k < 3; k++) {
            if (!should_run(filter, names[k])) continue;
            slong n = ns[k];
            BenchRng rng = {seeds[k]};
            fmpq_mat_t m, rhs, x;
            fmpq_mat_init(m, n, n);
            fmpq_mat_init(rhs, n, 1);
            fmpq_mat_init(x, n, 1);
            for (slong r = 0; r < n; r++) {
                for (slong c = 0; c < n; c++) {
                    fmpq_set_si(fmpq_mat_entry(m, r, c), (slong)rng_next_i64_range(&rng, 50), 1);
                }
            }
            for (slong r = 0; r < n; r++) fmpq_set_si(fmpq_mat_entry(rhs, r, 0), (slong)rng_next_i64_range(&rng, 50), 1);
            int64_t times[16];
            uint64_t chk = 0;
            fmpz_mat_t x_num;
            fmpz_t x_den;
            fmpz_mat_init(x_num, n, 1);
            fmpz_init(x_den);
            for (size_t it = 0; it <= iters[k]; it++) {
                int64_t t0 = now_ns();
                int ok = (n >= 24) ? fmpq_mat_solve_dixon(x, m, rhs) : fmpq_mat_solve_fraction_free(x, m, rhs);
                int64_t t1 = now_ns();
                if (!ok) abort();
                fmpq_mat_get_fmpz_mat_matwise(x_num, x_den, x);
                chk = fmpz_mod_p(x_den) ^ fmpz_mod_p(fmpz_mat_entry(x_num, 0, 0));
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench(names[k], times, iters[k], chk);
            fmpz_mat_clear(x_num);
            fmpz_clear(x_den);
            fmpq_mat_clear(m);
            fmpq_mat_clear(rhs);
            fmpq_mat_clear(x);
        }
    }

    {
        const slong ns[3] = {8, 10, 14};
        const char *names[3] = {"matrat_hilbert_8", "matrat_hilbert_10", "matrat_hilbert_14"};
        const size_t iters[3] = {11, 9, 5};
        for (int k = 0; k < 3; k++) {
            if (!should_run(filter, names[k])) continue;
            slong n = ns[k];
            fmpq_mat_t m, rhs, x;
            fmpq_mat_init(m, n, n);
            fmpq_mat_init(rhs, n, 1);
            fmpq_mat_init(x, n, 1);
            for (slong r = 0; r < n; r++) {
                for (slong c = 0; c < n; c++) {
                    fmpq_set_si(fmpq_mat_entry(m, r, c), 1, (ulong)(r + c + 1));
                }
                fmpq_set_si(fmpq_mat_entry(rhs, r, 0), r + 1, 1);
            }
            int64_t times[16];
            uint64_t chk = 0;
            fmpz_mat_t x_num;
            fmpz_t x_den;
            fmpz_mat_init(x_num, n, 1);
            fmpz_init(x_den);
            for (size_t it = 0; it <= iters[k]; it++) {
                int64_t t0 = now_ns();
                int ok = fmpq_mat_solve_fraction_free(x, m, rhs);
                int64_t t1 = now_ns();
                if (!ok) abort();
                fmpq_mat_get_fmpz_mat_matwise(x_num, x_den, x);
                chk = fmpz_mod_p(x_den) ^ fmpz_mod_p(fmpz_mat_entry(x_num, 0, 0));
                if (it > 0) times[it - 1] = t1 - t0;
            }
            emit_bench(names[k], times, iters[k], chk);
            fmpz_mat_clear(x_num);
            fmpz_clear(x_den);
            fmpq_mat_clear(m);
            fmpq_mat_clear(rhs);
            fmpq_mat_clear(x);
        }
    }

    flint_cleanup_master();
    return 0;
}

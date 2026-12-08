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
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_factor.h>

#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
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

int main(void) {
    const ulong prime_p = UINT64_C(1152921504606846883);

    /* 1. pmod_mul (deg 64, 256, 1024) */
    {
        const size_t degs[3] = {64, 256, 1024};
        const char *names[3] = {"pmod_mul_64", "pmod_mul_256", "pmod_mul_1024"};
        const size_t iters[3] = {25, 15, 9};
        for (int k = 0; k < 3; k++) {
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

    /* 2. pmod_gcd_128 */
    {
        BenchRng rng = {2001};
        nmod_poly_t g0, a0, b0, a, b, g;
        nmod_poly_init(g0, prime_p);
        nmod_poly_init(a0, prime_p);
        nmod_poly_init(b0, prime_p);
        nmod_poly_init(a, prime_p);
        nmod_poly_init(b, prime_p);
        nmod_poly_init(g, prime_p);
        for (slong i = 0; i < 65; i++) {
            nmod_poly_set_coeff_ui(g0, i, rng_next_u64(&rng) % prime_p);
            nmod_poly_set_coeff_ui(a0, i, rng_next_u64(&rng) % prime_p);
            nmod_poly_set_coeff_ui(b0, i, rng_next_u64(&rng) % prime_p);
        }
        nmod_poly_mul(a, a0, g0);
        nmod_poly_mul(b, b0, g0);
        int64_t times[11];
        uint64_t chk = 0;
        for (size_t it = 0; it < 12; it++) {
            int64_t t0 = now_ns();
            nmod_poly_gcd(g, a, b);
            int64_t t1 = now_ns();
            chk = nmod_poly_hash(g);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        emit_bench("pmod_gcd_128", times, 11, chk);
        nmod_poly_clear(g0);
        nmod_poly_clear(a0);
        nmod_poly_clear(b0);
        nmod_poly_clear(a);
        nmod_poly_clear(b);
        nmod_poly_clear(g);
    }

    /* 3. pmod_factor_32 */
    {
        const ulong p_small = 65537;
        BenchRng rng = {3001};
        nmod_poly_t f;
        nmod_poly_init(f, p_small);
        for (slong i = 0; i < 32; i++) nmod_poly_set_coeff_ui(f, i, rng_next_u64(&rng) % p_small);
        nmod_poly_set_coeff_ui(f, 32, 1);
        int64_t times[7];
        uint64_t chk = 0;
        for (size_t it = 0; it < 8; it++) {
            nmod_poly_factor_t fac;
            nmod_poly_factor_init(fac);
            int64_t t0 = now_ns();
            nmod_poly_factor(fac, f);
            int64_t t1 = now_ns();
            chk = (uint64_t)fac->num;
            nmod_poly_factor_clear(fac);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        emit_bench("pmod_factor_32", times, 7, chk);
        nmod_poly_clear(f);
    }

    /* 4. pint_mul (deg 64, 256, 1024) */
    {
        const size_t degs[3] = {64, 256, 1024};
        const char *names[3] = {"pint_mul_64", "pint_mul_256", "pint_mul_1024"};
        const size_t iters[3] = {25, 11, 5};
        for (int k = 0; k < 3; k++) {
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

    /* 5. pint_gcd_64 */
    {
        BenchRng rng = {5001};
        fmpz_poly_t g0, a0, b0, a, b, g;
        fmpz_poly_init(g0);
        fmpz_poly_init(a0);
        fmpz_poly_init(b0);
        fmpz_poly_init(a);
        fmpz_poly_init(b);
        fmpz_poly_init(g);
        for (slong i = 0; i < 33; i++) {
            fmpz_poly_set_coeff_si(g0, i, (slong)rng_next_i64_range(&rng, 1000));
            fmpz_poly_set_coeff_si(a0, i, (slong)rng_next_i64_range(&rng, 1000));
            fmpz_poly_set_coeff_si(b0, i, (slong)rng_next_i64_range(&rng, 1000));
        }
        fmpz_poly_set_coeff_si(g0, 32, 3);
        fmpz_poly_set_coeff_si(a0, 32, 5);
        fmpz_poly_set_coeff_si(b0, 32, 7);
        fmpz_poly_mul(a, a0, g0);
        fmpz_poly_mul(b, b0, g0);
        int64_t times[11];
        uint64_t chk = 0;
        for (size_t it = 0; it < 12; it++) {
            int64_t t0 = now_ns();
            fmpz_poly_gcd(g, a, b);
            int64_t t1 = now_ns();
            chk = fmpz_poly_hash(g);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        emit_bench("pint_gcd_64", times, 11, chk);
        fmpz_poly_clear(g0);
        fmpz_poly_clear(a0);
        fmpz_poly_clear(b0);
        fmpz_poly_clear(a);
        fmpz_poly_clear(b);
        fmpz_poly_clear(g);
    }

    /* 6. pint_factor_16 & pint_factor_sd8 */
    {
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
        fmpz_poly_clear(f);
        fmpz_poly_clear(fi);
    }

    /* 7. prat_exp_48 & prat_inv_64 */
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

        int64_t times[9];
        uint64_t chk = 0;
        for (size_t it = 0; it < 10; it++) {
            int64_t t0 = now_ns();
            fmpq_poly_exp_series(res, f, 48);
            int64_t t1 = now_ns();
            chk = fmpq_poly_hash(res);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        emit_bench("prat_exp_48", times, 9, chk);

        for (size_t it = 0; it < 10; it++) {
            int64_t t0 = now_ns();
            fmpq_poly_inv_series(res, g, 64);
            int64_t t1 = now_ns();
            chk = fmpq_poly_hash(res);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        emit_bench("prat_inv_64", times, 9, chk);
        fmpq_poly_clear(f);
        fmpq_poly_clear(g);
        fmpq_poly_clear(res);
    }

    /* 8. mpint_mul_3v, mpint_divexact_3v, mpint_gcd_3v, mpint_factor_3v */
    {
        fmpz_mpoly_ctx_t ctx;
        fmpz_mpoly_ctx_init(ctx, 3, ORD_DEGREVLEX);
        BenchRng rng = {8001};
        int64_t ca[35], cb[35];
        uint32_t ea[35 * 3], eb[35 * 3];
        for (size_t i = 0; i < 35; i++) {
            ca[i] = rng_next_i64_range(&rng, 20);
            cb[i] = rng_next_i64_range(&rng, 20);
            for (size_t v = 0; v < 3; v++) {
                ea[i * 3 + v] = (uint32_t)((rng_next_u64(&rng) >> 17) % 6);
                eb[i * 3 + v] = (uint32_t)((rng_next_u64(&rng) >> 17) % 6);
            }
        }
        fmpz_mpoly_t a, b, prod_ref, p, q;
        fmpz_mpoly_init(a, ctx);
        fmpz_mpoly_init(b, ctx);
        fmpz_mpoly_init(prod_ref, ctx);
        fmpz_mpoly_init(p, ctx);
        fmpz_mpoly_init(q, ctx);
        add_mpoly_terms(a, ctx, 3, ca, ea, 35);
        add_mpoly_terms(b, ctx, 3, cb, eb, 35);
        fmpz_mpoly_mul(prod_ref, a, b, ctx);

        int64_t times[11];
        uint64_t chk = 0;
        for (size_t it = 0; it < 12; it++) {
            int64_t t0 = now_ns();
            fmpz_mpoly_mul(p, a, b, ctx);
            int64_t t1 = now_ns();
            chk = fmpz_mpoly_hash(p, ctx, 3);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        emit_bench("mpint_mul_3v", times, 11, chk);

        for (size_t it = 0; it < 12; it++) {
            int64_t t0 = now_ns();
            if (!fmpz_mpoly_divides(q, prod_ref, a, ctx)) abort();
            int64_t t1 = now_ns();
            chk = fmpz_mpoly_hash(q, ctx, 3);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        emit_bench("mpint_divexact_3v", times, 11, chk);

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

        for (size_t it = 0; it < 12; it++) {
            int64_t t0 = now_ns();
            if (!fmpz_mpoly_gcd(gres, gp1, gp2, ctx)) abort();
            int64_t t1 = now_ns();
            chk = fmpz_mpoly_hash(gres, ctx, 3);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        emit_bench("mpint_gcd_3v", times, 11, chk);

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
        fmpz_mpoly_clear(gb, ctx);
        fmpz_mpoly_clear(p1, ctx);
        fmpz_mpoly_clear(p2, ctx);
        fmpz_mpoly_clear(gp1, ctx);
        fmpz_mpoly_clear(gp2, ctx);
        fmpz_mpoly_clear(gres, ctx);
        fmpz_mpoly_clear(a, ctx);
        fmpz_mpoly_clear(b, ctx);
        fmpz_mpoly_clear(prod_ref, ctx);
        fmpz_mpoly_clear(p, ctx);
        fmpz_mpoly_clear(q, ctx);
        fmpz_mpoly_ctx_clear(ctx);
    }

    /* 9. matint_det_16, matint_det_24 */
    {
        const slong ns[2] = {16, 24};
        const char *names[2] = {"matint_det_16", "matint_det_24"};
        const size_t iters[2] = {11, 7};
        for (int k = 0; k < 2; k++) {
            slong n = ns[k];
            BenchRng rng = {9001 + (uint64_t)n};
            fmpz_mat_t m;
            fmpz_mat_init(m, n, n);
            for (slong r = 0; r < n; r++) {
                for (slong c = 0; c < n; c++) {
                    fmpz_set_si(fmpz_mat_entry(m, r, c), (slong)rng_next_i64_range(&rng, 100));
                }
            }
            int64_t times[16];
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

    /* 10. matrat_solve_12 & matrat_hilbert_10 */
    {
        const slong n = 12;
        BenchRng rng = {9501};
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

        int64_t times[11];
        uint64_t chk = 0;
        fmpz_mat_t x_num;
        fmpz_t x_den;
        fmpz_mat_init(x_num, n, 1);
        fmpz_init(x_den);
        for (size_t it = 0; it < 12; it++) {
            int64_t t0 = now_ns();
            int ok = fmpq_mat_solve_fraction_free(x, m, rhs);
            int64_t t1 = now_ns();
            if (!ok) abort();
            fmpq_mat_get_fmpz_mat_matwise(x_num, x_den, x);
            chk = fmpz_mod_p(x_den) ^ fmpz_mod_p(fmpz_mat_entry(x_num, 0, 0));
            if (it > 0) times[it - 1] = t1 - t0;
        }
        emit_bench("matrat_solve_12", times, 11, chk);
        fmpz_mat_clear(x_num);
        fmpz_clear(x_den);
        fmpq_mat_clear(m);
        fmpq_mat_clear(rhs);
        fmpq_mat_clear(x);
    }

    {
        const slong n = 10;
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

        int64_t times[9];
        uint64_t chk = 0;
        fmpz_mat_t x_num;
        fmpz_t x_den;
        fmpz_mat_init(x_num, n, 1);
        fmpz_init(x_den);
        for (size_t it = 0; it < 10; it++) {
            int64_t t0 = now_ns();
            int ok = fmpq_mat_solve_fraction_free(x, m, rhs);
            int64_t t1 = now_ns();
            if (!ok) abort();
            fmpq_mat_get_fmpz_mat_matwise(x_num, x_den, x);
            chk = fmpz_mod_p(x_den) ^ fmpz_mod_p(fmpz_mat_entry(x_num, 0, 0));
            if (it > 0) times[it - 1] = t1 - t0;
        }
        emit_bench("matrat_hilbert_10", times, 9, chk);
        fmpz_mat_clear(x_num);
        fmpz_clear(x_den);
        fmpq_mat_clear(m);
        fmpq_mat_clear(rhs);
        fmpq_mat_clear(x);
    }

    flint_cleanup_master();
    return 0;
}

/* SPDX-License-Identifier: MIT OR Apache-2.0 */
/*
 * Black-box reference FLINT oracle for differential testing (`tests/diff/`).
 *
 * Consumes ONLY documented public FLINT APIs via the compiler when reference
 * `libflint` is installed; never shipped with or linked into `chert`.
 */
#include <flint/flint.h>
#include <flint/fmpq.h>
#include <flint/fmpq_mat.h>
#include <flint/fmpq_mpoly.h>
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

static int cmp_cstr_ptr(const void *a, const void *b) {
    const char *sa = *(const char *const *)a;
    const char *sb = *(const char *const *)b;
    return strcmp(sa, sb);
}

static char *format_fmpz_mpoly_str(const fmpz_mpoly_t p, const fmpz_mpoly_ctx_t ctx, slong nv, ulong exp_pow) {
    size_t cap = 64;
    size_t len = 0;
    char *buf = (char *)malloc(cap);
    if (!buf) abort();
    buf[len++] = '{';
    slong nterms = fmpz_mpoly_length(p, ctx);
    ulong *exps = nv > 0 ? (ulong *)malloc((size_t)nv * sizeof(ulong)) : NULL;
    fmpz_t c;
    fmpz_init(c);
    for (slong t = 0; t < nterms; t++) {
        fmpz_mpoly_get_term_coeff_fmpz(c, p, t, ctx);
        fmpz_mpoly_get_term_exp_ui(exps, p, t, ctx);
        char *cs = fmpz_get_str(NULL, 10, c);
        size_t need = strlen(cs) + (size_t)nv * 24 + 8;
        if (len + need >= cap) {
            while (len + need >= cap) cap *= 2;
            buf = (char *)realloc(buf, cap);
            if (!buf) abort();
        }
        if (t > 0) buf[len++] = ';';
        size_t clen = strlen(cs);
        memcpy(buf + len, cs, clen);
        len += clen;
        flint_free(cs);
        buf[len++] = ':';
        for (slong v = 0; v < nv; v++) {
            if (v > 0) buf[len++] = ',';
            len += (size_t)snprintf(buf + len, cap - len, "%" PRIu64, (uint64_t)exps[v]);
        }
    }
    fmpz_clear(c);
    free(exps);
    if (len + 32 >= cap) {
        cap += 64;
        buf = (char *)realloc(buf, cap);
        if (!buf) abort();
    }
    len += (size_t)snprintf(buf + len, cap - len, "}^%" PRIu64, (uint64_t)exp_pow);
    buf[len] = '\0';
    return buf;
}

static void parse_rat(fmpq_t out, const char *s) {
    const char *slash = strchr(s, '/');
    if (slash == NULL) {
        fmpz_set_str(fmpq_numref(out), s, 10);
        fmpz_one(fmpq_denref(out));
    } else {
        size_t nlen = (size_t)(slash - s);
        char *nbuf = (char *)malloc(nlen + 1);
        if (!nbuf) abort();
        memcpy(nbuf, s, nlen);
        nbuf[nlen] = '\0';
        fmpz_set_str(fmpq_numref(out), nbuf, 10);
        fmpz_set_str(fmpq_denref(out), slash + 1, 10);
        free(nbuf);
        fmpq_canonicalise(out);
    }
}

static void print_fmpz(const fmpz_t x) {
    char *s = fmpz_get_str(NULL, 10, x);
    fputs(s, stdout);
    flint_free(s);
}

static void print_fmpq(const fmpq_t x) {
    print_fmpz(fmpq_numref(x));
    if (!fmpz_is_one(fmpq_denref(x))) {
        putchar('/');
        print_fmpz(fmpq_denref(x));
    }
}

static void parse_nmod_poly(nmod_poly_t out, const char *s) {
    nmod_poly_zero(out);
    size_t len = strlen(s);
    if (len <= 2) return;
    char *copy = (char *)malloc(len - 1);
    if (!copy) abort();
    memcpy(copy, s + 1, len - 2);
    copy[len - 2] = '\0';
    slong idx = 0;
    char *p = copy;
    while (1) {
        char *comma = strchr(p, ',');
        if (comma) *comma = '\0';
        ulong v = (ulong)strtoull(p, NULL, 10);
        nmod_poly_set_coeff_ui(out, idx++, v % out->mod.n);
        if (!comma) break;
        p = comma + 1;
    }
    free(copy);
}

static void print_nmod_poly(const nmod_poly_t p) {
    putchar('[');
    slong len = nmod_poly_length(p);
    for (slong i = 0; i < len; i++) {
        if (i > 0) putchar(',');
        printf("%" PRIu64, (uint64_t)nmod_poly_get_coeff_ui(p, i));
    }
    putchar(']');
}

static void parse_fmpz_poly(fmpz_poly_t out, const char *s) {
    fmpz_poly_zero(out);
    size_t len = strlen(s);
    if (len <= 2) return;
    char *copy = (char *)malloc(len - 1);
    if (!copy) abort();
    memcpy(copy, s + 1, len - 2);
    copy[len - 2] = '\0';
    slong idx = 0;
    char *p = copy;
    fmpz_t c;
    fmpz_init(c);
    while (1) {
        char *comma = strchr(p, ',');
        if (comma) *comma = '\0';
        fmpz_set_str(c, p, 10);
        fmpz_poly_set_coeff_fmpz(out, idx++, c);
        if (!comma) break;
        p = comma + 1;
    }
    fmpz_clear(c);
    free(copy);
}

static void print_fmpz_poly(const fmpz_poly_t p) {
    putchar('[');
    slong len = fmpz_poly_length(p);
    fmpz_t c;
    fmpz_init(c);
    for (slong i = 0; i < len; i++) {
        if (i > 0) putchar(',');
        fmpz_poly_get_coeff_fmpz(c, p, i);
        print_fmpz(c);
    }
    fmpz_clear(c);
    putchar(']');
}

static void parse_fmpq_poly(fmpq_poly_t out, const char *s) {
    fmpq_poly_zero(out);
    size_t len = strlen(s);
    if (len <= 2) return;
    char *copy = (char *)malloc(len - 1);
    if (!copy) abort();
    memcpy(copy, s + 1, len - 2);
    copy[len - 2] = '\0';
    slong idx = 0;
    char *p = copy;
    fmpq_t c;
    fmpq_init(c);
    while (1) {
        char *comma = strchr(p, ',');
        if (comma) *comma = '\0';
        parse_rat(c, p);
        fmpq_poly_set_coeff_fmpq(out, idx++, c);
        if (!comma) break;
        p = comma + 1;
    }
    fmpq_clear(c);
    free(copy);
}

static void print_fmpq_poly(const fmpq_poly_t p) {
    putchar('[');
    slong len = fmpq_poly_length(p);
    fmpq_t c;
    fmpq_init(c);
    for (slong i = 0; i < len; i++) {
        if (i > 0) putchar(',');
        fmpq_poly_get_coeff_fmpq(c, p, i);
        print_fmpq(c);
    }
    fmpq_clear(c);
    putchar(']');
}

typedef struct {
    const nmod_poly_struct *poly;
    slong exp;
} ModFacItem;

static int cmp_mod_fac(const void *va, const void *vb) {
    const ModFacItem *a = (const ModFacItem *)va;
    const ModFacItem *b = (const ModFacItem *)vb;
    slong la = nmod_poly_length(a->poly);
    slong lb = nmod_poly_length(b->poly);
    if (la != lb) return (la < lb) ? -1 : 1;
    for (slong i = 0; i < la; i++) {
        ulong ca = nmod_poly_get_coeff_ui(a->poly, i);
        ulong cb = nmod_poly_get_coeff_ui(b->poly, i);
        if (ca != cb) return (ca < cb) ? -1 : 1;
    }
    return 0;
}

typedef struct {
    const fmpz_poly_struct *poly;
    slong exp;
} IntFacItem;

static int cmp_int_fac(const void *va, const void *vb) {
    const IntFacItem *a = (const IntFacItem *)va;
    const IntFacItem *b = (const IntFacItem *)vb;
    slong la = fmpz_poly_length(a->poly);
    slong lb = fmpz_poly_length(b->poly);
    if (la != lb) return (la < lb) ? -1 : 1;
    fmpz_t ca, cb;
    fmpz_init(ca);
    fmpz_init(cb);
    int r = 0;
    for (slong i = 0; i < la; i++) {
        fmpz_poly_get_coeff_fmpz(ca, a->poly, i);
        fmpz_poly_get_coeff_fmpz(cb, b->poly, i);
        r = fmpz_cmp(ca, cb);
        if (r != 0) break;
    }
    fmpz_clear(ca);
    fmpz_clear(cb);
    return (r < 0) ? -1 : (r > 0 ? 1 : 0);
}

static ordering_t parse_ordering(const char *s) {
    if (strcmp(s, "LEX") == 0) return ORD_LEX;
    if (strcmp(s, "DEGLEX") == 0) return ORD_DEGLEX;
    return ORD_DEGREVLEX;
}

static void parse_fmpz_mpoly(fmpz_mpoly_t out, const fmpz_mpoly_ctx_t ctx, slong nv, const char *s) {
    fmpz_mpoly_zero(out, ctx);
    size_t len = strlen(s);
    if (len <= 2) return;
    char *copy = (char *)malloc(len - 1);
    if (!copy) abort();
    memcpy(copy, s + 1, len - 2);
    copy[len - 2] = '\0';

    fmpz_t c;
    fmpz_init(c);
    ulong *exps = (ulong *)malloc((size_t)nv * sizeof(ulong));
    if (!exps) abort();

    char *p = copy;
    while (1) {
        char *semi = strchr(p, ';');
        if (semi) *semi = '\0';
        char *colon = strchr(p, ':');
        if (!colon) abort();
        *colon = '\0';
        fmpz_set_str(c, p, 10);
        char *ep = colon + 1;
        for (slong v = 0; v < nv; v++) {
            char *comma = strchr(ep, ',');
            if (comma) *comma = '\0';
            exps[v] = (ulong)strtoull(ep, NULL, 10);
            if (comma) ep = comma + 1;
        }
        fmpz_mpoly_t term;
        fmpz_mpoly_init(term, ctx);
        fmpz_mpoly_set_coeff_fmpz_ui(term, c, exps, ctx);
        fmpz_mpoly_add(out, out, term, ctx);
        fmpz_mpoly_clear(term, ctx);
        if (!semi) break;
        p = semi + 1;
    }
    free(exps);
    fmpz_clear(c);
    free(copy);
}

static void print_fmpz_mpoly(const fmpz_mpoly_t poly, const fmpz_mpoly_ctx_t ctx, slong nv) {
    putchar('{');
    slong nterms = fmpz_mpoly_length(poly, ctx);
    fmpz_t c;
    fmpz_init(c);
    ulong *exps = (ulong *)malloc((size_t)nv * sizeof(ulong));
    if (!exps) abort();
    for (slong i = 0; i < nterms; i++) {
        if (i > 0) putchar(';');
        fmpz_mpoly_get_term_coeff_fmpz(c, poly, i, ctx);
        fmpz_mpoly_get_term_exp_ui(exps, poly, i, ctx);
        print_fmpz(c);
        putchar(':');
        for (slong v = 0; v < nv; v++) {
            if (v > 0) putchar(',');
            printf("%" PRIu64, (uint64_t)exps[v]);
        }
    }
    free(exps);
    fmpz_clear(c);
    putchar('}');
}

static void parse_fmpq_mpoly(fmpq_mpoly_t out, const fmpq_mpoly_ctx_t ctx, slong nv, const char *s) {
    fmpq_mpoly_zero(out, ctx);
    size_t len = strlen(s);
    if (len <= 2) return;
    char *copy = (char *)malloc(len - 1);
    if (!copy) abort();
    memcpy(copy, s + 1, len - 2);
    copy[len - 2] = '\0';

    fmpq_t c;
    fmpq_init(c);
    ulong *exps = (ulong *)malloc((size_t)nv * sizeof(ulong));
    if (!exps) abort();

    char *p = copy;
    while (1) {
        char *semi = strchr(p, ';');
        if (semi) *semi = '\0';
        char *colon = strchr(p, ':');
        if (!colon) abort();
        *colon = '\0';
        parse_rat(c, p);
        char *ep = colon + 1;
        for (slong v = 0; v < nv; v++) {
            char *comma = strchr(ep, ',');
            if (comma) *comma = '\0';
            exps[v] = (ulong)strtoull(ep, NULL, 10);
            if (comma) ep = comma + 1;
        }
        fmpq_mpoly_t term;
        fmpq_mpoly_init(term, ctx);
        fmpq_mpoly_set_coeff_fmpq_ui(term, c, exps, ctx);
        fmpq_mpoly_add(out, out, term, ctx);
        fmpq_mpoly_clear(term, ctx);
        if (!semi) break;
        p = semi + 1;
    }
    free(exps);
    fmpq_clear(c);
    free(copy);
}

static void print_fmpq_mpoly(const fmpq_mpoly_t poly, const fmpq_mpoly_ctx_t ctx, slong nv) {
    putchar('{');
    slong nterms = fmpq_mpoly_length(poly, ctx);
    fmpq_t c;
    fmpq_init(c);
    ulong *exps = (ulong *)malloc((size_t)nv * sizeof(ulong));
    if (!exps) abort();
    for (slong i = 0; i < nterms; i++) {
        if (i > 0) putchar(';');
        fmpq_mpoly_get_term_coeff_fmpq(c, poly, i, ctx);
        fmpq_mpoly_get_term_exp_ui(exps, poly, i, ctx);
        print_fmpq(c);
        putchar(':');
        for (slong v = 0; v < nv; v++) {
            if (v > 0) putchar(',');
            printf("%" PRIu64, (uint64_t)exps[v]);
        }
    }
    free(exps);
    fmpq_clear(c);
    putchar('}');
}

static void parse_nmod_mat(nmod_mat_t out, slong rows, slong cols, const char *s) {
    size_t len = strlen(s);
    if (rows == 0 || cols == 0 || len <= 2) return;
    char *copy = (char *)malloc(len - 1);
    if (!copy) abort();
    memcpy(copy, s + 1, len - 2);
    copy[len - 2] = '\0';
    char *rp = copy;
    for (slong r = 0; r < rows; r++) {
        char *semi = strchr(rp, ';');
        if (semi) *semi = '\0';
        char *cp = rp;
        for (slong c = 0; c < cols; c++) {
            char *comma = strchr(cp, ',');
            if (comma) *comma = '\0';
            ulong v = (ulong)strtoull(cp, NULL, 10);
            nmod_mat_set_entry(out, r, c, v % out->mod.n);
            if (comma) cp = comma + 1;
        }
        if (semi) rp = semi + 1;
    }
    free(copy);
}

static void print_nmod_mat(const nmod_mat_t m) {
    putchar('[');
    for (slong r = 0; r < nmod_mat_nrows(m); r++) {
        if (r > 0) putchar(';');
        for (slong c = 0; c < nmod_mat_ncols(m); c++) {
            if (c > 0) putchar(',');
            printf("%" PRIu64, (uint64_t)nmod_mat_get_entry(m, r, c));
        }
    }
    putchar(']');
}

static void parse_fmpz_mat(fmpz_mat_t out, slong rows, slong cols, const char *s) {
    size_t len = strlen(s);
    if (rows == 0 || cols == 0 || len <= 2) return;
    char *copy = (char *)malloc(len - 1);
    if (!copy) abort();
    memcpy(copy, s + 1, len - 2);
    copy[len - 2] = '\0';
    char *rp = copy;
    for (slong r = 0; r < rows; r++) {
        char *semi = strchr(rp, ';');
        if (semi) *semi = '\0';
        char *cp = rp;
        for (slong c = 0; c < cols; c++) {
            char *comma = strchr(cp, ',');
            if (comma) *comma = '\0';
            fmpz_set_str(fmpz_mat_entry(out, r, c), cp, 10);
            if (comma) cp = comma + 1;
        }
        if (semi) rp = semi + 1;
    }
    free(copy);
}

static void print_fmpz_mat(const fmpz_mat_t m) {
    putchar('[');
    for (slong r = 0; r < fmpz_mat_nrows(m); r++) {
        if (r > 0) putchar(';');
        for (slong c = 0; c < fmpz_mat_ncols(m); c++) {
            if (c > 0) putchar(',');
            print_fmpz(fmpz_mat_entry(m, r, c));
        }
    }
    putchar(']');
}

static void parse_fmpq_mat(fmpq_mat_t out, slong rows, slong cols, const char *s) {
    size_t len = strlen(s);
    if (rows == 0 || cols == 0 || len <= 2) return;
    char *copy = (char *)malloc(len - 1);
    if (!copy) abort();
    memcpy(copy, s + 1, len - 2);
    copy[len - 2] = '\0';
    char *rp = copy;
    for (slong r = 0; r < rows; r++) {
        char *semi = strchr(rp, ';');
        if (semi) *semi = '\0';
        char *cp = rp;
        for (slong c = 0; c < cols; c++) {
            char *comma = strchr(cp, ',');
            if (comma) *comma = '\0';
            parse_rat(fmpq_mat_entry(out, r, c), cp);
            if (comma) cp = comma + 1;
        }
        if (semi) rp = semi + 1;
    }
    free(copy);
}

static void print_fmpq_mat(const fmpq_mat_t m) {
    putchar('[');
    for (slong r = 0; r < fmpq_mat_nrows(m); r++) {
        if (r > 0) putchar(';');
        for (slong c = 0; c < fmpq_mat_ncols(m); c++) {
            if (c > 0) putchar(',');
            print_fmpq(fmpq_mat_entry(m, r, c));
        }
    }
    putchar(']');
}

int main(int argc, char **argv) {
    FILE *in = stdin;
    if (argc > 1) {
        in = fopen(argv[1], "r");
        if (!in) {
            perror("fopen");
            return 2;
        }
    }
    static char line[131072];
    static char op[64], s1[32768], s2[32768], s3[32768], s4[32768];

    while (fgets(line, sizeof(line), in) != NULL) {
        int ntok = sscanf(line, "%63s %32767s %32767s %32767s %32767s", op, s1, s2, s3, s4);
        if (ntok < 1) continue;

        if (strcmp(op, "INT_ADD") == 0 || strcmp(op, "INT_SUB") == 0 ||
            strcmp(op, "INT_MUL") == 0 || strcmp(op, "INT_GCD") == 0 ||
            strcmp(op, "INT_LCM") == 0) {
            fmpz_t a, b, r;
            fmpz_init(a);
            fmpz_init(b);
            fmpz_init(r);
            fmpz_set_str(a, s1, 10);
            fmpz_set_str(b, s2, 10);
            if (strcmp(op, "INT_ADD") == 0) fmpz_add(r, a, b);
            else if (strcmp(op, "INT_SUB") == 0) fmpz_sub(r, a, b);
            else if (strcmp(op, "INT_MUL") == 0) fmpz_mul(r, a, b);
            else if (strcmp(op, "INT_GCD") == 0) fmpz_gcd(r, a, b);
            else fmpz_lcm(r, a, b);
            print_fmpz(r);
            putchar('\n');
            fmpz_clear(a);
            fmpz_clear(b);
            fmpz_clear(r);
        } else if (strcmp(op, "INT_DIVREM_T") == 0 || strcmp(op, "INT_DIVREM_F") == 0) {
            fmpz_t n, d, q, r;
            fmpz_init(n);
            fmpz_init(d);
            fmpz_init(q);
            fmpz_init(r);
            fmpz_set_str(n, s1, 10);
            fmpz_set_str(d, s2, 10);
            if (strcmp(op, "INT_DIVREM_T") == 0) {
                fmpz_tdiv_qr(q, r, n, d);
            } else {
                fmpz_fdiv_qr(q, r, n, d);
            }
            print_fmpz(q);
            putchar(' ');
            print_fmpz(r);
            putchar('\n');
            fmpz_clear(n);
            fmpz_clear(d);
            fmpz_clear(q);
            fmpz_clear(r);
        } else if (strcmp(op, "INT_POW") == 0) {
            fmpz_t base, r;
            fmpz_init(base);
            fmpz_init(r);
            fmpz_set_str(base, s1, 10);
            unsigned long long exp = strtoull(s2, NULL, 10);
            fmpz_pow_ui(r, base, (ulong)exp);
            print_fmpz(r);
            putchar('\n');
            fmpz_clear(base);
            fmpz_clear(r);
        } else if (strcmp(op, "INT_SQRTREM") == 0) {
            fmpz_t a, root, rem;
            fmpz_init(a);
            fmpz_init(root);
            fmpz_init(rem);
            fmpz_set_str(a, s1, 10);
            fmpz_sqrtrem(root, rem, a);
            print_fmpz(root);
            putchar(' ');
            print_fmpz(rem);
            putchar('\n');
            fmpz_clear(a);
            fmpz_clear(root);
            fmpz_clear(rem);
        } else if (strcmp(op, "RAT_ADD") == 0 || strcmp(op, "RAT_SUB") == 0 ||
                   strcmp(op, "RAT_MUL") == 0 || strcmp(op, "RAT_DIV") == 0) {
            fmpq_t a, b, r;
            fmpq_init(a);
            fmpq_init(b);
            fmpq_init(r);
            parse_rat(a, s1);
            parse_rat(b, s2);
            if (strcmp(op, "RAT_ADD") == 0) fmpq_add(r, a, b);
            else if (strcmp(op, "RAT_SUB") == 0) fmpq_sub(r, a, b);
            else if (strcmp(op, "RAT_MUL") == 0) fmpq_mul(r, a, b);
            else fmpq_div(r, a, b);
            print_fmpq(r);
            putchar('\n');
            fmpq_clear(a);
            fmpq_clear(b);
            fmpq_clear(r);
        } else if (strcmp(op, "RAT_POW") == 0) {
            fmpq_t a, r;
            fmpq_init(a);
            fmpq_init(r);
            parse_rat(a, s1);
            long long exp = strtoll(s2, NULL, 10);
            fmpq_pow_si(r, a, (slong)exp);
            print_fmpq(r);
            putchar('\n');
            fmpq_clear(a);
            fmpq_clear(r);
        } else if (strcmp(op, "MOD_OPS") == 0) {
            ulong m = (ulong)strtoull(s1, NULL, 10);
            ulong a_raw = (ulong)strtoull(s2, NULL, 10);
            ulong b_raw = (ulong)strtoull(s3, NULL, 10);
            ulong e = (ulong)strtoull(s4, NULL, 10);
            nmod_t mod;
            nmod_init(&mod, m);
            ulong a = a_raw % m;
            ulong b = b_raw % m;
            ulong s_add = nmod_add(a, b, mod);
            ulong s_sub = nmod_sub(a, b, mod);
            ulong s_mul = nmod_mul(a, b, mod);
            ulong s_pow = nmod_pow_ui(a, e, mod);
            if (m == 1) {
                printf("%" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 " 0\n",
                       (uint64_t)s_add, (uint64_t)s_sub, (uint64_t)s_mul, (uint64_t)s_pow);
            } else if (n_gcd(a, m) == 1) {
                ulong iv = nmod_inv(a, mod);
                printf("%" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 "\n",
                       (uint64_t)s_add, (uint64_t)s_sub, (uint64_t)s_mul, (uint64_t)s_pow, (uint64_t)iv);
            } else {
                printf("%" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 " NONE\n",
                       (uint64_t)s_add, (uint64_t)s_sub, (uint64_t)s_mul, (uint64_t)s_pow);
            }
        } else if (strcmp(op, "PRIME") == 0) {
            ulong n = (ulong)strtoull(s1, NULL, 10);
            int is_p = n_is_prime(n) ? 1 : 0;
            if (n >= 18446744073709551557ULL) {
                printf("%d NONE\n", is_p);
            } else {
                ulong np = n_nextprime(n, 0);
                printf("%d %" PRIu64 "\n", is_p, (uint64_t)np);
            }
        } else if (strcmp(op, "PMOD_OPS") == 0) {
            ulong p = (ulong)strtoull(s1, NULL, 10);
            nmod_poly_t a, b, p_add, p_sub, p_mul, q, r, g;
            nmod_poly_init(a, p);
            nmod_poly_init(b, p);
            nmod_poly_init(p_add, p);
            nmod_poly_init(p_sub, p);
            nmod_poly_init(p_mul, p);
            nmod_poly_init(q, p);
            nmod_poly_init(r, p);
            nmod_poly_init(g, p);
            parse_nmod_poly(a, s2);
            parse_nmod_poly(b, s3);

            nmod_poly_add(p_add, a, b);
            nmod_poly_sub(p_sub, a, b);
            nmod_poly_mul(p_mul, a, b);
            nmod_poly_gcd(g, a, b);

            print_nmod_poly(p_add);
            putchar(' ');
            print_nmod_poly(p_sub);
            putchar(' ');
            print_nmod_poly(p_mul);
            putchar(' ');
            if (!nmod_poly_is_zero(b)) {
                nmod_poly_divrem(q, r, a, b);
                print_nmod_poly(q);
                putchar(' ');
                print_nmod_poly(r);
            } else {
                fputs("NONE NONE", stdout);
            }
            putchar(' ');
            print_nmod_poly(g);
            putchar('\n');

            nmod_poly_clear(a);
            nmod_poly_clear(b);
            nmod_poly_clear(p_add);
            nmod_poly_clear(p_sub);
            nmod_poly_clear(p_mul);
            nmod_poly_clear(q);
            nmod_poly_clear(r);
            nmod_poly_clear(g);
        } else if (strcmp(op, "PMOD_FACTOR") == 0) {
            ulong p = (ulong)strtoull(s1, NULL, 10);
            nmod_poly_t f;
            nmod_poly_init(f, p);
            parse_nmod_poly(f, s2);

            nmod_poly_factor_t fac;
            nmod_poly_factor_init(fac);
            ulong lc = nmod_poly_factor(fac, f);
            printf("%" PRIu64, (uint64_t)lc);

            if (fac->num > 0) {
                ModFacItem *items = (ModFacItem *)malloc((size_t)fac->num * sizeof(ModFacItem));
                if (!items) abort();
                for (slong i = 0; i < fac->num; i++) {
                    items[i].poly = &fac->p[i];
                    items[i].exp = fac->exp[i];
                }
                qsort(items, (size_t)fac->num, sizeof(ModFacItem), cmp_mod_fac);
                for (slong i = 0; i < fac->num; i++) {
                    putchar(' ');
                    print_nmod_poly(items[i].poly);
                    printf("^%" PRId64, (int64_t)items[i].exp);
                }
                free(items);
            }
            putchar('\n');
            nmod_poly_factor_clear(fac);
            nmod_poly_clear(f);
        } else if (strcmp(op, "PINT_OPS") == 0) {
            fmpz_poly_t a, b, p_add, p_sub, p_mul, g;
            fmpz_t res, disc;
            fmpz_poly_init(a);
            fmpz_poly_init(b);
            fmpz_poly_init(p_add);
            fmpz_poly_init(p_sub);
            fmpz_poly_init(p_mul);
            fmpz_poly_init(g);
            fmpz_init(res);
            fmpz_init(disc);
            parse_fmpz_poly(a, s1);
            parse_fmpz_poly(b, s2);

            fmpz_poly_add(p_add, a, b);
            fmpz_poly_sub(p_sub, a, b);
            fmpz_poly_mul(p_mul, a, b);
            fmpz_poly_gcd(g, a, b);
            fmpz_poly_resultant(res, a, b);
            fmpz_poly_discriminant(disc, a);

            print_fmpz_poly(p_add);
            putchar(' ');
            print_fmpz_poly(p_sub);
            putchar(' ');
            print_fmpz_poly(p_mul);
            putchar(' ');
            print_fmpz_poly(g);
            putchar(' ');
            print_fmpz(res);
            putchar(' ');
            print_fmpz(disc);
            putchar('\n');

            fmpz_poly_clear(a);
            fmpz_poly_clear(b);
            fmpz_poly_clear(p_add);
            fmpz_poly_clear(p_sub);
            fmpz_poly_clear(p_mul);
            fmpz_poly_clear(g);
            fmpz_clear(res);
            fmpz_clear(disc);
        } else if (strcmp(op, "PINT_FACTOR") == 0) {
            fmpz_poly_t f;
            fmpz_poly_init(f);
            parse_fmpz_poly(f, s1);

            fmpz_poly_factor_t fac;
            fmpz_poly_factor_init(fac);
            fmpz_poly_factor(fac, f);

            print_fmpz(&fac->c);
            if (fac->num > 0) {
                IntFacItem *items = (IntFacItem *)malloc((size_t)fac->num * sizeof(IntFacItem));
                if (!items) abort();
                for (slong i = 0; i < fac->num; i++) {
                    items[i].poly = &fac->p[i];
                    items[i].exp = fac->exp[i];
                }
                qsort(items, (size_t)fac->num, sizeof(IntFacItem), cmp_int_fac);
                for (slong i = 0; i < fac->num; i++) {
                    putchar(' ');
                    print_fmpz_poly(items[i].poly);
                    printf("^%" PRId64, (int64_t)items[i].exp);
                }
                free(items);
            }
            putchar('\n');
            fmpz_poly_factor_clear(fac);
            fmpz_poly_clear(f);
        } else if (strcmp(op, "PRAT_OPS") == 0) {
            fmpq_poly_t a, b, p_add, p_sub, p_mul, q, r, g, da, ia;
            fmpq_t res;
            fmpq_poly_init(a);
            fmpq_poly_init(b);
            fmpq_poly_init(p_add);
            fmpq_poly_init(p_sub);
            fmpq_poly_init(p_mul);
            fmpq_poly_init(q);
            fmpq_poly_init(r);
            fmpq_poly_init(g);
            fmpq_poly_init(da);
            fmpq_poly_init(ia);
            fmpq_init(res);
            parse_fmpq_poly(a, s1);
            parse_fmpq_poly(b, s2);

            fmpq_poly_add(p_add, a, b);
            fmpq_poly_sub(p_sub, a, b);
            fmpq_poly_mul(p_mul, a, b);
            fmpq_poly_gcd(g, a, b);
            fmpq_poly_resultant(res, a, b);
            fmpq_poly_derivative(da, a);
            fmpq_poly_integral(ia, a);

            print_fmpq_poly(p_add);
            putchar(' ');
            print_fmpq_poly(p_sub);
            putchar(' ');
            print_fmpq_poly(p_mul);
            putchar(' ');
            if (!fmpq_poly_is_zero(b)) {
                fmpq_poly_divrem(q, r, a, b);
                print_fmpq_poly(q);
                putchar(' ');
                print_fmpq_poly(r);
            } else {
                fputs("NONE NONE", stdout);
            }
            putchar(' ');
            print_fmpq_poly(g);
            putchar(' ');
            print_fmpq(res);
            putchar(' ');
            print_fmpq_poly(da);
            putchar(' ');
            print_fmpq_poly(ia);
            putchar('\n');

            fmpq_poly_clear(a);
            fmpq_poly_clear(b);
            fmpq_poly_clear(p_add);
            fmpq_poly_clear(p_sub);
            fmpq_poly_clear(p_mul);
            fmpq_poly_clear(q);
            fmpq_poly_clear(r);
            fmpq_poly_clear(g);
            fmpq_poly_clear(da);
            fmpq_poly_clear(ia);
            fmpq_clear(res);
        } else if (strcmp(op, "PRAT_SERIES") == 0) {
            slong n = (slong)strtoll(s2, NULL, 10);
            fmpq_poly_t f, res;
            fmpq_poly_init(f);
            fmpq_poly_init(res);
            parse_fmpq_poly(f, s3);

            if (strcmp(s1, "INV") == 0) fmpq_poly_inv_series(res, f, n);
            else if (strcmp(s1, "EXP") == 0) fmpq_poly_exp_series(res, f, n);
            else if (strcmp(s1, "LOG") == 0) fmpq_poly_log_series(res, f, n);
            else if (strcmp(s1, "SIN") == 0) fmpq_poly_sin_series(res, f, n);
            else if (strcmp(s1, "COS") == 0) fmpq_poly_cos_series(res, f, n);
            else if (strcmp(s1, "TAN") == 0) fmpq_poly_tan_series(res, f, n);
            else if (strcmp(s1, "ASIN") == 0) fmpq_poly_asin_series(res, f, n);
            else if (strcmp(s1, "ATAN") == 0) fmpq_poly_atan_series(res, f, n);
            else if (strcmp(s1, "SINH") == 0) fmpq_poly_sinh_series(res, f, n);
            else if (strcmp(s1, "COSH") == 0) fmpq_poly_cosh_series(res, f, n);
            else if (strcmp(s1, "TANH") == 0) fmpq_poly_tanh_series(res, f, n);
            else if (strcmp(s1, "SQRT") == 0) fmpq_poly_sqrt_series(res, f, n);
            else if (strcmp(s1, "REVERT") == 0) fmpq_poly_revert_series(res, f, n);
            else {
                fprintf(stderr, "Unknown series op: %s\n", s1);
                return 2;
            }
            print_fmpq_poly(res);
            putchar('\n');
            fmpq_poly_clear(f);
            fmpq_poly_clear(res);
        } else if (strcmp(op, "PRAT_ORTHO") == 0) {
            ulong n = (ulong)strtoull(s2, NULL, 10);
            fmpq_poly_t res;
            fmpq_poly_init(res);
            if (strcmp(s1, "LEGENDRE") == 0) fmpq_poly_legendre_p(res, n);
            else if (strcmp(s1, "LAGUERRE") == 0) fmpq_poly_laguerre_l(res, n);
            else if (strcmp(s1, "CHEBYSHEV_U") == 0) {
                fmpz_poly_t zp;
                fmpz_poly_init(zp);
                fmpz_poly_chebyshev_u(zp, n);
                fmpq_poly_set_fmpz_poly(res, zp);
                fmpz_poly_clear(zp);
            } else {
                fprintf(stderr, "Unknown ortho op: %s\n", s1);
                return 2;
            }
            print_fmpq_poly(res);
            putchar('\n');
            fmpq_poly_clear(res);
        } else if (strcmp(op, "PINT_EXTRA") == 0) {
            fmpz_poly_t a, b, p_lcm, p_sh, p_rev, p_ml;
            fmpz_t c_val;
            fmpz_poly_init(a);
            fmpz_poly_init(b);
            fmpz_poly_init(p_lcm);
            fmpz_poly_init(p_sh);
            fmpz_poly_init(p_rev);
            fmpz_poly_init(p_ml);
            fmpz_init(c_val);
            parse_fmpz_poly(a, s1);
            parse_fmpz_poly(b, s2);
            fmpz_set_si(c_val, (slong)strtoll(s3, NULL, 10));
            slong rev_n = (slong)strtoll(s4, NULL, 10);

            fmpz_poly_lcm(p_lcm, a, b);
            fmpz_poly_taylor_shift(p_sh, a, c_val);
            fmpz_poly_reverse(p_rev, a, rev_n + 1);
            fmpz_poly_mullow(p_ml, a, b, rev_n);

            print_fmpz_poly(p_lcm);
            putchar(' ');
            print_fmpz_poly(p_sh);
            putchar(' ');
            print_fmpz_poly(p_rev);
            putchar(' ');
            print_fmpz_poly(p_ml);
            putchar('\n');

            fmpz_clear(c_val);
            fmpz_poly_clear(a);
            fmpz_poly_clear(b);
            fmpz_poly_clear(p_lcm);
            fmpz_poly_clear(p_sh);
            fmpz_poly_clear(p_rev);
            fmpz_poly_clear(p_ml);
        } else if (strcmp(op, "MPINT_OPS") == 0) {
            slong nv = (slong)strtoll(s1, NULL, 10);
            ordering_t ord = parse_ordering(s2);
            fmpz_mpoly_ctx_t ctx;
            fmpz_mpoly_ctx_init(ctx, nv, ord);
            fmpz_mpoly_t a, b, p_add, p_sub, p_mul, g, da0;
            fmpz_mpoly_init(a, ctx);
            fmpz_mpoly_init(b, ctx);
            fmpz_mpoly_init(p_add, ctx);
            fmpz_mpoly_init(p_sub, ctx);
            fmpz_mpoly_init(p_mul, ctx);
            fmpz_mpoly_init(g, ctx);
            fmpz_mpoly_init(da0, ctx);

            parse_fmpz_mpoly(a, ctx, nv, s3);
            parse_fmpz_mpoly(b, ctx, nv, s4);

            fmpz_mpoly_add(p_add, a, b, ctx);
            fmpz_mpoly_sub(p_sub, a, b, ctx);
            fmpz_mpoly_mul(p_mul, a, b, ctx);
            if (!fmpz_mpoly_gcd(g, a, b, ctx)) abort();
            fmpz_mpoly_derivative(da0, a, 0, ctx);

            print_fmpz_mpoly(p_add, ctx, nv);
            putchar(' ');
            print_fmpz_mpoly(p_sub, ctx, nv);
            putchar(' ');
            print_fmpz_mpoly(p_mul, ctx, nv);
            putchar(' ');
            print_fmpz_mpoly(g, ctx, nv);
            putchar(' ');
            print_fmpz_mpoly(da0, ctx, nv);
            putchar('\n');

            fmpz_mpoly_clear(a, ctx);
            fmpz_mpoly_clear(b, ctx);
            fmpz_mpoly_clear(p_add, ctx);
            fmpz_mpoly_clear(p_sub, ctx);
            fmpz_mpoly_clear(p_mul, ctx);
            fmpz_mpoly_clear(g, ctx);
            fmpz_mpoly_clear(da0, ctx);
            fmpz_mpoly_ctx_clear(ctx);
        } else if (strcmp(op, "MPINT_DIVEXACT") == 0) {
            slong nv = (slong)strtoll(s1, NULL, 10);
            ordering_t ord = parse_ordering(s2);
            fmpz_mpoly_ctx_t ctx;
            fmpz_mpoly_ctx_init(ctx, nv, ord);
            fmpz_mpoly_t a, b, q;
            fmpz_mpoly_init(a, ctx);
            fmpz_mpoly_init(b, ctx);
            fmpz_mpoly_init(q, ctx);

            parse_fmpz_mpoly(a, ctx, nv, s3);
            parse_fmpz_mpoly(b, ctx, nv, s4);

            if (fmpz_mpoly_divides(q, a, b, ctx)) {
                print_fmpz_mpoly(q, ctx, nv);
            } else {
                fputs("NON_EXACT", stdout);
            }
            putchar('\n');

            fmpz_mpoly_clear(a, ctx);
            fmpz_mpoly_clear(b, ctx);
            fmpz_mpoly_clear(q, ctx);
            fmpz_mpoly_ctx_clear(ctx);
        } else if (strcmp(op, "MPINT_FACTOR") == 0 || strcmp(op, "MPINT_FACTOR_PROD") == 0) {
            slong nv = (slong)strtoll(s1, NULL, 10);
            ordering_t ord = parse_ordering(s2);
            fmpz_mpoly_ctx_t ctx;
            fmpz_mpoly_ctx_init(ctx, nv, ord);
            fmpz_mpoly_t f, g, prod;
            fmpz_mpoly_init(f, ctx);
            fmpz_mpoly_init(g, ctx);
            fmpz_mpoly_init(prod, ctx);

            parse_fmpz_mpoly(f, ctx, nv, s3);
            if (strcmp(op, "MPINT_FACTOR_PROD") == 0) {
                parse_fmpz_mpoly(g, ctx, nv, s4);
                fmpz_mpoly_mul(prod, f, g, ctx);
                fmpz_mpoly_swap(f, prod, ctx);
            }

            fmpz_mpoly_factor_t fac;
            fmpz_mpoly_factor_init(fac, ctx);
            if (!fmpz_mpoly_factor(fac, f, ctx)) abort();

            fmpz_t content, lc_tmp;
            fmpz_init(content);
            fmpz_init(lc_tmp);
            fmpz_mpoly_factor_get_constant_fmpz(content, fac, ctx);
            slong nfac = fmpz_mpoly_factor_length(fac, ctx);

            char **strs = nfac > 0 ? (char **)malloc((size_t)nfac * sizeof(char *)) : NULL;
            fmpz_mpoly_t base;
            fmpz_mpoly_init(base, ctx);
            for (slong i = 0; i < nfac; i++) {
                fmpz_mpoly_factor_get_base(base, fac, i, ctx);
                ulong e = (ulong)fmpz_mpoly_factor_get_exp_si(fac, i, ctx);
                if (fmpz_mpoly_length(base, ctx) > 0) {
                    fmpz_mpoly_get_term_coeff_fmpz(lc_tmp, base, 0, ctx);
                    if (fmpz_sgn(lc_tmp) < 0) {
                        fmpz_mpoly_neg(base, base, ctx);
                        if ((e & 1) == 1) fmpz_neg(content, content);
                    }
                }
                strs[i] = format_fmpz_mpoly_str(base, ctx, nv, e);
            }
            if (nfac > 1) qsort(strs, (size_t)nfac, sizeof(char *), cmp_cstr_ptr);

            print_fmpz(content);
            for (slong i = 0; i < nfac; i++) {
                putchar(' ');
                fputs(strs[i], stdout);
                free(strs[i]);
            }
            free(strs);
            putchar('\n');

            fmpz_mpoly_clear(base, ctx);
            fmpz_clear(content);
            fmpz_clear(lc_tmp);
            fmpz_mpoly_factor_clear(fac, ctx);
            fmpz_mpoly_clear(f, ctx);
            fmpz_mpoly_clear(g, ctx);
            fmpz_mpoly_clear(prod, ctx);
            fmpz_mpoly_ctx_clear(ctx);
        } else if (strcmp(op, "MPRAT_OPS") == 0) {
            slong nv = (slong)strtoll(s1, NULL, 10);
            ordering_t ord = parse_ordering(s2);
            fmpq_mpoly_ctx_t ctx;
            fmpq_mpoly_ctx_init(ctx, nv, ord);
            fmpq_mpoly_t a, b, p_add, p_sub, p_mul, g;
            fmpq_mpoly_init(a, ctx);
            fmpq_mpoly_init(b, ctx);
            fmpq_mpoly_init(p_add, ctx);
            fmpq_mpoly_init(p_sub, ctx);
            fmpq_mpoly_init(p_mul, ctx);
            fmpq_mpoly_init(g, ctx);

            parse_fmpq_mpoly(a, ctx, nv, s3);
            parse_fmpq_mpoly(b, ctx, nv, s4);

            fmpq_mpoly_add(p_add, a, b, ctx);
            fmpq_mpoly_sub(p_sub, a, b, ctx);
            fmpq_mpoly_mul(p_mul, a, b, ctx);
            if (!fmpq_mpoly_gcd(g, a, b, ctx)) abort();

            print_fmpq_mpoly(p_add, ctx, nv);
            putchar(' ');
            print_fmpq_mpoly(p_sub, ctx, nv);
            putchar(' ');
            print_fmpq_mpoly(p_mul, ctx, nv);
            putchar(' ');
            print_fmpq_mpoly(g, ctx, nv);
            putchar('\n');

            fmpq_mpoly_clear(a, ctx);
            fmpq_mpoly_clear(b, ctx);
            fmpq_mpoly_clear(p_add, ctx);
            fmpq_mpoly_clear(p_sub, ctx);
            fmpq_mpoly_clear(p_mul, ctx);
            fmpq_mpoly_clear(g, ctx);
            fmpq_mpoly_ctx_clear(ctx);
        } else if (strcmp(op, "MATMOD_SQ") == 0) {
            ulong p = (ulong)strtoull(s1, NULL, 10);
            slong n = (slong)strtoll(s2, NULL, 10);
            nmod_mat_t a, b, m_add, m_sub, m_mul, rr, inv_m;
            nmod_mat_init(a, n, n, p);
            nmod_mat_init(b, n, n, p);
            nmod_mat_init(m_add, n, n, p);
            nmod_mat_init(m_sub, n, n, p);
            nmod_mat_init(m_mul, n, n, p);
            nmod_mat_init(rr, n, n, p);
            nmod_mat_init(inv_m, n, n, p);
            nmod_poly_t cp;
            nmod_poly_init(cp, p);

            parse_nmod_mat(a, n, n, s3);
            parse_nmod_mat(b, n, n, s4);

            nmod_mat_add(m_add, a, b);
            nmod_mat_sub(m_sub, a, b);
            nmod_mat_mul(m_mul, a, b);
            ulong d = nmod_mat_det(a);
            nmod_mat_set(rr, a);
            slong rk = nmod_mat_rref(rr);
            nmod_mat_charpoly(cp, a);

            print_nmod_mat(m_add);
            putchar(' ');
            print_nmod_mat(m_sub);
            putchar(' ');
            print_nmod_mat(m_mul);
            printf(" %" PRIu64 " %" PRId64 " ", (uint64_t)d, (int64_t)rk);
            print_nmod_mat(rr);
            putchar(' ');
            print_nmod_poly(cp);
            putchar(' ');
            if (nmod_mat_inv(inv_m, a)) {
                print_nmod_mat(inv_m);
            } else {
                fputs("SING", stdout);
            }
            putchar('\n');

            nmod_poly_clear(cp);
            nmod_mat_clear(a);
            nmod_mat_clear(b);
            nmod_mat_clear(m_add);
            nmod_mat_clear(m_sub);
            nmod_mat_clear(m_mul);
            nmod_mat_clear(rr);
            nmod_mat_clear(inv_m);
        } else if (strcmp(op, "MATINT_SQ") == 0) {
            slong n = (slong)strtoll(s1, NULL, 10);
            fmpz_mat_t a, b, m_add, m_sub, m_mul;
            fmpz_mat_init(a, n, n);
            fmpz_mat_init(b, n, n);
            fmpz_mat_init(m_add, n, n);
            fmpz_mat_init(m_sub, n, n);
            fmpz_mat_init(m_mul, n, n);
            fmpz_t d;
            fmpz_init(d);
            fmpz_poly_t cp;
            fmpz_poly_init(cp);

            parse_fmpz_mat(a, n, n, s2);
            parse_fmpz_mat(b, n, n, s3);

            fmpz_mat_add(m_add, a, b);
            fmpz_mat_sub(m_sub, a, b);
            fmpz_mat_mul(m_mul, a, b);
            fmpz_mat_det(d, a);
            slong rk = fmpz_mat_rank(a);
            fmpz_mat_charpoly(cp, a);

            print_fmpz_mat(m_add);
            putchar(' ');
            print_fmpz_mat(m_sub);
            putchar(' ');
            print_fmpz_mat(m_mul);
            putchar(' ');
            print_fmpz(d);
            printf(" %" PRId64 " ", (int64_t)rk);
            print_fmpz_poly(cp);
            putchar('\n');

            fmpz_poly_clear(cp);
            fmpz_clear(d);
            fmpz_mat_clear(a);
            fmpz_mat_clear(b);
            fmpz_mat_clear(m_add);
            fmpz_mat_clear(m_sub);
            fmpz_mat_clear(m_mul);
        } else if (strcmp(op, "MATRAT_SQ") == 0) {
            slong n = (slong)strtoll(s1, NULL, 10);
            fmpq_mat_t a, b, m_add, m_sub, m_mul, rr, inv_m;
            fmpq_mat_init(a, n, n);
            fmpq_mat_init(b, n, n);
            fmpq_mat_init(m_add, n, n);
            fmpq_mat_init(m_sub, n, n);
            fmpq_mat_init(m_mul, n, n);
            fmpq_mat_init(rr, n, n);
            fmpq_mat_init(inv_m, n, n);
            fmpq_t d;
            fmpq_init(d);
            fmpq_poly_t cp;
            fmpq_poly_init(cp);

            parse_fmpq_mat(a, n, n, s2);
            parse_fmpq_mat(b, n, n, s3);

            fmpq_mat_add(m_add, a, b);
            fmpq_mat_sub(m_sub, a, b);
            fmpq_mat_mul(m_mul, a, b);
            fmpq_mat_det(d, a);
            slong rk = fmpq_mat_rref(rr, a);
            fmpq_mat_charpoly(cp, a);

            print_fmpq_mat(m_add);
            putchar(' ');
            print_fmpq_mat(m_sub);
            putchar(' ');
            print_fmpq_mat(m_mul);
            putchar(' ');
            print_fmpq(d);
            printf(" %" PRId64 " ", (int64_t)rk);
            print_fmpq_mat(rr);
            putchar(' ');
            print_fmpq_poly(cp);
            putchar(' ');
            if (fmpq_mat_inv(inv_m, a)) {
                print_fmpq_mat(inv_m);
            } else {
                fputs("SING", stdout);
            }
            putchar('\n');

            fmpq_poly_clear(cp);
            fmpq_clear(d);
            fmpq_mat_clear(a);
            fmpq_mat_clear(b);
            fmpq_mat_clear(m_add);
            fmpq_mat_clear(m_sub);
            fmpq_mat_clear(m_mul);
            fmpq_mat_clear(rr);
            fmpq_mat_clear(inv_m);
        } else if (strcmp(op, "MATRAT_SOLVE") == 0) {
            slong n = (slong)strtoll(s1, NULL, 10);
            slong k = (slong)strtoll(s2, NULL, 10);
            fmpq_mat_t a, b, x;
            fmpq_mat_init(a, n, n);
            fmpq_mat_init(b, n, k);
            fmpq_mat_init(x, n, k);

            parse_fmpq_mat(a, n, n, s3);
            parse_fmpq_mat(b, n, k, s4);

            if (fmpq_mat_solve_fraction_free(x, a, b)) {
                fputs("UNIQUE ", stdout);
                print_fmpq_mat(x);
            } else {
                fputs("SING", stdout);
            }
            putchar('\n');

            fmpq_mat_clear(a);
            fmpq_mat_clear(b);
            fmpq_mat_clear(x);
        } else {
            fprintf(stderr, "Unknown op: %s\n", op);
            return 2;
        }
    }

    flint_cleanup();
    return 0;
}

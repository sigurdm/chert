/* SPDX-License-Identifier: MIT OR Apache-2.0 */
#include "chert.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(cond)                                                            \
    do {                                                                       \
        if (!(cond)) {                                                         \
            fprintf(stderr, "FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);    \
            return 1;                                                          \
        }                                                                      \
    } while (0)

int main(void) {
    CHECK(strcmp(chert_version(), "0.1.0") == 0);

    /* Scratch buffer allocator (for freestanding WASM / FFI hosts) */
    int64_t *scratch = (int64_t *)chert_alloc_scratch(sizeof(int64_t) * 4);
    CHECK(scratch != NULL);
    CHECK(((uintptr_t)scratch % 8) == 0);
    scratch[0] = 42;
    scratch[3] = -7;
    chert_free_scratch(scratch, sizeof(int64_t) * 4);
    CHECK(chert_alloc_scratch(0) == NULL);

    /* Null pointer checks */
    CHECK(chert_integer_create(NULL) == CHERT_ERR_NULL_ARG);
    CHECK(chert_rational_from_i64(1, 0, NULL) == CHERT_ERR_NULL_ARG);

    /* Layer 0: Integer + wire round-trip */
    ChertInteger *a = NULL, *b = NULL, *c = NULL, *q = NULL, *r = NULL;
    CHECK(chert_integer_from_str("123456789012345678901234567890", 30, 10, &a) == CHERT_OK);
    CHECK(chert_integer_from_i64(-987654321, &b) == CHERT_OK);
    CHECK(chert_integer_create(&c) == CHERT_OK);
    CHECK(chert_integer_create(&q) == CHERT_OK);
    CHECK(chert_integer_create(&r) == CHERT_OK);

    CHECK(chert_integer_mul(c, a, b) == CHERT_OK);
    CHECK(chert_integer_divrem_trunc(q, r, c, b) == CHERT_OK);

    int32_t cmp = 99;
    CHECK(chert_integer_cmp(q, a, &cmp) == CHERT_OK && cmp == 0);

    uint8_t *wbuf = NULL;
    size_t wlen = 0;
    CHECK(chert_integer_to_wire(a, &wbuf, &wlen) == CHERT_OK);
    ChertInteger *a_rt = NULL;
    CHECK(chert_integer_from_wire(wbuf, wlen, &a_rt) == CHERT_OK);
    CHECK(chert_integer_cmp(a, a_rt, &cmp) == CHERT_OK && cmp == 0);
    chert_free_bytes(wbuf, wlen);
    chert_integer_destroy(a_rt);

    /* Layer 0: Rational */
    ChertRational *x = NULL, *y = NULL, *z = NULL;
    CHECK(chert_rational_from_i64(1, 0, &x) == CHERT_ERR_DIV_BY_ZERO);
    CHECK(chert_rational_from_i64(2, 6, &x) == CHERT_OK);
    CHECK(chert_rational_from_str("-5/6", 4, 10, &y) == CHERT_OK);
    CHECK(chert_rational_create(&z) == CHERT_OK);
    CHECK(chert_rational_add(z, x, y) == CHERT_OK);
    double d = 0.0;
    CHECK(chert_rational_to_f64(z, &d) == CHERT_OK && fabs(d - (-0.5)) < 1e-15);

    /* Layer 1: PolynomialInteger factorization + PolynomialRational series & Legendre */
    const int64_t p_coeffs[] = { -4, 0, 1 }; /* x^2 - 4 = (x - 2)(x + 2) */
    ChertPolynomialInteger *pi = NULL;
    CHECK(chert_polynomial_integer_from_i64(p_coeffs, 3, &pi) == CHERT_OK);
    CHECK(chert_polynomial_integer_degree(pi) == 2);

    ChertPolynomialFactorization *fac = NULL;
    CHECK(chert_polynomial_integer_factor(pi, &fac) == CHERT_OK);
    CHECK(chert_polynomial_factorization_count(fac) == 2);
    ChertPolynomialInteger *f0 = NULL;
    uint32_t e0 = 0;
    CHECK(chert_polynomial_factorization_get(fac, 0, &f0, &e0) == CHERT_OK);
    CHECK(chert_polynomial_integer_degree(f0) == 1 && e0 == 1);
    chert_polynomial_integer_destroy(f0);
    chert_polynomial_factorization_destroy(fac);

    const int64_t x_coeffs[] = { 0, 1 };
    ChertPolynomialRational *px = NULL, *exp_x = NULL, *log_exp = NULL;
    CHECK(chert_polynomial_rational_from_i64(x_coeffs, 2, &px) == CHERT_OK);
    CHECK(chert_polynomial_rational_exp_series(px, 8, &exp_x) == CHERT_OK);
    CHECK(chert_polynomial_rational_log_series(exp_x, 8, &log_exp) == CHERT_OK);
    CHECK(chert_polynomial_rational_degree(log_exp) == 1);

    ChertPolynomialRational *leg4 = NULL;
    CHECK(chert_polynomial_rational_legendre_p(4, &leg4) == CHERT_OK);
    CHECK(chert_polynomial_rational_degree(leg4) == 4);

    /* Layer 2: MultivariatePolynomialInteger mul, divExact, gcd, wire */
    const int64_t mc1[] = { 1, -1 };
    const uint32_t me1[] = { 1, 0, 0, 1 }; /* x - y */
    const int64_t mc2[] = { 1, 1 };
    const uint32_t me2[] = { 1, 0, 0, 1 }; /* x + y */
    ChertMultivariatePolynomialInteger *mp1 = NULL, *mp2 = NULL, *mprod = NULL, *mgcd = NULL;
    CHECK(chert_multivariate_polynomial_integer_from_i64(2, CHERT_ORDER_DEGREVLEX, mc1, me1, 2, &mp1) == CHERT_OK);
    CHECK(chert_multivariate_polynomial_integer_from_i64(2, CHERT_ORDER_DEGREVLEX, mc2, me2, 2, &mp2) == CHERT_OK);
    CHECK(chert_multivariate_polynomial_integer_mul(mp1, mp2, &mprod) == CHERT_OK);
    CHECK(chert_multivariate_polynomial_integer_len(mprod) == 2); /* x^2 - y^2 */
    CHECK(chert_multivariate_polynomial_integer_gcd(mprod, mp1, &mgcd) == CHERT_OK);
    CHECK(chert_multivariate_polynomial_integer_len(mgcd) == 2);

    /* Layer 3: MatrixRational det, solve (unique + underdetermined + wire) */
    const int64_t mat_a[] = { 2, 1, 1, 3 };
    const int64_t mat_b[] = { 5, 5 };
    ChertMatrixRational *ma = NULL, *mb = NULL, *m_part = NULL;
    ChertRational *mdet = NULL;
    ChertMatrixSolveResult *msol = NULL;
    CHECK(chert_matrix_rational_from_i64(2, 2, mat_a, &ma) == CHERT_OK);
    CHECK(chert_matrix_rational_from_i64(2, 1, mat_b, &mb) == CHERT_OK);
    CHECK(chert_matrix_rational_det(ma, &mdet) == CHERT_OK);
    char *s = NULL;
    size_t slen = 0;
    CHECK(chert_rational_to_str(mdet, 10, &s, &slen) == CHERT_OK && strcmp(s, "5") == 0);
    chert_free_string(s);

    CHECK(chert_matrix_rational_solve(ma, mb, &msol) == CHERT_OK);
    CHECK(chert_matrix_solve_result_kind(msol) == CHERT_SOLVE_UNIQUE);
    CHECK(chert_matrix_solve_result_particular(msol, &m_part) == CHERT_OK);
    CHECK(chert_matrix_rational_rows(m_part) == 2 && chert_matrix_rational_cols(m_part) == 1);

    /* Wire round-trip on MatrixRational */
    CHECK(chert_matrix_rational_to_wire(m_part, &wbuf, &wlen) == CHERT_OK);
    ChertMatrixRational *m_rt = NULL;
    CHECK(chert_matrix_rational_from_wire(wbuf, wlen, &m_rt) == CHERT_OK);
    CHECK(chert_matrix_rational_rows(m_rt) == 2 && chert_matrix_rational_cols(m_rt) == 1);
    chert_free_bytes(wbuf, wlen);
    chert_matrix_rational_destroy(m_rt);

    /* M4: Real root isolation (x^4 - 10x^2 + 1 has 4 real roots) */
    int64_t sd_coeffs[5] = {1, 0, -10, 0, 1};
    ChertPolynomialInteger *sd_poly = NULL;
    CHECK(chert_polynomial_integer_from_i64(sd_coeffs, 5, &sd_poly) == CHERT_OK);
    size_t root_cnt = 0;
    CHECK(chert_polynomial_integer_count_real_roots(sd_poly, &root_cnt) == CHERT_OK);
    CHECK(root_cnt == 4);
    ChertRealRoots *roots = NULL;
    CHECK(chert_polynomial_integer_isolate_real_roots(sd_poly, &roots) == CHERT_OK);
    CHECK(chert_real_roots_count(roots) == 4);
    ChertRational *r_lo = NULL, *r_hi = NULL;
    uint32_t r_mult = 0;
    CHECK(chert_real_roots_get(roots, 0, &r_lo, &r_hi, &r_mult) == CHERT_OK);
    CHECK(r_mult == 1);
    chert_rational_destroy(r_lo);
    chert_rational_destroy(r_hi);
    chert_real_roots_destroy(roots);
    chert_polynomial_integer_destroy(sd_poly);

    /* M4: Partial fractions + Rothstein-Trager integration of 1 / (x^2 - 1) */
    int64_t one_c[1] = {1};
    int64_t x2m1_c[3] = {-1, 0, 1};
    ChertPolynomialRational *rf_num = NULL, *rf_den = NULL;
    CHECK(chert_polynomial_rational_from_i64(one_c, 1, &rf_num) == CHERT_OK);
    CHECK(chert_polynomial_rational_from_i64(x2m1_c, 3, &rf_den) == CHERT_OK);
    ChertPartialFractions *pf = NULL;
    CHECK(chert_polynomial_rational_partial_fractions(rf_num, rf_den, &pf) == CHERT_OK);
    CHECK(chert_partial_fractions_count(pf) == 2);
    ChertPolynomialRational *pf_poly = NULL, *pf_tn = NULL;
    ChertPolynomialInteger *pf_tb = NULL;
    uint32_t pf_te = 0;
    CHECK(chert_partial_fractions_poly(pf, &pf_poly) == CHERT_OK);
    CHECK(chert_partial_fractions_get(pf, 0, &pf_tn, &pf_tb, &pf_te) == CHERT_OK);
    CHECK(pf_te == 1);
    chert_polynomial_rational_destroy(pf_poly);
    chert_polynomial_rational_destroy(pf_tn);
    chert_polynomial_integer_destroy(pf_tb);
    chert_partial_fractions_destroy(pf);

    ChertRationalIntegral *integ = NULL;
    CHECK(chert_polynomial_rational_integrate(rf_num, rf_den, &integ) == CHERT_OK);
    CHECK(chert_rational_integral_log_count(integ) == 2);
    ChertPolynomialInteger *log_res = NULL;
    ChertMultivariatePolynomialRational *log_arg = NULL;
    CHECK(chert_rational_integral_log_get(integ, 0, &log_res, &log_arg) == CHERT_OK);
    CHECK(chert_multivariate_polynomial_rational_len(log_arg) == 2);
    chert_polynomial_integer_destroy(log_res);
    chert_multivariate_polynomial_rational_destroy(log_arg);
    chert_rational_integral_destroy(integ);
    chert_polynomial_rational_destroy(rf_num);
    chert_polynomial_rational_destroy(rf_den);

    /* M4: Multivariate factorization of x^3 - y^3 */
    int64_t x3y3_c[2] = {1, -1};
    uint32_t x3y3_e[4] = {3, 0, 0, 3};
    ChertMultivariatePolynomialInteger *x3y3 = NULL;
    CHECK(chert_multivariate_polynomial_integer_from_i64(2, CHERT_ORDER_DEGREVLEX, x3y3_c, x3y3_e, 2, &x3y3) == CHERT_OK);
    ChertMultivariateFactorization *mfac = NULL;
    CHECK(chert_multivariate_polynomial_integer_factor(x3y3, &mfac) == CHERT_OK);
    CHECK(chert_multivariate_factorization_count(mfac) == 2);
    ChertMultivariatePolynomialInteger *mf0 = NULL;
    uint32_t me0 = 0;
    CHECK(chert_multivariate_factorization_get(mfac, 0, &mf0, &me0) == CHERT_OK);
    CHECK(me0 == 1);
    chert_multivariate_polynomial_integer_destroy(mf0);
    chert_multivariate_factorization_destroy(mfac);
    chert_multivariate_polynomial_integer_destroy(x3y3);

    /* M4: Groebner basis of <x^2 + y^2 - 1, x - y> in lex */
    int64_t gb1_c[3] = {1, 1, -1};
    uint32_t gb1_e[6] = {2, 0, 0, 2, 0, 0};
    int64_t gb2_c[2] = {1, -1};
    uint32_t gb2_e[4] = {1, 0, 0, 1};
    ChertMultivariatePolynomialRational *gb1 = NULL, *gb2 = NULL;
    CHECK(chert_multivariate_polynomial_rational_from_i64(2, CHERT_ORDER_LEX, gb1_c, gb1_e, 3, &gb1) == CHERT_OK);
    CHECK(chert_multivariate_polynomial_rational_from_i64(2, CHERT_ORDER_LEX, gb2_c, gb2_e, 2, &gb2) == CHERT_OK);
    const ChertMultivariatePolynomialRational *gens[2] = {gb1, gb2};
    ChertGroebnerBasis *gb = NULL;
    CHECK(chert_multivariate_polynomial_rational_groebner_basis(gens, 2, &gb) == CHERT_OK);
    CHECK(chert_groebner_basis_count(gb) == 2);
    ChertMultivariatePolynomialRational *nf = NULL;
    CHECK(chert_multivariate_polynomial_rational_normal_form(gb1, gb, &nf) == CHERT_OK);
    CHECK(chert_multivariate_polynomial_rational_len(nf) == 0);
    chert_multivariate_polynomial_rational_destroy(nf);
    chert_groebner_basis_destroy(gb);
    chert_multivariate_polynomial_rational_destroy(gb1);
    chert_multivariate_polynomial_rational_destroy(gb2);

    /* Section 3 extended C ABI smoke: series (asin/atan/sinh/cosh/tanh/pow_q), chebyshev_u, taylor_shift, gcd_ext */
    ChertPolynomialRational *s_asin = NULL, *s_atan = NULL, *s_sinh = NULL, *s_cosh = NULL, *s_tanh = NULL;
    ChertPolynomialRational *s_chebu = NULL, *s_one_plus_x = NULL, *s_powq = NULL;
    CHECK(chert_polynomial_rational_asin_series(px, 8, &s_asin) == CHERT_OK);
    CHECK(chert_polynomial_rational_atan_series(px, 8, &s_atan) == CHERT_OK);
    CHECK(chert_polynomial_rational_sinh_series(px, 8, &s_sinh) == CHERT_OK);
    CHECK(chert_polynomial_rational_cosh_series(px, 8, &s_cosh) == CHERT_OK);
    CHECK(chert_polynomial_rational_tanh_series(px, 8, &s_tanh) == CHERT_OK);
    CHECK(chert_polynomial_rational_chebyshev_u(3, &s_chebu) == CHERT_OK);
    CHECK(chert_polynomial_rational_degree(s_chebu) == 3);
    int64_t opx_c[2] = {1, 1};
    CHECK(chert_polynomial_rational_from_i64(opx_c, 2, &s_one_plus_x) == CHERT_OK);
    CHECK(chert_polynomial_rational_pow_series_q(s_one_plus_x, 1, 2, 6, &s_powq) == CHERT_OK);
    CHECK(chert_polynomial_rational_len(s_powq) == 6);
    chert_polynomial_rational_destroy(s_asin);
    chert_polynomial_rational_destroy(s_atan);
    chert_polynomial_rational_destroy(s_sinh);
    chert_polynomial_rational_destroy(s_cosh);
    chert_polynomial_rational_destroy(s_tanh);
    chert_polynomial_rational_destroy(s_chebu);
    chert_polynomial_rational_destroy(s_one_plus_x);
    chert_polynomial_rational_destroy(s_powq);

    ChertPolynomialInteger *pi_sh = NULL, *pi_rev = NULL;
    CHECK(chert_polynomial_integer_taylor_shift(pi, a, &pi_sh) == CHERT_OK);
    CHECK(chert_polynomial_integer_reverse(pi, 4, &pi_rev) == CHERT_OK);
    double ev_d = 0.0;
    CHECK(chert_polynomial_integer_eval_f64(pi, 2.0, &ev_d) == CHERT_OK);
    CHECK(ev_d == 0.0);
    chert_polynomial_integer_destroy(pi_sh);
    chert_polynomial_integer_destroy(pi_rev);

    /* Cleanup */
    chert_matrix_solve_result_destroy(msol);
    chert_matrix_rational_destroy(m_part);
    chert_rational_destroy(mdet);
    chert_matrix_rational_destroy(ma);
    chert_matrix_rational_destroy(mb);
    chert_multivariate_polynomial_integer_destroy(mp1);
    chert_multivariate_polynomial_integer_destroy(mp2);
    chert_multivariate_polynomial_integer_destroy(mprod);
    chert_multivariate_polynomial_integer_destroy(mgcd);
    chert_polynomial_rational_destroy(px);
    chert_polynomial_rational_destroy(exp_x);
    chert_polynomial_rational_destroy(log_exp);
    chert_polynomial_rational_destroy(leg4);
    chert_polynomial_integer_destroy(pi);
    chert_integer_destroy(a);
    chert_integer_destroy(b);
    chert_integer_destroy(c);
    chert_integer_destroy(q);
    chert_integer_destroy(r);
    chert_rational_destroy(x);
    chert_rational_destroy(y);
    chert_rational_destroy(z);

    printf("chert C smoke test OK (Layers 0-3 + M4 + Wire v1)\n");
    return 0;
}

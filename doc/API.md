# `chert` API Design Specification

This document defines the naming conventions, memory/error contracts, algebraic
types, canonicalization invariants, and C ABI / binary wire format for `chert`.

---

## 1. Naming Conventions

`chert` uses **written-out, self-documenting names** — namespaced in Zig and
flattened noun-first in the C ABI (`include/chert.h`):

| Algebraic Domain | Zig Type | C ABI Handle | C ABI Function Prefix |
|---|---|---|---|
| Arbitrary integer ($\mathbb{Z}$) | `chert.Integer` | `ChertInteger` | `chert_integer_*` |
| Exact rational ($\mathbb{Q}$) | `chert.Rational` | `ChertRational` | `chert_rational_*` |
| Word modular ring ($\mathbb{Z}/m\mathbb{Z}$) | `chert.Modulus` | *(value `uint64_t`)* | `chert_modulus_*` |
| Small-prime utilities | `chert.primes` | — | `chert_is_prime_u64`, `chert_next_prime_u64` |
| Univariate poly / $\mathbb{F}_p[x]$ | `chert.polynomial.Modular` | `ChertPolynomialModular` | `chert_polynomial_modular_*` |
| Univariate poly / $\mathbb{Z}[x]$ | `chert.polynomial.Integer` | `ChertPolynomialInteger` | `chert_polynomial_integer_*` |
| Univariate poly / $\mathbb{Q}[x]$ | `chert.polynomial.Rational` | `ChertPolynomialRational` | `chert_polynomial_rational_*` |
| Multivariate poly / $\mathbb{Z}[x_0,\dots]$ | `chert.multivariate.Integer` | `ChertMultivariatePolynomialInteger` | `chert_multivariate_polynomial_integer_*` |
| Multivariate poly / $\mathbb{Q}[x_0,\dots]$ | `chert.multivariate.Rational` | `ChertMultivariatePolynomialRational` | `chert_multivariate_polynomial_rational_*` |
| Matrix / $\mathbb{F}_p$ | `chert.matrix.Modular` | `ChertMatrixModular` | `chert_matrix_modular_*` |
| Matrix / $\mathbb{Z}$ | `chert.matrix.Integer` | `ChertMatrixInteger` | `chert_matrix_integer_*` |
| Matrix / $\mathbb{Q}$ | `chert.matrix.Rational` | `ChertMatrixRational` | `chert_matrix_rational_*` |

No variable names or symbol strings live in `chert`. Multivariate variables are
positional (`0 .. nvars - 1`); symbolic frontends (such as `symbolic_dart`) own
symbol tables and expression-to-domain lowering.

---

## 2. Memory, Allocator, and Error Contracts

1. **Pure-Zig core (`zero libc`, zero globals):**
   - Every allocating function takes an explicit `std.mem.Allocator`.
   - Every owned value implements `deinit(self: *T, allocator: Allocator) void`
     (safe to call repeatedly; leaves value in canonical zero/empty state).
   - Every allocating path must be leak-free and leave mutated destinations valid
     on `error.OutOfMemory` (verified via `std.testing.checkAllAllocationFailures`).
2. **Method style by layer:**
   - **Layer 0 (`Integer`, `Rational`):** Destination-passing mutators
     (`try dst.add(alloc, &a, &b)`) matching `lump`, with full operand aliasing
     support (`dst == a`, `dst == b`, `a == b`), for zero-churn inner loops.
   - **Layers 1–3 (`polynomial`, `multivariate`, `matrix`):** **Value-returning
     primary API** (`var s = try p.add(alloc, &q);`) plus dedicated result
     structs (`DivRem`, `GcdExt`, `Factorization`, `RrefResult`, `SolveResult`).
     Hot inner-loop mutators are provided with explicit `*InPlace` / `*Into`
     suffixes where beneficial (e.g. `addInPlace`, `mulInto`).
3. **Explicit error validation:**
   - Public Zig APIs and C ABI entrypoints never rely solely on `std.debug.assert`
     for caller-supplied arguments.
   - Zero divisors, non-invertible elements, mismatched dimensions/moduli/variable
     counts, and null C pointers return typed Zig errors / `ChertStatus` codes.

---

## 3. Canonicalization Invariants

- **`0^0 = 1`** across every ring (`Integer`, `Rational`, `Modulus`, polynomials,
  multivariate polynomials).
- **`Integer`:** Inline `i63` iff value is in `[-2^62, 2^62 - 1]`; heap
  `*lump.Int` iff strictly outside. Zero is always inline (`raw == 0`).
- **`Rational`:** `den > 0`, `gcd(|num|, den) == 1`, unique zero `0 / 1`.
- **`polynomial.Integer`:** Leading coefficient is non-zero (`coeffs.len == 0`
  iff polynomial is zero).
- **`polynomial.Rational`:** Stored as `{ num: polynomial.Integer, den: Integer }`
  with `den > 0`, `gcd(content(num), den) == 1`, and `num == 0 => den == 1`.
- **`multivariate.Rational`:** Same shared-denominator invariant:
  `{ num: multivariate.Integer, den: Integer }`.
- **Canonical GCD:**
  - `Integer`: `gcd >= 0`, `gcd(0, 0) = 0`.
  - `polynomial.Integer` / `multivariate.Integer`: leading coefficient `> 0`.
  - `polynomial.Modular` / `polynomial.Rational` / `multivariate.Rational`:
    **monic** (leading coefficient `== 1`).
- **Canonical Factorization:**
  - `polynomial.Integer.Factorization`:
    ```zig
    pub const Factor = struct { poly: polynomial.Integer, exp: u32 };
    pub const Factorization = struct {
        content: Integer, // signed integer content (sign matches input lc)
        factors: []Factor, // primitive, lc > 0, sorted by (degree, coeffs)
        pub fn deinit(self: *Factorization, alloc: Allocator) void { ... }
    };
    ```
  - `polynomial.Rational.Factorization`:
    ```zig
    pub const Factorization = struct {
        content: Rational, // signed rational content
        factors: []polynomial.Integer.Factor, // primitive, lc > 0, sorted
        pub fn deinit(self: *Factorization, alloc: Allocator) void { ... }
    };
    ```
    Example: `x^2 - 1/6 x - 1/6` factors as `content = 1/6`,
    `factors = [(2x - 1)^1, (3x + 1)^1]`.

---

## 4. Layer 1–3 Zig API Shapes

### Layer 1: `chert.polynomial`

- **`chert.polynomial.Modular` ($\mathbb{F}_p[x]$):**
  - Constructors: `initZero(mod)`, `fromSlice(alloc, mod, coeffs)`, `clone`.
  - Queries: `degree() ?usize`, `isZero()`, `isOne()`, `isMonic()`, `coeff(i)`, `leadingCoeff()`, `eql`.
  - Ops: `add`, `sub`, `mul`, `neg`, `scale`, `shiftLeft`, `shiftRight`, `divRem`, `divExact`, `mod`, `pow`, `powMod`, `derivative`, `compose`, `eval`, `makeMonic`, `gcd`, `gcdExt`, `squareFree`, `factor` (Cantor–Zassenhaus, requires prime modulus).
- **`chert.polynomial.Integer` ($\mathbb{Z}[x]$):**
  - Constructors: `initZero()`, `fromI64Slice(alloc, coeffs)`, `fromSlice(alloc, coeffs)`, `clone`.
  - Queries: `degree() ?usize`, `isZero()`, `isOne()`, `coeff(i)`, `leadingCoeff()`, `eql`.
  - Ops: `add`, `sub`, `mul`, `neg`, `scale`, `shiftLeft`, `shiftRight`, `content`, `primitivePart`, `pseudoDivRem`, `divExact`, `pow`, `derivative`, `compose`, `eval`, `gcd`, `resultant`, `discriminant`, `squareFree`, `factor` (Yun + Cantor–Zassenhaus + Hensel + recombination).
- **`chert.polynomial.Rational` ($\mathbb{Q}[x]$):**
  - Stored as `{ num: polynomial.Integer, den: Integer }`.
  - Constructors: `initZero()`, `fromIntegerPoly`, `fromI64Slice`, `fromRatSlice`, `clone`.
  - Ops: `add`, `sub`, `mul`, `neg`, `scale`, `divRem`, `divExact`, `pow`, `makeMonic`, `gcd`, `gcdExt`, `resultant`, `derivative`, `integral`, `compose`, `eval`, `isSquareFree`, `squareFree`, `factor`.
  - **Truncated power series** (modulo $x^n$):
    `invSeries(alloc, n)`, `expSeries(alloc, n)`, `logSeries(alloc, n)`,
    `sinSeries(alloc, n)`, `cosSeries(alloc, n)`, `tanSeries(alloc, n)`,
    `sqrtSeries(alloc, n)`, `composeSeries(alloc, &g, n)`, `revertSeries(alloc, n)`.
  - Orthogonal polynomials: `legendreP(alloc, n)`, `chebyshevT(alloc, n)`,
    `hermiteH(alloc, n)`, `laguerreL(alloc, n)`.
  - **Real root isolation (`chert.polynomial.roots`):**
    `SturmChain`, `countRealRoots`, `isolateRealRoots` $\to$ `RealRoots { intervals: []RealRootInterval }`
    (strictly disjoint ascending `[lower, upper]` intervals with `multiplicity`), `refineRealRoot`.
  - **Partial fractions & rational integration (`chert.polynomial.rational_function`):**
    `partialFractions`, `partialFractionsSquareFree`, `hermiteReduce`, and `integrateRational`
    $\to$ `RationalIntegral { poly_part, rat_num, rat_den, log_terms: []LogarithmicTerm }`.

### Layer 2: `chert.multivariate`

- **`MonomialOrder`:** `enum(u8) { lex = 0, deglex = 1, degrevlex = 2 }`.
- **`chert.multivariate.Integer` & `chert.multivariate.Rational`:**
  - Positional `nvars: u32`, `order: MonomialOrder`, auto-widening packed exponent words (`u8` $\to$ `u16` $\to$ `u32` $\to$ `u64`).
  - Bulk constructors: `fromTermsI64(alloc, nvars, order, coeffs, exps)`, `fromTerms(alloc, nvars, order, coeffs, exps)`.
  - Ops: `add`, `sub`, `mul` (Monagan–Pearce heap), `neg`, `pow`, `divExact`, `content`, `primitivePart`, `derivative(var_idx)`, `eval`, `toUnivariate(var_idx)`, `fromUnivariate`, `gcd` (heuristic + recursive primitive PRS), `squareFree`, `factor` (monic ideal-adic Hensel lifting + Zassenhaus recombination), `normalForm`.
- **Gröbner bases (`chert.multivariate.groebner`):**
  `groebnerBasis(alloc, generators)` $\to$ unique reduced monic `Basis { polys: []multivariate.Rational }`, `normalForm`, `idealContains`.

### Layer 3: `chert.matrix`

- **`chert.matrix.Modular`, `chert.matrix.Integer`, `chert.matrix.Rational`:**
  - Flat row-major storage (`rows: usize, cols: usize`).
  - Ops: `initZero`, `initIdentity`, `fromI64Slice`, `get`, `set`, `transpose`, `add`, `sub`, `mul`, `det`, `rank`, `rref` $\to$ `RrefResult { matrix, pivots, rank }`, `nullspace`, `inv`, `charPoly`.
  - **`solve(alloc, &rhs)`** returns an explicit tagged union:
    ```zig
    pub const SolveResult = union(enum) {
        unique: matrix.Rational,
        underdetermined: struct {
            particular: matrix.Rational,
            nullspace: matrix.Rational, // columns form a basis of ker(A)
        },
        inconsistent,
        pub fn deinit(self: *SolveResult, alloc: Allocator) void { ... }
    };
    ```

---

## 5. C ABI (`include/chert.h`) & Packed Binary Wire Format v1

### General Rules
- **Opaque handles** (`ChertInteger*`, `ChertRational*`, `ChertPolynomialInteger*`, etc.) paired with `*_destroy` (safe on `NULL`).
- **Explicit `ChertStatus` return codes** on every fallible function; `NULL` argument pointers return `CHERT_ERR_NULL_ARG`.
- **Stateless allocator** (`c_allocator` internally; thread- and Dart-Isolate-safe; no global init/cleanup required).
- **Bulk small-int fast paths** for `Int64List` / `Uint32List` FFI transfers:
  - `chert_polynomial_integer_from_i64(const int64_t *coeffs, size_t len, ChertPolynomialInteger **out)`
  - `chert_multivariate_polynomial_integer_from_i64(uint32_t nvars, uint8_t order, const int64_t *coeffs, const uint32_t *exps, size_t nterms, ...)`
  - `chert_matrix_integer_from_i64(size_t rows, size_t cols, const int64_t *entries, ...)`

### Packed Binary Wire Format v1 (Arbitrary-Size Coeffs & WASM-Ready)
For polynomials/matrices whose coefficients may exceed `i64` (or for single-call
WASM linear-memory interchange), `chert` provides `*_from_wire` and `*_to_wire`
using a minimal, little-endian, self-delimiting binary encoding:

- **Wire header:** 4 bytes `[ 'C', 'H', 'R', 0x01 ]` (magic + format version `1`)
  followed by `type_tag: u8`:
  - `0x01` `Integer`
  - `0x02` `Rational`
  - `0x10` `PolynomialInteger`
  - `0x11` `PolynomialRational`
  - `0x20` `MultivariatePolynomialInteger`
  - `0x21` `MultivariatePolynomialRational`
  - `0x30` `MatrixInteger`
  - `0x31` `MatrixRational`
- **`IntVal` encoding (used for every integer payload):**
  - `tag: u8`:
    - `0x00`: value is `0` (0 payload bytes)
    - `0x01`: inline `i64` little-endian (8 bytes)
    - `0x02`: positive multi-limb (`n_limbs: u32 LE`, then `n_limbs * u64 LE` LSW-first)
    - `0x03`: negative multi-limb (`n_limbs: u32 LE`, then `n_limbs * u64 LE` LSW-first)
- **Container payloads:**
  - `Rational`: `IntVal(num)`, `IntVal(den)`
  - `PolynomialInteger`: `len: u32 LE`, followed by `len` × `IntVal` (degree 0 to `len - 1`)
  - `PolynomialRational`: `IntVal(den)`, `len: u32 LE`, followed by `len` × `IntVal(num_i)`
  - `MultivariatePolynomialInteger`: `nvars: u32 LE`, `order: u8`, `nterms: u32 LE`, then for each term: `IntVal(coeff)` + `nvars` × `u64 LE` exponents
  - `MatrixInteger`: `rows: u32 LE`, `cols: u32 LE`, followed by `rows * cols` × `IntVal` (row-major)
  - `MatrixRational`: `IntVal(den)`, `rows: u32 LE`, `cols: u32 LE`, followed by `rows * cols` × `IntVal` (row-major)

Buffers returned by `*_to_wire` are freed with `chert_free_bytes(uint8_t *buf, size_t len)`.

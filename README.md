# chert

`chert` (`0.1.0-dev`) is an exact computer algebra kernel written in Zig on top of [`lump`](https://github.com/sigurdmeldgaard/lump). It provides a pure-Zig algebraic library (zero `libc`) plus a narrow, opaque-handle C ABI (`include/chert.h`) designed for FFI consumers such as Dart (`dart:ffi` / `scientific_dart`).

`chert` is dual-licensed under [MIT](LICENSE-MIT) or [Apache-2.0](LICENSE-APACHE) with no copyleft dependencies. It defines its own Zig and C APIs rather than mirroring FLINT's interface, and was developed from textbook algorithms with heavy assistance from AI coding agents, without inspecting copyleft CAS source code, and is verified via black-box differential testing (see [CLEANROOM.md](CLEANROOM.md)).

## Implemented Architecture (v0.1.0)

See [doc/API.md](doc/API.md) for the full naming, canonicalization, C ABI, and binary wire format specification.

- **Layer 0 — Ground Rings:**
  - `chert.Integer`: compact 8-byte tagged integer (`i63` inline in `[-2^62, 2^62 - 1]`, spilling seamlessly to `lump.Int` and demoting back on shrink).
  - `chert.Rational`: canonical exact rational (`num / den`, `den > 0`, `gcd(|num|, den) == 1`, Henrici reduced-GCD arithmetic, zero heap allocation when small).
  - `chert.Modulus`: full-64-bit modular arithmetic using Möller–Granlund normalized 2-by-1 invariant reciprocals (`u64` moduli `1..=2^64 - 1`).
  - `chert.primes`: deterministic 64-bit Miller–Rabin (`isPrimeU64`), `nextPrimeU64`, `prevPrimeU64`, and NTT-friendly prime search.
- **Layer 1 — Dense Univariate Polynomials, Power Series, Real Roots & Rational Functions (`chert.polynomial`):**
  - `chert.polynomial.Modular`: schoolbook, Karatsuba, and Kronecker substitution multiplication (`lump`), Euclidean `divRem`/`gcd`/`gcdExt`, characteristic-$p$ square-free decomposition, and Cantor–Zassenhaus factoring (both odd $p$ and $p = 2$).
  - `chert.polynomial.Integer`: schoolbook, Karatsuba, and bit-packed signed Kronecker substitution multiplication (`lump`), Brown's modular GCD with exact verification, modular CRT + Collins–Brown subresultant `resultant`/`discriminant`, `lcm`, `mulLow`, `reverse`, `taylorShift`, `evalDouble`, `rationalRoots`, Yun square-free decomposition, and binary-tree monic quadratic Hensel lifting + Zassenhaus factorization.
  - `chert.polynomial.Rational`: shared-denominator `{ num, den }`, Euclidean `divRem`/`gcd`/`gcdExt`, `lcm`, `resultant`, `derivative`, `derivativeOrder`, `integral`, `taylorShift`, `reverse`, `evalDouble`, `rationalRoots`, canonical `factor`, truncated power series (`inv`, `div`, `exp` via exact integer recurrence + Newton, `log`, `sin`, `cos`, `tan`, `asin`, `atan`, `sinh`, `cosh`, `tanh`, `sqrt`, `powSeriesQ`, `compose`, `revert`), and orthogonal polynomials (`legendreP`, `chebyshevT`, `chebyshevU`, `hermiteH`, `laguerreL`).
  - `chert.polynomial.roots`: exact primitive Sturm sequences (`SturmChain`, `countRealRoots`) and Vincent–Collins–Akritas (VCA) Descartes real root isolation (`isolateRealRoots`, `refineRealRoot`) with strictly disjoint ascending exact rational intervals and multiplicities.
  - `chert.polynomial.rational_function`: full irreducible and square-free partial fraction decomposition (`partialFractions`, `partialFractionsSquareFree`), exact Mack/Yun Hermite reduction (`hermiteReduce`), and complete Rothstein–Trager exact symbolic rational integration (`integrateRational`).
- **Layer 2 — Sparse Multivariate Polynomials & Gröbner Bases (`chert.multivariate`):**
  - `chert.multivariate.{Integer, Rational}` with positional variables, `lex`/`deglex`/`degrevlex` orderings, auto-widening packed exponents (`u8`..`u64`), Monagan–Pearce binary-heap sparse multiplication and exact division, heuristic (`gcdheu`) + recursive primitive PRS multivariate GCD, Musser square-free decomposition, and complete multivariate factorization (`factor`) via monic ideal-adic Hensel lifting and Zassenhaus recombination.
  - `chert.multivariate.groebner`: exact multivariate normal forms (`normalForm`, `idealContains`) and unique reduced monic Gröbner bases (`groebnerBasis`) via Buchberger's algorithm with Gebauer–Möller criteria and sugar pair selection.
- **Layer 3 — Exact Dense Matrices (`chert.matrix`):**
  - `chert.matrix.{Modular, Integer, Rational}` with Bareiss + modular CRT `det`, fraction-free Bareiss `rref`/`rank`/`nullspace`/`inv`, division-free Berkowitz `charPoly`, and exact linear solving (`SolveResult { .unique, .underdetermined, .inconsistent }`) accelerated by row-wise GCD clearing and Dixon $p$-adic lifting with common-denominator Wang rational reconstruction.
- **FFI & Binary Interchange:**
  - `chert.wire`: Packed Binary Wire Format v1 for single-call arbitrary-precision FFI & WASM transfers with strict malformed-input validation.
  - `include/chert.h` + `libchert`: narrow opaque-handle C ABI covering Layers 0–3, real roots, partial fractions, rational integration, multivariate factorization, Gröbner bases, and wire format v1, designed for `dart:ffi` / `ffigen`.

## Building, Testing & Benchmarking

Requires **Zig `0.17.1`** and a sibling `lump` checkout at `../lump` (configured in `build.zig.zon`).

```sh
zig build                        # Build static/shared libchert + install include/chert.h
zig build wasm -Doptimize=ReleaseSmall  # Build zero-import freestanding zig-out/bin/chert.wasm
zig build test                   # Run unit, aliasing, OOM, and lump cross-check tests
zig build test -Doptimize=ReleaseFast
zig build c-smoke                # Compile & run C99 smoke test against include/chert.h + libchert
zig build diff                   # Black-box differential tests against FLINT (if installed)
zig build bench -Doptimize=ReleaseFast  # Side-by-side black-box benchmarks vs. FLINT
dart run scripts/check_all.dart --cross # Full local verification matrix + Desktop/Mobile/WASM cross-compilation
```

Cross-compilation targets verified by `scripts/check_all.dart --cross`:
- Desktop: `x86_64-linux-gnu`, `aarch64-linux-gnu`, `x86_64-windows-gnu`, `aarch64-macos`
- Mobile: `aarch64-linux-android` (`-Dlinkage=static`), `aarch64-ios` (`-Dlinkage=static`)
- WebAssembly: `wasm32-wasi`, `wasm32-freestanding`, and standalone zero-import reactor `zig-out/bin/chert.wasm` (`zig build wasm`)

Options for `zig build diff`:
- `-Dflint-prefix=<path>`: prefix containing `include/flint` and `lib/libflint` (also auto-checks `$HOME/.local/opt/refflint` and `pkg-config flint`).
- `-Drequire-flint=true`: fail with non-zero exit status if `libflint` is not found (for CI).
- `-Ddiff-cases=<N>`: number of randomized cases per suite (default `500`).

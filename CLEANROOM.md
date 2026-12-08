# Development & Source-Isolation Policy

`chert` is an independent computer algebra kernel written in Zig on top of
[`lump`](https://github.com/sigurdmeldgaard/lump), dual-licensed under
`MIT OR Apache-2.0`.

> **Note on AI-assisted development:** This codebase was developed with heavy
> assistance from AI coding agents operating under the source-isolation rules
> below (no direct inspection of FLINT or other copyleft CAS source code,
> headers, tests, or tuning tables).

Unlike `lump` (which implements a drop-in GMP C ABI), **`chert` defines its own
native Zig API and its own narrow FFI-friendly C ABI (`chert.h`)**. It does not
copy or mimic FLINT's C API, struct layouts, macros, or headers.

## Rules

1. **Never read copyleft CAS or multiprecision source code:** Do not read,
   list, grep, inspect, or copy from FLINT, Arb, Antic, Calcium, GMP, MPFR,
   MPC, NTL, PARI/GP, Singular, GiNaC, SageMath, or any GPL/LGPL-derived
   algebra library — including their `.c`/`.cpp`/`.h`/`.asm` files, internal
   headers, test suites, or tuning tables.
2. **No ABI/header mimicry:** Do not import or mirror FLINT function names,
   internal struct layouts, or header macros into `chert`'s public or internal
   API. Design `chert`'s types, invariants, and error contracts cleanly for Zig
   and FFI consumers (such as `dart:ffi`).
3. **Permitted references:**
   - Standard computer algebra and algorithms literature:
     - von zur Gathen & Gerhard, *Modern Computer Algebra*
     - Geddes, Czapor & Labahn, *Algorithms for Computer Algebra*
     - Knuth, *The Art of Computer Programming*, Vol. 2
     - Brent & Zimmermann, *Modern Computer Arithmetic*
     - Cohen, *A Course in Computational Algebraic Number Theory*
     - Möller & Granlund, "Improved division by invariant integers" (2011)
     - Monagan & Pearce, sparse polynomial multiplication and division papers
     - Zippel / Brown modular polynomial GCD papers; Wang / Kaltofen factoring
     - Bareiss fraction-free elimination; Dixon $p$-adic linear solving
     - Johansson, arbitrary-precision ball arithmetic papers (for Phase 2)
     - Jim Sinclair, deterministic 64-bit Miller–Rabin witness sets
     - Wikipedia and standard mathematical definitions.
4. **Black-box differential testing is allowed:** Test harnesses under
   `tests/diff/` may compile an independent C oracle driver against a reference
   FLINT installation (for example `$HOME/.local/opt/refflint` or system
   `libflint-dev`), run both `chert` and the FLINT oracle as separate processes
   over canonical mathematical inputs, and compare canonical outputs.
   - Only documented public mathematical operations are exercised in the oracle
     driver.
   - FLINT headers are consumed solely by the C compiler during oracle builds
     and are never opened, read, or copied into `chert`.
   - Reference FLINT is never shipped with or linked into `chert`.
5. **No hand-written assembly:** Do not add `.S`/`.s`/`.asm` files or inline
   arithmetic assembly. All algorithms are written in portable Zig, delegating
   multi-limb arithmetic to `lump`.

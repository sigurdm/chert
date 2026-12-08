---
description: Mandatory clean-room, git hygiene, testing, differential verification, and API safety rules for the chert repository.
---

# Repository Rules (`chert`)

Every agent and contributor operating in this repository MUST follow these rules without exception.

## 1. Clean-Room Policy (Hard Boundary)

* Obey [CLEANROOM.md](CLEANROOM.md) strictly: **NEVER read, list, grep, or inspect** FLINT, Arb, Antic, Calcium, GMP, MPFR, MPC, NTL, PARI/GP, Singular, or any GPL/LGPL CAS source, headers, test suites, or tuning tables.
* Only black-box differential execution via `tests/diff/` is allowed. Never inspect reference FLINT headers directly and never link FLINT into `chert` libraries.
* **No FLINT ABI cloning:** `chert` owns its own idiomatic Zig API and narrow opaque-handle C ABI (`include/chert.h`). Never mirror FLINT macros, struct layouts, or legacy C conventions.
* **No hand-written assembly:** Do not add `.S`/`.s`/`.asm` files or inline arithmetic assembly.

## 2. Git, Worktrees & Explicit Staging

* **Isolated feature branches/worktrees for concurrent tasks:** Use `.worktrees/<slug>` (gitignored) when multiple tasks run concurrently so root checkout edits never collide.
* **Explicit staging only:** NEVER run `git add -A` or `git add .`. Always inspect `git status` and `git diff --cached` and stage explicit file paths.
* **No build artifacts or secrets:** Never commit binaries, `zig-out/`, `.zig-cache/`, `.env`, or fuzz crash scratch files. Never run `git push --force` without explicit user confirmation.

## 3. Zero Silent Skips & Verification Gates

* **Zero silent skips:** Never swallow missing-tool or missing-oracle failures with `|| true` or report a skipped check as passing. When reference `libflint` is absent locally, `zig build diff` MUST explicitly print `SKIPPED (UNVERIFIED LOCALLY)` (and fail non-zero when `-Drequire-flint=true` is passed).
* **Never downgrade a differential check:** If a differential oracle mismatches or fails to compile against FLINT, fix the implementation or oracle driver — never replace it with an ours-only assertion.
* **Verify both Debug and ReleaseFast:** Before landing changes, run `zig build test` in both `Debug` and `ReleaseFast`, plus `zig build c-smoke` and `zig build diff` (when FLINT is available).

## 4. Implementation, Memory & Testing Standards

* **Explicit `Allocator` everywhere:** Zero hidden global state or thread-local caches. Every allocating function takes `std.mem.Allocator`, returns fallible errors on OOM, and leaves mutated destinations in a valid leak-free state on error.
* **Mandatory OOM & leak testing:** Every allocating type (`Integer`, `Rational`, `polynomial.*`, `multivariate.*`, `matrix.*`) must be tested with `std.testing.allocator` and `std.testing.checkAllAllocationFailures`.
* **Aliasing safety:** Every destination-passing mutator (`res.op(allocator, a, b)`) must be tested for all aliasing patterns (`res == a`, `res == b`, `a == b`, `res == a == b`).
* **Systematic boundary sweeps:** Always test around representation boundaries:
  * Inline-to-heap and heap-to-inline transitions (`0`, `±1`, `±2`, `±(2^62 - 1)`, `±2^62`, `±(2^62 + 1)`, `±(2^63 - 1)`, `±2^63`, `±2^64 ± 1`, `±2^128 ± 1`).
  * Modular boundaries (`m = 1, 2, 3, 5, 2^31 - 1, 2^32 - 5, 2^62 - 57, 2^63 - 25, 2^64 - 59, 2^64 - 1`).
  * Error paths (`DivisionByZero`, `NotInvertible`, `NonExactDivision`, `InvalidBase`, `InvalidSyntax`, `NegativeOperand`).
* **Public API & C-ABI safety:** Never rely solely on `std.debug.assert` for public API or C-ABI validation (compiles to UB in `ReleaseFast`). Validate inputs explicitly and return typed errors / `ChertStatus` codes.
* **Package fetchability:** Keep test runners and dev-only build steps gated inside `if (b.isRoot())` whenever `build.zig.zon` excludes `tests/`.

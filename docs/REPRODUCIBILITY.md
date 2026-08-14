# Reproducibility and trust boundary

**Audit date:** 2026-08-14

This document separates executable evidence from proved mathematics.  A clean
checkout should be able to reproduce every finite result below without hidden
data files.

## Recorded local verification environment

The final prepublication matrix was run on 2026-08-14 with:

- Intel Core i7-12700H, 20 logical processors, 31.68 GiB RAM;
- Windows 11 Pro 10.0.26200 and WSL2 Linux
  6.18.33.2-microsoft-standard-WSL2 (x86-64);
- CMake 3.22.1 and Ubuntu GNU C++ 11.4.0;
- WSL Python 3.10.12 for the CTest bigint oracles; and
- Windows Python 3.12.13 with python-flint 0.9.0 / FLINT 3.6.0 for the
  directed-Arb suites.

These details identify the evidence-producing environment; they are not
portability hypotheses of the conventional theorem and no wall-clock
complexity claim is inferred from this machine.

The rendered 14-page theorem artifact is
`output/pdf/certified_gaussian_inverse.pdf`; its release SHA-256 is
`f322b85ac7961c9ed3e484012c26dabf369157345c30e55b5bc4df20dbb3826f`.

## C++ build

Requirements: CMake, a C++20 compiler, and Python 3 for the oracle and policy
tests.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 2
ctest --test-dir build --output-on-failure
```

For an AddressSanitizer/UndefinedBehaviorSanitizer run on a compatible compiler:

```bash
cmake -S . -B build-asan -DCMAKE_BUILD_TYPE=Debug -DPNM_ENABLE_SANITIZERS=ON
cmake --build build-asan --parallel 2
ASAN_OPTIONS=detect_leaks=1 UBSAN_OPTIONS=print_stacktrace=1 \
  ctest --test-dir build-asan --output-on-failure \
  -R '^(pnm_tests|pnm_certified_normalized_inverse_tests|pnm_residual_gaussian_composition_tests|pnm_recursive_section5_backend_tests)$'
ASAN_OPTIONS=detect_leaks=1 UBSAN_OPTIONS=print_stacktrace=1 \
  python3 tests/oracle_test.py --binary build-asan/pnm_mul \
  --cases 100 --max-bits 2048
ASAN_OPTIONS=detect_leaks=1 UBSAN_OPTIONS=print_stacktrace=1 \
  python3 tests/oracle_test.py --binary build-asan/pnm_mul \
  --program-arg=--section5-toy --cases 6 --max-bits 144
ASAN_OPTIONS=detect_leaks=1 UBSAN_OPTIONS=print_stacktrace=1 \
  python3 tests/oracle_test.py --binary build-asan/pnm_mul \
  --program-arg=--section5-residual --cases 2 --max-bits 144
ASAN_OPTIONS=detect_leaks=1 UBSAN_OPTIONS=print_stacktrace=1 \
  ./build-asan/pnm_certificate_replay > /dev/null
ASAN_OPTIONS=detect_leaks=1 UBSAN_OPTIONS=print_stacktrace=1 \
  ./build-asan/pnm_gaussian_composition_replay > /dev/null
ASAN_OPTIONS=detect_leaks=1 UBSAN_OPTIONS=print_stacktrace=1 \
  ./build-asan/pnm_forward_a_replay > /dev/null
```

The optimized Release CTest matrix retains all 50 randomized Section-5 toy
cases and 12 randomized relaxed-residual cases, in addition to their fixed
edges.  The final sanitizer matrix passed legacy C++ 27/27, normalized inverse
10/10, complete residual composition 9/9, finite recursive backend 5/5, and
all three replay emitters.  Its bounded black-box samples passed 115 ordinary
products, 18 Section-5 toy products, and 14 relaxed-residual Section-5
products.  The smaller instrumented random samples are a declared runtime
tradeoff; the full Release samples remain authoritative for their larger
finite grids.

## Finite recursive witness

The guarded self-recursive backend is exercised both directly and through a
black-box Python bigint oracle:

```bash
./build/pnm_recursive_section5_backend_tests
python tools/verify_recursive_witness.py --binary ./build/pnm_mul
```

The recorded root multiplies 800- and 797-bit operands, accepts one strictly
smaller 336-by-336-bit Section-5 child, and then terminates through counted
schoolbook fallbacks.  The trace records 28,178,998 dispatches, two attempts,
two acceptances, maximum depth two, and exact agreement with both the C++
schoolbook product and Python bigint.  Every route has
`theorem_profile=false`; this is a finite call-graph witness, not a uniform
recursive parameter theorem.

The C++ certificate's trusted base comprises:

- the C++ compiler and standard library;
- the self-contained `BigUInt`, signed integer, and dyadic fixed-grid code;
- the outward integer inequalities in `CertifiedRealExponential`; and
- the analytic full-operator tail and inverse-norm theorems.

The banded LU/Woodbury candidate is explicitly outside the trusted base.  A
zero vector, perturbed result, or failed factorization is accepted only if it
independently meets the same residual budget.

## Pinned Arb layer

The package pins `python-flint==0.9.0`, which reports FLINT 3.6.0 in the tested
environment.

```bash
python -m venv .venv
. .venv/bin/activate
python -m pip install --disable-pip-version-check -e .
python -m unittest discover -s python/tests -p 'test_*.py' -v
hvdh-cert-validate
hvdh-cert-benchmark
```

On Windows PowerShell, activation is `.venv\Scripts\Activate.ps1`.

The deterministic test suite currently contains 35 tests.  The full validator
runs 90 combinations formed from nine `(s,t,alpha)` triples, all collision-free
band widths from 1 through at most 4, and three right-hand-side patterns.  It
uses a 224-bit sparse solver and a separately coded 352-bit dense Arb oracle.
The checked invariants are:

1. the dense oracle point lies in every returned coordinate box;
2. the actual candidate/oracle discrepancy does not exceed the certificate;
3. an independently recomputed retained-band residual is bounded;
4. an explicit omitted-tail sum is below `delta_upper`; and
5. an explicit retained `E` norm is below `q_upper`.

The recorded full-grid result is 90/90 with no failure in any category.  The
largest observed candidate/oracle-error ratio was
`0.87685491687548034`, at `(s,t,alpha,w)=(9,13,2,4)` for the basis RHS.

Both implementations using Arb share the same arithmetic library.  The
validator is independent in formula and code path, not in arithmetic backend.

## Cross-language C++/Arb replay

The release also emits four deterministic exact C++ records and consumes them
with a separately coded 384-bit Arb reconstruction.  On Linux after the C++
build and Python installation:

```bash
python -m hvdh_cert.validate_cpp_certificate_replay \
  --binary ./build/pnm_certificate_replay
```

On the recorded Windows/WSL environment, set `PYTHONPATH` to the repository's
`python` directory and use:

```powershell
python -m hvdh_cert.validate_cpp_certificate_replay `
  --runner wsl.exe `
  --binary '/mnt/c/path/to/certified-hvdh/build/pnm_certificate_replay'
```

The replay covers `w=0,1,2,3`, ranks zero through six, and the even-`s`
ties-up convention.  It checks all 86 retained coefficients against
`exp(-pi*x)` balls, replays every integer residual/radius identity, explicitly
sums a finite omitted tail and encloses the rest analytically, verifies the
full `q` bound, and dense-solves a ball enclosure of the full operator.  The
C++ emitter also runs exact basis probes so its public coefficient record must
match the private table used by `verify_candidate`.

The recorded result is 4/4 cases with solution-error units `1, 5, 6, 16065`.
The producer and checker use different arithmetic implementations, but this is
still finite testing rather than a formal semantics or code-refinement proof.

## Complete one-dimensional map replay

The second C++ emitter exposes the complete residual-certified map

```text
P_t -> C -> N^-1/2 -> D0 -> P_s^-1
```

and the separately coded validator reconstructs every stage with 448-bit Arb:

```bash
python -m hvdh_cert.validate_cpp_gaussian_composition \
  --binary ./build/pnm_gaussian_composition_replay
```

It independently rebuilds the infinite normalized operator using explicit
displacements through `|h|<=16` plus an analytic remaining tail, solves the
full ball matrix, applies exact half/permutation stages and transcendental
`D0`, and checks strict coordinate containment in the emitted C++ error radius.
The recorded result is 5/5 cases (`w=0,1,2,3`, relaxed-only, strong, and even-`s`
ties-up) at python-flint 0.9.0 / FLINT 3.6.0.  Six mutation regressions reject
wrong operator order, ties, candidate, `D0`, and final permutation data.

This is finite cross-language evidence, not a proof of the C++ source semantics
or a uniform Gaussian-inverse success theorem.

## Forward Gaussian replay

The third C++ emitter records the exact open-cutoff row plans, fixed-grid
inputs and outputs, and sharpened `A=S/2` error/norm ledger.  A separately
coded 640-bit Arb validator directly sums the full periodic Gaussian and adds
a directed geometric enclosure for every translate outside its explicit
window:

```bash
python -m hvdh_cert.validate_cpp_forward_a \
  --binary ./build/pnm_forward_a_replay
```

The recorded result is 4/4 axes and 48/48 target rows for `5->8` and `7->16`
at `p=104,256`.  Maximum retained row counts are `44` and `64`, the sharp
strict radii are `155` and `225` ULPs, and the independently replayed map-norm
cap is `3/4`.  Six mutations reject a closed-cutoff convention, wrong row
count, changed ledger, undersized norm cap, changed input, and displaced
output.  This remains finite cross-language evidence.

## Supplied external additive-constant report

The arithmetic in the user-supplied report is independently replayed by:

```bash
python tools/verify_external_explicit_a.py
```

Success verifies the quoted integer ledger and the tighter `3457*A` induction
closure only.  It deliberately prints that the unavailable primitive/source
budgets remain unverified; see `docs/EXTERNAL_EXPLICIT_A_AUDIT.md`.

## Sparse structural check

```bash
hvdh-cert-benchmark
```

For each case, `band_matrix_nonzeros` must be exactly `s*(2*w+1)`.  The
candidate path stores sparse rows, ordinary-band LU dictionaries, `O(sw)`
inverse selector columns, and a `2w` Woodbury core.  The dense oracle is a
separate validation path and is not counted in the sparse claim.

Wall-clock timings and Python allocation measurements are diagnostics that
depend on the machine and runtime.  They are deliberately not used as proof of
an asymptotic bound.

## Failure records

Regression tests preserve, rather than hide, these regimes:

- parameters outside `gcd(s,t)=1` or `2w<s`;
- parameters below the package's endpoint-extended condition
  `alpha^2*(t/s-1) >= 1` (HvdH Section 4.4.2 states the strict regime; equality
  is a separately recorded repository corollary);
- a deliberately forged zero or perturbed candidate;
- a band too narrow to meet a strict radius budget;
- a Neumann iteration cap too small to certify the requested radius; and
- an adaptive precision/bandwidth work cap exhausted without acceptance.

Every adaptive attempt is retained in a machine-readable ledger.  Exhaustion
raises an explicit failure; it is never relabeled as a certificate.

## Status vocabulary

- `KNOWN`: imported from a cited source.
- `PROVED`: proved conventionally in the checked-in proof.
- `COMPUTATIONALLY VERIFIED`: established for the stated finite executions.
- `CONJECTURED`: supported but not proved.
- `LEAN VERIFIED`: reserved for theorem code compiled without placeholders;
  this repository currently makes no Lean-verification claim.

# Guarded finite recursive Section-5 witness

Status date: 2026-08-14.

This note records the exact boundary of the repository's self-recursive
Harvey--van der Hoeven execution.  It is the first path in this repository that
passes the Section-5 multiplication backend back into itself and accepts a
strictly smaller nested Section-5 product.  It is a finite integration witness,
not an asymptotic parameter family and not an `O(n log n)` theorem.

## 1. Certified route

`executable_recursive_section5_policy()` installs one route:

| parameter | value |
|---|---:|
| source shape | `(5,7)` |
| target shape | `(8,8)` |
| `S`, `T`, ring dimension | `35`, `64`, `8` |
| `alpha`, `p`, chunk bits | `7`, `336`, `48` |
| accepted input interval | `257..864` bits |
| base threshold | `256` bits on either operand |
| active Section-5 depth cap | `2` |
| total Section-5 attempt cap | `2` |
| `theorem_profile` | `false` |

The preflight checks every finite condition it claims: odd pairwise-coprime
source dimensions, power-of-two targets, `gcd(s_i,t_i)=1`, target divisibility,
`alpha^2<p`, `gamma=2 d alpha^2=196<=336`, residual-option consistency, tensor
sizes, and the published Gaussian inverse domain.  In particular,

```text
alpha^4 = 2401,
2401(8-5) = 7203 > 336*5 = 1680,
2401(8-7) = 2401 > 336*7 = 2352.
```

Thus this witness uses the paper's proved Neumann inverse rather than the
relaxed residual replacement.  For `c=ceil(n/48)`, the no-cyclic-wrap condition
`2c-2<S=35` holds through `c=18`, giving the exact route capacity
`18*48=864` bits.

No public caller may turn this into a theorem profile.  Both the route
preflight and the underlying Section-5 API reject `theorem_profile=true`.

## 2. Runtime descent certificate

Every backend invocation records both operand lengths and the active parent's
maximum length.  A nested Section-5 attempt is permitted only if

```text
max(child_bits) < max(parent_bits)
```

by at least the configured descent margin.  Calls are sent to the exact
schoolbook fallback if either operand is at most 256 bits, no certified route
contains the size, the child is nonshrinking, a resource bound fails, or the
depth/attempt cap is exhausted.  Runtime `invalid_argument`/`logic_error`
fallback is a separate explicit policy switch and is disabled in the shipped
witness: unexpected certificate or programming errors fail closed instead of
being hidden.  If an application opts into that recovery mode, the complete
product is recomputed by schoolbook and the abandoned work remains in the
trace.

Exact aggregate fallback counts are retained with checked additions in this
dispatcher.  Only 64 representative string-bearing child-fallback records are
stored, preventing the trace itself from consuming memory proportional to the
number of arithmetic leaves.  Root and opted-in runtime-rejection records are
mandatory and counted separately.  Phase-local counters elsewhere in the
inherited implementation remain fixed-width diagnostics, not a source-to-TM
proof.

## 3. Replayed witness

The deterministic release case multiplies dense 800- and 797-bit operands.  Its
recorded trace is:

```text
root accepted Section-5 call:    800 x 797 bits
nested accepted Section-5 call:  336 x 336 bits
Section-5 attempts/acceptances:  2 / 2
maximum active depth:            2
backend dispatches:              28,178,998
schoolbook fallbacks:            28,178,996
nonshrinking fallbacks:           1,585,261
depth-limit fallbacks:               62,012
attempt-limit fallbacks:            677,709
representative/mandatory events:  64 / 0
omitted fallback events:          28,178,932
```

The C++ regression compares the result with the dependency-free schoolbook
multiplier.  A separate black-box Python process regenerates the two operands,
runs the public CLI, checks the product with Python's bigint, and requires the
trace tokens `attempted=2`, `accepted=2`, `recursive_accepted=1`,
`strict_descent=PASS`, and `non_theorem=PASS`.

Run it with:

```bash
python tools/verify_recursive_witness.py --binary build/pnm_mul
```

or invoke `pnm_mul --section5-recursive <hex-a> <hex-b>` directly.  The CLI
hard-rejects operands above 864 bits in this mode.

## 4. What this establishes

- `COMPUTATIONALLY VERIFIED`: one exact root Section-5 multiplication really
  contains one accepted strictly smaller Section-5 multiplication.
- `COMPUTATIONALLY VERIFIED`: all remaining backend requests terminate through
  explicit, counted fallbacks and the final product agrees with two exact
  bigint implementations.
- `PROVED` as finite guard logic: an accepted child is strictly smaller, every
  accepted route is non-theorem, and finite depth/attempt caps prevent an
  infinite accepted recursion chain.

It does **not** establish a uniform parameter generator, prime selection,
source-to-multitape cost refinement, a contracting normalized recurrence, or a
practical crossover.  The 28 million dispatches also make clear that a
production backend must distinguish expensive point products from the many
small fixed-grid arithmetic products instead of routing every multiplication
through the general dispatcher.

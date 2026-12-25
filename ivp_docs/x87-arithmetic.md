# Extended arithmetic

Two settings select the arithmetic, each `OFF`, `SOFT` or `HARD`:

| Setting | `OFF` | `SOFT` | `HARD` |
|---|---|---|---|
| `IVP_X87_ARITHMETIC`: the restored x87 evaluation and write-back sequences | ordinary floating-point expressions | portable integer arithmetic | the host x87 |
| `IVP_X87_ARITHMETIC_TRANSCENDENTAL`: `IVP_Inline_Math`'s sine, cosine, arcsine, arccosine, arctangent and exponential | the host C library | the x87 instructions and C runtime sequences in software | the host x87 instructions |

`SOFT` gives the same results on every target. `HARD` needs a 32-bit x86
target and gives the same results as `SOFT` for the arithmetic; the
transcendental instructions' last bit differs between processor vendors, so a
`HARD` transcendental selection follows the executing processor, as the
original build does.

An empty `IVP_X87_ARITHMETIC` follows `IVP_ENABLE_X87_EMULATION` (`SOFT` when
it is `ON`, otherwise `OFF`); an empty `IVP_X87_ARITHMETIC_TRANSCENDENTAL`
follows `IVP_X87_ARITHMETIC`. Both default to `OFF` when building IVP directly.
A parent project can select them before adding IVP.

```sh
cmake -S . -B build -DIVP_X87_ARITHMETIC=SOFT
cmake --build build --config Release
```

## Source ownership

- `ivp_utility/ivu_x87.hxx` and `.cxx` own extended values, arithmetic precision,
  rounding, exception status, conversions and transcendental operations.
- `ivu_float.hxx`, `ivu_linear.cxx` and `ivu_quat.cxx` own reciprocal square-root
  refinement, vector/matrix operations and quaternion algorithms respectively.
- Contact, collision, mass integration, controller and solver algorithms remain
  in their existing subsystem files. Local helpers share repeated calculations
  within those subsystems.
- `third_party/libx87` computes every x87 operation in software. A target
  `libx87::x87` that the including project already has is used instead.
- `third_party/softfloat` embeds pinned integer numerical sources that only the
  numerical tests use, to compare with.

## Values, rounding and control

`IVP_U_Float80` represents the significand and signed exponent independently of
the host ABI. Its explicit byte conversion uses the ten-byte little-endian
extended format; object padding is never serialized.

An `IVP_X87_Arithmetic` object owns fixed-size precision, rounding and exception
status. Operations allocate no memory. `load` converts an input exactly;
`store_float` and `store_double` round at the original memory write boundaries.
Keep a register-width intermediate as `IVP_U_Float80` when a later comparison or
operation uses it. Return it explicitly across internal numerical calls.

The software operations are libx87's `x87_state_t` operations; the class only
gives them its names and types. `tests/numerics/x87_fast_path_test.cxx` compares
values and exception flags with the vendored SoftFloat. The transcendental
instructions follow Intel processors.

With `IVP_X87_ARITHMETIC=HARD`, the same operations, `square_root`,
`round_integer` and `scale` run on the host x87 while the executing FPU also
uses 64-bit precision and nearest rounding (checked when the selection is
made); otherwise they take the software paths. Host operations raise the
host's exception flags, as the original build's do, not the object's.

With `IVP_X87_ARITHMETIC_TRANSCENDENTAL` other than `OFF`, `IVP_Inline_Math`
evaluates sine, cosine, arctangent and the exponential with the operations the
original build inlines (`fsin`, `fcos`, `fpatan` and the `f2xm1`/`fscale`
sequence), and arcsine and arccosine through `arcsine` and `arccosine`, which
follow the C runtime's x87 implementation the original build calls. No host
math library takes part, so these results do not depend on the platform's
libm. The runtime returns asin and acos rounded to binary64 unless the control
selects 53-bit precision with nearest rounding. `HARD` executes the
transcendental instructions on the host under the same condition as above.

`IVP_X87_Control` supplies thread-local precision and rounding. Explicit control
works on every supported target. On 32-bit MSVC, the native control word remains
authoritative, including changes made by surrounding callers; other targets
default to 64-bit significands and nearest-even rounding. Callers that require
the same arithmetic on multiple targets should
set the control explicitly. Hull construction selects 64-bit precision and
leaves that selection active for subsequent operations.
On 32-bit MSVC, setting explicit control also updates the native precision and
rounding used by ordinary surrounding expressions. Reset restores the native
control saved before the first override.

The built-in anomaly manager supplies an extended gravity-based penetration
speed through `get_push_speed_penetration_extended`. Custom managers inherit an
adapter to the existing float-valued virtual function. A custom manager can
override the extended query when it needs to supply a wider result. The default
environment creates the built-in gravity manager through `create_default`.

## Certified double arithmetic

With `SOFT` on a 64-bit target the frequently used sequences run in ordinary
double arithmetic first, together with a bound on the distance from the value
the model would have, and each store, spill or comparison is taken only when
every number within the bound gives the same answer. Otherwise the whole
sequence (in a row operation, the one element) is discarded and evaluated by
the next, slower form, at last by `IVP_X87_Arithmetic`. The results are the
model's in every case. The CMake
setting `IVP_X87_CERTIFICATES` selects `OFF`, `ON` (the default), `COUNT` (calls
and fallbacks per place) or `CHECK` (both ways for every call, abort on the
first difference); `COUNT` and `CHECK` are for single-threaded tests.

`ivu_x87_certified.hxx` holds the arithmetic. A sequence is written once, as a
generic function of its arithmetic, and `ivp_x87_evaluate` runs it.

### The forms

1. `IVP_X87_Quick` (`ivp_x87_evaluate_quick`), for sequences that only store
   floats or compare: plain doubles, each with one bound of about 2^-53 of its
   size. A store as a double is decided only for an exact value.
2. `IVP_X87_Certified`: the bounds below, near 2^-64. Points, matrices,
   quaternions and some whole functions of the engine have a form with one lane
   an axis in its place (`ivp_x87_evaluate_lanes`, `ivu_x87_rows.cxx`).
3. `IVP_X87_Careful`, for what is left undecided, mostly ties and cancellation: no
   bounds, every operation makes the model's own 64-bit value as `hi + lo`.
4. The model.

One library serves every x64 processor. Where AVX2 and FMA are found at run time
(`ivp_x87_processor_fuses`, asked once for a sequence), the lane forms and the
second and third form with fused products run; otherwise the portable ones. With
the environment variable `IVP_X87_PORTABLE` set, to any value, the portable ones
run on every x64 processor, which is how a test reaches them; the results are
the same. All fused instructions are in functions named
`ivp_x87_evaluate_fused...` or `..._lanes`. On ARM64 the fused product is always
there; its lanes serve the rows of the solver only. A fused operation gives the
rest of a product and never replaces two roundings of the model by one. A 32-bit
build has the model alone.

### Bounds

`u` is 2^-64: the model rounds each operation to 64 significant bits, by at most
`u` of the result. A value is held as `hi + lo` and `error`, and the model's
value lies within `error * (1 + 2^-20)` of `hi + lo`.

- **Product, sum.** The exact product (Dekker) or sum (Knuth) of two doubles is a
  pair of doubles without error. The operation adds the errors of its operands
  (a product scales them) and one rounding of the model. That rounding is at
  most `u |hi|`, and also at most the distance to any number of 64 bits, for
  which `hi` serves: `|lo| + error`. So an exact result keeps error 0. The
  roundings of `lo` itself are 2^-53 of `lo`, which is at most 2^14 errors: they
  are inside the factor `1 + 2^-20`.
- **Sums of products of floats.** A product of two floats is a double. Their sums
  follow `lo` exactly; the closer 64-bit number `hi + grid`, `grid` being `lo`
  cut to 2^-62 of `hi`, bounds the model's rounding.
- **Three or four products** (`dot3`, `dot4`). One bound for the whole sum: `u`
  times the sizes of all products and partial sums, three products and two sums
  or four and three. The model's roundings are also bounded by the rests of the
  products and sums. With `r` the rests and each rounding at most the distance
  to the double beside it, three products give at most 7 times the rests and
  four at most 15; 8 and 16 are used.
- **Quotient, square root.** One correction step from the double result, the
  operands' errors carried through the derivative, one rounding of the model.
- **Inverse square root** (`isqrt`, two or three Newton steps in extended
  arithmetic). The last step computes `r (1 + c)`, `c = 1/2 - (s/2) r r`. Two
  roundings on a number near 1/2, the rounding of `1 + c` and the final product
  give 3 `u` (`c` itself is a difference of close numbers and exact); 3.01 is
  used. What the iteration leaves after two steps is not a rounding: it is
  computed from the seed, which depends on the high word of the square alone.
  An error of the square enters with half its relative size (0.51 is used). A
  square whose error could change that word, or fewer than two steps, is left
  to the model.
  The quick form uses the inverse root itself: the seed is off by at most 0.0887,
  at 8/3 of a power of four, and four corrections (two steps) leave 2^-46.8 of
  that. Its bound is 2^-46.
- **Exponential.** `2^n e^r` with a polynomial of degree 14 is within 2^-51; the
  model's own way through `log2(e)` and `f2xm1` is within 2^-50 of that for
  arguments below 128. Good enough for floats only.
- **Sine** below 1/4, where the model uses one polynomial, `a + a F(a^2)`, without
  its table and without reducing the angle. The certified value is the same
  polynomial with the model's coefficients, so only roundings separate the two:
  the model's inside `F` count for little because `|F|` is below 1/90, its
  closing one is `u`. 1.8 `u` is used. The polynomial's slope is at most 1: an
  error of the angle passes unchanged. Larger angles go to the model.
- **Arctangent** of `(x, y)`. The model's choices (which operand is larger, which
  of 33 table entries, which of two polynomials) need not be repeated: both
  sides are bounded against the true angle, the model with the errors of its
  table, of its polynomials and of its `pi`, and 4.7 `u` covers both. `asin` and
  `acos` are the arctangent of a certified root, rounded once as a double like
  the runtime's.
- **A product before a cancellation** (`multiply_exactly`). The exact product is
  known, so the model's rounded one can be made: the rest cut to a multiple of
  the last of 64 bits, ties to even. It has error 0, and `1 - c c` with `c`
  near 1 keeps its precision.
- **Store as a double.** `hi` is the nearest double to `hi + lo`. The store is
  decided when adding `lo + error` and `lo - error` to `hi` both give `hi`. The
  model's value has 64 bits, so one that lies beyond the tie lies beyond it by
  at least 2^-64 of `hi`, more than the roundings in this test.
- **Store as a float.** Rounding is monotonic: when both ends of the interval,
  widened by 2^-52 of `hi`, give one float, every value between does. An
  interval that contains zero is not decided (the sign of a zero result).
- **A double on its way to a float or a comparison** (`ivp_x87_within_double`). The
  model's double lies within 2^-53 of its extended value. The bound grows by
  2^-52 of the sizes, and which double it is stays open; only the float or the
  answer has to be certain.
- **Comparison.** Decided when the difference exceeds its bound, or is exactly
  zero.

### Exact roundings

A bound decides nothing in two cases that the engine's data has all the time.
Numbers of few bits give sums that end exactly between two doubles, and where
nearly everything cancels (the pivot column of an elimination) the first
operations' roundings are the result. Where a place has many of them, the
product before the sum is rounded as the model rounds it
(`ivp_x87_multiply_exactly`), the sum follows its parts exactly, and the
difference of two floats is taken as one double where that is exact
(`ivp_x87_exact_difference`, undecided otherwise). Doing this for every
operation of a sequence decides nearly everything, but costs more than the model.

### Range

A loaded double is zero or between 2^-190 and 2^121 in size; others go to the
model, as do NaNs. A product of extended values below 2^-900 that is not zero is
undecided. No product, rest or bound then underflows or overflows.

### Rows of the solver

`ivu_x87_rows.cxx` computes `to += factor * from` and `row *= 1 / divisor` four
elements at a time with AVX2 and FMA, detected at run time, or two at a time with
NEON, and otherwise one at a time in portable code. The formulas are the ones
above; the fused operation only produces the rest of a product, which is exact
either way. (`a * b + c` fused to one rounding would not be the model's result: the
model rounds the product, the sum and the store.) The elimination of the dense
solver is the same operation with the products rounded exactly, because its pivot
column cancels to the rounding of the product.

A kernel ends with one test over all its lanes. With MSVC a second branch between
two lane tests kept values in ymm registers behind `vzeroupper`: the upper halves
stayed dirty and all SSE code after the call slowed down. The end of a row stores 1 to
3 elements, which needs branches, so it takes both halves of the result before them.
MSVC 14.44 shows this and 14.51 does not: look at the compiled functions, not only at
a benchmark of one.

### Positions

`ivp_x87_inverse_position`, the inverse of a placement times a point, computes its
three axes side by side with AVX2 and FMA, detected at run time (x64). The bound
of an axis is `u` times the sizes of its three products and two sums, plus the
roundings of the three differences times the matrix elements; 1.01 `u` covers what
the double arithmetic of the low parts loses. When one axis is not certain, or
is zero, the whole position goes to the scalar form, and from there to the model.

### Conditions

The object's control selects 64-bit precision and nearest rounding (checked per
call). The compiler keeps the order of operations and does not contract
`a * b + c`: no fast-math (checked), `-ffp-contract=off` with GCC and Clang. The
thread's SSE or NEON control word is the default one, nearest rounding without
flushing to zero, as all other double arithmetic of the library expects; this
is not checked. The object's exception flags are not raised by a certified
sequence; the library does not read them.

`tests/numerics/x87_certified_test.cxx` compares every kind of sequence with the
model on random operands, on constructed ones at and beside ties, with
cancellation, near the ends of the range, and on special values. For the sine and
the arctangent it also measures the distance between the model and the certified
value and requires it to stay inside the bound. Their bounds are computed by
`tools/x87_trig_bounds.py` in exact rational arithmetic from the constants in
`third_party`; the script fails when a bound or a constant in the header is not
what it derives. The other derivations above were made by hand and are not
machine-checked. Random chains of operations are therefore followed step by step,
the model beside them, and every value has to keep its bound: in the quick form a
wrong bound is far too small to show in stored floats. The factors 8 and 16 of
the rests are one part the test cannot falsify: a sum with rests that small is
decided the same way with a smaller factor.

## Compilation

Scalar API returns and memory writes are separate operations. A 32-bit MSVC ABI
adapter returns a computed value through ST0 without narrowing it prematurely.
Internal portable numerical calls pass `IVP_U_Float80` explicitly; other scalar
ABIs receive the declared float or double representation.

The arithmetic implementation and embedded numerical sources use C++11
privately; the public arithmetic header remains usable from C++98. Supported
Release builds enable interprocedural optimization across the numerical backend
and solver libraries. The numerical backend uses portable integer arithmetic
and does not depend on host `long double`, native x87 arithmetic or CPU emulation, except for the `HARD` selections.

With the option disabled, the embedded dependency and arithmetic library are
excluded. The original subsystem algorithms use their ordinary floating-point
expressions. Behavioral decisions are implemented directly, independently of
the arithmetic option.

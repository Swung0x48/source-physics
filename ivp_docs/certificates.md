# Certified stores for private x87 expressions

IVP_X87_CERTIFICATES defaults to OFF. ON allows a caller to evaluate a
private expression in hardware double arithmetic before calling the
model. CHECK also runs the model on accepted inputs and compares each
store by representation, including the sign of zero. The optimization
applies to 64-bit builds with IVP_X87_ARITHMETIC=SOFT.

Keep the existing IVP_Eval expression as the fallback. Read the control
word once. Use the fast path only for 64 significant bits, nearest
rounding, gradual underflow and masked exceptions. Keep contraction off.
An expression with caller-visible arithmetic flags must use the model.
A speculative evaluation can change the hardware status flags.

## Bound

For one register the high and low doubles approximate the model value
to within error times (1 + 2^-20). A sum of two doubles retains the
exact residual through libx87's TwoSum. For the product, splitting the
operands into high and low parts gives the residual without requiring
hardware FMA. On arm64 libx87's TwoProd obtains it with FMA.

For addition, add the incoming bounds. For multiplication, scale each
bound by the magnitude of the other input and add their product.
The model rounds the result to 64 significant bits. Bound this by
2^-64 times the magnitude of the leading component or by the distance
to a representable neighbor, whichever is smaller. The latter keeps
exact operations exact. A sum with a tracked residual can also use
the nearby representable point formed by rounding the residual to the
local grid. When converting such a sum to a general pair, charge at
least 2^-14 of the residual for further low-part rounding.

For division and square root, correct the double estimate once using
the residual. Limit the relative uncertainty of the divisor or
radicand to 2^-50. Propagate the uncertainty through that correction
and include the model's rounding. The final inflation covers the
rounding of the low component and of the bound over short expressions.

## Caller obligations

Limit the expression to five loaded factors between stores unless
intermediate ranges are bounded separately. Nonzero double inputs
have exponents between -190 and 120. Refuse vanishing products
below 2^-900 to leave room for the residual. Do not commit a result
until the whole expression succeeds. If a comparison straddles zero
or a store straddles a rounding boundary, discard the whole candidate.

The numeric tests compare accepted stores and comparisons against
libx87 over wide inputs, cancellation, powers of two, midpoint ties,
tiny values and exceptional inputs. Random chains check the bound
at intermediate steps, even when the final store would hide a mistake.

## Inverse square root and normalization

The model stores the square to a double for the seed. The first
correction multiplies half the square by the estimate twice. Subsequent
corrections multiply the squared estimate by half the square. There are
four corrections in the two-step mode and five in the three-step mode.

Let the relative error of the estimate be e. One exact iteration
leaves -e² (1.5 + 0.5 e). Apply this recurrence four times to the
relative error of the actual integer seed for the shorter sequence.
Decline if the square's uncertainty can change the seed's high word.
For the longer sequence the remaining iteration error is below the
rounding allowance. The last correction has two roundings near one
half, a rounded addition to one and a rounded final multiplication.
Use 3.01 units of 2^-64 plus 0.51 times the square's relative uncertainty.
Decline shorter sequences and inputs outside the supported range.

The scale uses the extended square, including for the length returned
by normalization. All three components and the optional length must
be decided before writing back, including when the caller aliases
the input and output.

## Binary32 outputs

For short expressions with a binary32 output, two binary64 values hold
a center and radius. Propagate input error and allow two binary64 units
of relative error at each operation. A binary64 spill widens the radius.
A binary32 spill has to round uniquely before the next operation.
An integer step also requires a unique truncation after allowing for
rounding both endpoints. Test the bounds of intermediate expressions
against the model even when the stored floats would agree.

## Dispatch

The existing thread control state records support for AVX2, FMA and
operating-system vector state together. On arm64 the row operations use
libx87 NEON pairs. Set IVP_X87_PORTABLE before starting the process to
disable both vector paths. The scalar certificates and model fallbacks
remain available. The switch is read on first use of the thread state.
It has no effect on another library's CPU dispatch.

The matrix and position routines can use an error bound valid for
every order of three products. An intermediate store still matters.
The position transform spills the X component before adding the origin.
Collision-space conversion keeps that sum extended.

The stability test in the linear solver may prove only the comparison.
Its residual buffer is scratch storage and the next LU operation fills
it before use. An uncertain comparison repeats the full calculation.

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
follows `IVP_X87_ARITHMETIC`. Both default to `SOFT` when building IVP directly, preserving the default
`IVP_ENABLE_X87_EMULATION=ON`.
A parent project can select them before adding IVP.

```sh
cmake -S . -B build -DIVP_X87_ARITHMETIC=SOFT
cmake --build build --config Release
```

## Source ownership

- The `third_party/libx87` submodule pins the C backend on branch `c` for extended values, arithmetic precision,
  rounding, exception status, conversions, fast/native paths and transcendentals.
- `ivp_utility/ivu_x87.hxx` and `.cxx` adapt IVP values and thread control
  to `x87_float80_t` and `x87_state_t` from `libx87/x87.h`.
- `ivu_float.hxx`, `ivu_linear.cxx` and `ivu_quat.cxx` own reciprocal square-root
  refinement, vector/matrix operations and quaternion algorithms respectively.
- Contact, collision, mass integration, controller and solver algorithms remain
  in their existing subsystem files. Local helpers share repeated calculations
  within those subsystems.

Initialize dependencies with `git submodule update --init --recursive`.
Installed IVP packages resolve `libx87::x87` with `find_dependency(libx87 CONFIG)`.

## Values, rounding and control

`IVP_U_Float80` represents the significand and signed exponent independently of
the host ABI. Its explicit byte conversion uses the ten-byte little-endian
extended format; object padding is never serialized.

The numerical and precision-scope headers preserve their normal library ABI
when included under a host packing directive, and restore the caller's packing
setting afterwards. The packed-consumer regression compares layouts from
separate translation units before exercising arithmetic through the library.

An `IVP_X87_Arithmetic` object owns fixed-size precision, rounding and exception
status. Operations allocate no memory. `load` converts an input exactly;
`store_float` and `store_double` round at the original memory write boundaries.
Keep a register-width intermediate as `IVP_U_Float80` when a later comparison or
operation uses it. Return it explicitly across internal numerical calls.

Use `IVP_X87_Value` for local expressions that share a single
`IVP_X87_Arithmetic` object. Construct operands from scalars or existing
register values. The four binary operators use the borrowed environment,
including its rounding and exception flags. Read `.value` before the
environment goes out of scope. Only an explicit store narrows the result.

With 64-bit precision and nearest-even rounding, `load`, `store_float`,
`store_double`, `add`, `subtract`, `multiply` and `divide` evaluate normal and
zero operands inline with integer arithmetic (`libx87/detail/fast.h`) when the
result is normal or zero. Every other case, precision and rounding uses the
general C implementation. Both paths produce the same values and exception
flags; `tests/numerics/x87_fast_path_test.cxx` compares them.

With `IVP_X87_ARITHMETIC=HARD`, the same operations, `square_root`,
`round_integer` and `scale` run on the host x87 while the executing FPU also
uses 64-bit precision and nearest rounding (checked before every operation);
otherwise they take the software paths. Host operations raise the
host's exception flags, as the original build's do, not the object's.

With `IVP_X87_ARITHMETIC_TRANSCENDENTAL` other than `OFF`, `IVP_Inline_Math`
evaluates sine, cosine, arctangent and the exponential with the operations the
original build inlines (`fsin`, `fcos`, `fpatan` and the `f2xm1`/`fscale`
sequence), and arcsine and arccosine through `arcsine` and `arccosine`, which
follow the C runtime's x87 implementation the original build calls. No host
math library takes part, so these results do not depend on the platform's
libm. The runtime returns asin and acos rounded to binary64 unless the control
selects 53-bit precision with nearest rounding. Software runtime sequences
merge their exception status into the calling arithmetic object, including
inexact results and invalid arguments. `HARD` executes the
transcendental instructions on the host under the same condition as above.

`IVP_X87_Control` supplies thread-local precision and rounding. Explicit control
works on every supported target. On 32-bit x86, the native control word remains
authoritative, including changes made by surrounding callers; other targets
default to 64-bit significands and nearest-even rounding. Callers that require
the same arithmetic on multiple targets should
set the control explicitly. Hull construction selects 64-bit precision and
leaves that selection active for subsequent operations.
On 32-bit x86, setting explicit control also updates the native precision and
rounding used by ordinary surrounding expressions. Reset restores the precision
and rounding saved before the first override, preserving unrelated fields.

`ivu_fpu.hxx` owns control-word access and temporary precision scopes. Event
stepping selects 64-bit precision through this interface and restores the prior
precision on normal return and stack unwinding. A bound host environment is
used by both stepping and extended arithmetic. Without a host, non-x86-32
emulation uses a thread-local control word; native builds on those processors
need no precision override. This avoids unsupported native precision requests
on x64 and ARM. Precision scopes preserve rounding and unrelated fields, and
do not change the explicit override/reset state.

The built-in anomaly manager supplies an extended gravity-based penetration
speed through `get_push_speed_penetration_extended`. Custom managers inherit an
adapter to the existing float-valued virtual function. A custom manager can
override the extended query when it needs to supply a wider result. The default
environment creates the built-in gravity manager through `create_default`.

## Physics evaluation order

The component indices on `ivp_point_dot`, `ivp_point_square` and
`ivp_matrix_projection` specify the order of the three terms. Use the
existing `dot_product_extended` (Z, Y, X) and `quad_length_extended`
(X, Y, Z) methods when their order and input types match.

| Path | Precision boundary |
| --- | --- |
| Point against face | Subtract the Y/Z/X face projection from the Z/X/Y point projection before the float store. Edge selection compares the wide gradient with the stored minimum. |
| Collision events | Keep the scaled radius wide through the gap addition. Compare the step against the time remaining before doubling it for a first crossing. Truncate the extended slot count toward zero before applying the one-slot minimum. |
| Collision candidates | Both tree searches subtract centers and sum radii before any float store. Reject only strictly separated spheres. |
| Scalar constraint rows | LU products start at the last column. Aligned products and trial residuals start at the first. Active columns follow the current permutation, with the ignored column added last. |
| Active set | Store the selected step as double before updating both vectors. When removing a variable, keep the reciprocal wide while rescaling the last row of L. |
| Gaussian elimination | Store the pivot reciprocal and each row factor as double. Keep the right-hand side wide across the descending subtractions and through the singularity test or final division. |
| Friction pressure | Preserve the gap difference and the adhesion product before testing the proposed solution. The optional penalty step stores each accumulated impulse and pretension as float. Only the second sweep contributes to the residual. |
| Contact reaction | Spill the world cross product's Z component to float before inverse rotation. Use the unrounded projected Z for the first inverse inertia product. |
| Tangential friction | The reaction matrix supplies its upper triangle. Store the first inverse diagonal and off-diagonal as double. Keep the last diagonal wide until both impulses are stored as float. |
| Friction limits | Compare the squared impulse before narrowing the reciprocal square root input to float. The friction ellipse stores its squared limit as float and compares it with the wide squared surface length. The cosine polynomial starts from a float angle square. |
| Gyroscopic integration | Store each inertia coefficient as double and each angular acceleration as float. Update all three velocities from the same substep input. Only Z has an intermediate double store. |

The short-circuit checks for near-zero determinants, the friction limit,
the rotation substep threshold and the time of the next collision all affect
control flow. Preserve their comparison inputs and the original store sites
when changing nearby expressions. The focused tests are `ivp_matrix_precision`,
`ivp_legacy_sphere_grid`, `ivp_legacy_contact_reaction`,
`ivp_legacy_constraint_rows`, `ivp_legacy_constraint_solve`,
`ivp_legacy_collision_candidates`, `ivp_legacy_collision_steps`,
`ivp_legacy_anisotropic_friction`, `ivp_legacy_friction_pressure` and
`ivp_legacy_gyroscopic_step`.

## Compilation

Scalar API returns and memory writes are separate operations. A 32-bit MSVC ABI
adapter returns a computed value through ST0 without narrowing it prematurely.
Internal portable numerical calls pass `IVP_U_Float80` explicitly; other scalar
ABIs receive the declared float or double representation.

The arithmetic implementation and embedded numerical sources use C++11
privately; the public arithmetic header remains usable from C++98. Supported
Release builds enable interprocedural optimization across the numerical backend
and solver libraries. The numerical backend uses portable integer arithmetic
and does not depend on host `long double`, native x87 arithmetic or CPU emulation,
except for the `HARD` selections.

Hosts bind their floating-point environment through `ivu_fpu.hxx` and
`ivp_set_fpu_control_word_callbacks`, without selecting or inspecting IVP's
numerical backend. The interface is available in both build modes; native
arithmetic does not need the callbacks. With either software arithmetic or
software transcendentals enabled, this keeps
precision and rounding consistent with VxMath on all processors.
Bind before starting simulation threads, with no active precision scopes.
Changing the binding restores an outstanding explicit override on the calling
thread before replacing the callbacks. Hosts remain unaware of the backend.

The option covers the explicitly implemented kernels; it does not transform
every native floating-point expression in IVP or any third-party implementation.
The Win32 `/arch:IA32` consumer requirement remains part of this partial
coverage's x87 intermediate precision and floating-point return values. Removing it requires a separate numerical
migration and is not equivalent to disabling the software backend. The native
backend is built without `ivu_x87.cxx` or the integer numerical dependency.

## Native x86 regression tests

Build `tests/numerics` directly to avoid the rest of the engine and external
dependencies. Use CMake 3.25 or later for the commands below. Run the 32-bit
executables directly on an Intel or AMD x86 machine (a 64-bit OS with native
32-bit execution is suitable). Record the CPU model, compiler version, build
configuration and both backend selections with the results. Intel and AMD
runs are separate evidence for the hardware transcendental selections.

The existing 400,000-sample `ivp_x87_fast_path` test now clears both flag stores
before each operation and compares the union of object and host exception
flags with the general C routines. On the actual x86 scalar ABI, the conversion oracle also
models the `FLD m32/m64` used to return a stored float/double: reloading a
subnormal result adds the denormal-input flag. This is an ABI side effect, not
a difference in the rounded value; no exception bits are globally ignored.

`ivp_x87_runtime_state` adds 16 deterministic sqrt, round-to-integer and scale
cases at all three object precisions and four rounding modes. They cover
negative zero, nearest-even ties and their neighbors, NaNs, denormal operands,
exact subnormal results, underflow and overflow. Only a 64-bit-nearest object
with matching host control executes HARD instructions; other object modes
exercise software fallback. The existing host-control-change cases are
retained, with new checks that restoring control re-enables native dispatch
and that host and object flags remain sticky across the switch. All deliberate
hardware exceptions are masked; trapping/unmasked exception delivery is not
tested.

The sine/cosine checks distinguish the finite range boundary at `+-2^63`
from infinities, NaNs and unsupported encodings. Out-of-range finite operands
must be returned unchanged. The finite input immediately below the boundary
is checked for range, flags and a result in `[-1,1]`, without demanding identical
approximation bits. Five ordinary sin/cos/atan/f2xm1/fyl2x samples permit a
significand distance of two extended ulps with the same sign/exponent and
exception flags. That is a regression tolerance for these particular inputs,
not an architectural error bound or a claim of cross-vendor bit identity.
SOFT transcendental results are compared exactly.
The existing asin/acos runtime tests are retained.

On Windows, use PowerShell with Visual Studio 2022's x86 C++ tools installed:

```powershell
$modes = @(@('SOFT','SOFT'), @('HARD','HARD'), @('HARD','SOFT'), @('SOFT','HARD'))
foreach ($mode in $modes) {
    $a, $t = $mode
    $dir = "build/x87-msvc-$a-$t"
    cmake -S tests/numerics -B $dir -G "Visual Studio 17 2022" -A Win32 `
        "-DCMAKE_CXX_FLAGS=/arch:IA32 /fp:strict" `
        "-DIVP_X87_ARITHMETIC=$a" "-DIVP_X87_ARITHMETIC_TRANSCENDENTAL=$t"
    if ($LASTEXITCODE) { throw "configure failed: $dir" }
    foreach ($config in @('Debug','Release')) {
        cmake --build $dir --config $config --parallel
        if ($LASTEXITCODE) { throw "build failed: $dir $config" }
        ctest --test-dir $dir -C $config --output-on-failure
        if ($LASTEXITCODE) { throw "tests failed: $dir $config" }
    }
}
```

On Linux, install the compiler's 32-bit C++ runtime/development libraries
(for example, GCC multilib and 32-bit libc development files). Run this Bash
script once with `CXX=g++` and once with `CXX=clang++`:

```bash
set -eu
: "${CXX:=g++}"
flags='-m32 -march=i686 -mno-sse -mno-sse2 -mfpmath=387 -fno-fast-math -frounding-math -ftrapping-math -ffp-contract=off'
for pair in SOFT:SOFT HARD:HARD HARD:SOFT SOFT:HARD; do
    a=${pair%:*}; t=${pair#*:}
    for config in Debug Release; do
        dir="build/x87-$(basename "$CXX")-$a-$t-$config"
        cmake -S tests/numerics -B "$dir" -G Ninja \
            -DCMAKE_CXX_COMPILER="$CXX" -DCMAKE_BUILD_TYPE="$config" \
            -DCMAKE_C_FLAGS="$flags" -DCMAKE_CXX_FLAGS="$flags" \
            -DIVP_X87_ARITHMETIC="$a" -DIVP_X87_ARITHMETIC_TRANSCENDENTAL="$t"
        cmake --build "$dir" --parallel
        file "$dir/ivp_fast_path_test" # must identify an ELF 32-bit x86 executable
        ctest --test-dir "$dir" --output-on-failure
    done
done
```

Clang needs SSE disabled to accept `-mfpmath=387` on this target. Avoid
`-ffast-math`, MSVC `/fp:fast`, or a changed `long double` format. Release
exercises the repository's numerical IPO setting when the compiler supports
it; Debug provides a separate check without Release IPO.

Rosetta on Apple Silicon does not provide native 32-bit x86 execution.
An x86-64 diagnostic build that defines `_M_IX86` to reach the HARD wrappers
bypasses the target guard and uses a different ABI and FPU-control access
path. Its results cannot establish MSVC x86 or GCC/Clang `-m32` correctness.
Do not add such architecture overrides to native validation builds.

## Migrating scalar expressions

Include `ivu_evaluation.hxx` and keep one `IVP_Evaluation fp;` in the
enclosing operation. Pass it by reference to helpers. A temporary of type
`IVP_Evaluation::Value` borrows the arithmetic context and must stay within
its lifetime. Keep stored fields and public signatures unchanged.

```cpp
IVP_Evaluation fp;
const IVP_Evaluation::Value scale = fp(factor);
target = fp.store_double(fp(source) * scale + fp(target));
```

Preserve the original grouping, write-back and return boundaries. OFF uses
built-in operators on IVP_DOUBLE. Keep native kernels when changing their
evaluation order or replacing vector operations would change native behavior.

From the IVP root, pass one or more relative source paths to generate a
review patch. Omit `--patch` to print the diff.

```sh
python tools/test_migrate_expressions.py
python tools/migrate_expressions.py --patch rows.patch ivp_physics/ivp_great_matrix.cxx
```

The tool translates complete assignment and return expressions, including
multiline arithmetic, member loads, float and double spills, and explicit
LESS or GREATER equality checks. It preserves unordered and negated tests
for manual review. It changes local wide declarations with matching
initializers but leaves the context and platform guards to the caller.
Point operations must use the same fp context. Store and reload pairs
become spill_float or spill_double, which retain the rounded value for
further evaluation. Return operations are separate. Logarithm recognition
requires the original log2 product with the x87 ln(2) constant.

Review rounding changes by hand. Use truncate_int only for an in-range
integer conversion toward zero. It rounds the extended operand before
conversion and restores the context's rounding direction. Leave persistent
mode changes and calls with range flags intact.

Use `IVP_Evaluation::Vector` for three temporary register components.
`fp.store_extended(value)` keeps the precision of the current evaluation
and `fp(v[i])` reads a component. Keep persistent point types unchanged.
The template arguments of `dot`, `square` and `project` specify the
accumulation order. For projections the leading boolean selects the
transpose. `cross` uses wide products, so retain native point methods
where individual products must round to float.

The migration tool recognizes simple three-component declarations, axis
permutations and literal inverse square root resolutions from 0 through 3.
Review indexed operands and their declarations together. A cast to double
after a float store and a full-precision argument to `isqrt` need different
input handling even when the iteration counts agree.

For new internal helpers, pass the caller's evaluation by reference. A
returned Value may only refer to that caller's environment. Never return
a Value bound to a local evaluation. Existing extended ABI entry points
keep their arithmetic reference and raw return type. Inside one of these
functions use `IVP_Evaluation::Borrowed fp(context)` and finish with
`fp.store_extended(result)`. The caller passes `fp.context()` and wraps
the raw result with `fp(...)` before the next arithmetic operation.
This preserves the caller's rounding mode and exception flags without
reading the control word again.

The tool recognizes simple register constructors and known extended mass
and penetration calls. It skips raw register returns because choosing a
storage or return boundary requires reviewing the enclosing signature.
It does not resolve C++ types or prove operand purity. Review aliases,
volatile reads and evaluation order. Convert the context and temporaries,
check comparisons including unordered results, and merge matching branches
before building. An empty patch only means no supported calls were found.

## Android device regression

Configure a standalone build from the IVP root with an Android NDK toolchain.

```sh
cmake -S . -B build/android -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_TOOLCHAIN_FILE="$ANDROID_NDK_HOME/build/cmake/android.toolchain.cmake" \
  -DANDROID_ABI=arm64-v8a -DANDROID_PLATFORM=android-29 -DANDROID_STL=c++_static \
  -DIVP_BUILD_TESTS=ON -DIVP_INSTALL=OFF -DIVP_X87_ARITHMETIC=SOFT
python tools/test_android.py build/android --serial "$ANDROID_SERIAL"
```

The runner builds the core tests and, when configured, the arithmetic tests
for precision, flags, fast paths and packed layouts. It reads arguments from
CTest and runs the tests via ADB in a temporary device directory. No APK
is installed. Use a separate build directory for OFF.

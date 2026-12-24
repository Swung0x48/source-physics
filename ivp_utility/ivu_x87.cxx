// Extended-precision arithmetic, rounding and exception status.

#include <ivu_x87.hxx>
#include <ivu_x87_certified.hxx>

#include <ivp_softfloat.hxx>
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// 32-bit MSVC code compiled for the x87 (/arch:IA32) shares the native control
// word with the surrounding expressions and returns scalars through ST0. An
// SSE2 build behaves like every other target. The build passes the choice
// (IVP_X87_MSVC_IA32): this file is compiled for the toolchain's default
// either way, so its own _M_IX86_FP does not tell how the rest of IVP runs.
#ifndef IVP_X87_NATIVE_ABI
#if defined(_MSC_VER) && defined(_M_IX86) && defined(_M_IX86_FP) && _M_IX86_FP == 0
#define IVP_X87_NATIVE_ABI 1
#else
#define IVP_X87_NATIVE_ABI 0
#endif
#endif
#if IVP_X87_NATIVE_ABI
#include <float.h>
#endif

#if IVP_X87_HARD_LONG_DOUBLE
thread_local bool ivp_x87_control_is_explicit = false;
thread_local IVP_X87_Control ivp_x87_control =
    {IVP_X87_Arithmetic::PRECISION_64, IVP_X87_Arithmetic::ROUND_NEAREST};
static thread_local unsigned short ivp_x87_saved_host_control = 0;
#else
static thread_local bool ivp_x87_control_is_explicit = false;
static thread_local IVP_X87_Control ivp_x87_control =
    {IVP_X87_Arithmetic::PRECISION_64, IVP_X87_Arithmetic::ROUND_NEAREST};
#endif
#if IVP_X87_NATIVE_ABI
static thread_local unsigned int ivp_x87_saved_native_control = 0;
#endif

#if !IVP_X87_HARD_LONG_DOUBLE
IVP_X87_Control IVP_X87_Control::current()
{
    IVP_X87_Control result = ivp_x87_control;
    if (!ivp_x87_control_is_explicit)
    {
        result.precision = IVP_X87_Arithmetic::PRECISION_64;
        result.rounding = IVP_X87_Arithmetic::ROUND_NEAREST;
    }
#if IVP_X87_NATIVE_ABI
    // Native callers can change the control word after a software selection.
    // The executing FPU remains authoritative for the surrounding expressions.
    unsigned int native_control = 0;
    _controlfp_s(&native_control, 0, 0);
    const unsigned int precision = native_control & _MCW_PC;
    result.precision = precision == _PC_24 ? IVP_X87_Arithmetic::PRECISION_24
        : precision == _PC_53 ? IVP_X87_Arithmetic::PRECISION_53 : IVP_X87_Arithmetic::PRECISION_64;
    const unsigned int rounding = native_control & _MCW_RC;
    result.rounding = rounding == _RC_DOWN ? IVP_X87_Arithmetic::ROUND_DOWN
        : rounding == _RC_UP ? IVP_X87_Arithmetic::ROUND_UP
        : rounding == _RC_CHOP ? IVP_X87_Arithmetic::ROUND_TO_ZERO : IVP_X87_Arithmetic::ROUND_NEAREST;
#endif
    return result;
}
#endif

bool IVP_X87_Control::is_extended_nearest()
{
    const IVP_X87_Control control = current();
    return control.precision == IVP_X87_Arithmetic::PRECISION_64 && control.rounding == IVP_X87_Arithmetic::ROUND_NEAREST;
}

#if IVP_X87_CERTIFICATES >= IVP_X87_CERTIFICATES_COUNT
IVP_X87_Certificate_Count ivp_x87_certificate_counts[256];

IVP_X87_Certificate_Count *ivp_x87_certificate_count(const char *place)
{
    IVP_X87_Certificate_Count *entry = ivp_x87_certificate_counts;
    while (entry->place && strcmp(entry->place, place)) ++entry;
    assert(entry < ivp_x87_certificate_counts + 255);
    entry->place = place;
    return entry;
}

void ivp_x87_certificate_differs(const char *place)
{
    fprintf(stderr, "x87 certificate: %s was decided and differs from the model\n", place);
    fflush(stderr);
    abort();
}
#endif

void IVP_X87_Control::set(const IVP_X87_Control &control)
{
#if IVP_X87_NATIVE_ABI
    // Ordinary expressions in the surrounding engine still execute on the
    // native FPU. Keep their precision and rounding in step with the software.
    unsigned int ignored = 0;
    if (!ivp_x87_control_is_explicit)
        _controlfp_s(&ivp_x87_saved_native_control, 0, 0);
    const unsigned int precision = control.precision == IVP_X87_Arithmetic::PRECISION_24 ? _PC_24 :
        control.precision == IVP_X87_Arithmetic::PRECISION_53 ? _PC_53 : _PC_64;
    const unsigned int rounding = control.rounding == IVP_X87_Arithmetic::ROUND_DOWN ? _RC_DOWN :
        control.rounding == IVP_X87_Arithmetic::ROUND_UP ? _RC_UP :
        control.rounding == IVP_X87_Arithmetic::ROUND_TO_ZERO ? _RC_CHOP : _RC_NEAR;
    _controlfp_s(&ignored, precision | rounding, _MCW_PC | _MCW_RC);
#endif
#if IVP_X87_HARD_LONG_DOUBLE
    // HARD long double arithmetic runs on the FPU: keep it at the selection, so objects find it already set.
    if (!ivp_x87_control_is_explicit)
        ivp_x87_saved_host_control = ivp_x87_host_control();
    ivp_x87_set_host_control(static_cast<unsigned short>((ivp_x87_host_control() & ~0x0f00u)
        | IVP_X87_Arithmetic::control_bits(control.precision, control.rounding)));
#endif
    ivp_x87_control = control;
    ivp_x87_control_is_explicit = true;
}

void IVP_X87_Control::reset()
{
#if IVP_X87_NATIVE_ABI
    if (ivp_x87_control_is_explicit)
    {
        unsigned int ignored = 0;
        _controlfp_s(&ignored, ivp_x87_saved_native_control, _MCW_PC | _MCW_RC);
    }
#endif
#if IVP_X87_HARD_LONG_DOUBLE
    if (ivp_x87_control_is_explicit)
        ivp_x87_set_host_control(ivp_x87_saved_host_control);
#endif
    ivp_x87_control_is_explicit = false;
}

// The transcendental instructions still run on the vendored Bochs model.
static extFloat80_t ivp_x87_softfloat(const IVP_U_Float80 &value)
{
    extFloat80_t result;
    result.signif = value.get_significand();
    result.signExp = value.get_sign_exponent();
    return result;
}

struct IVP_X87_Softfloat
{
    x87_state_t &state;
    softfloat_status_t status;

    explicit IVP_X87_Softfloat(x87_state_t &state_) : state(state_), status()
    {
        status.softfloat_exceptionMasks = softfloat_all_exceptions_mask;
        status.extF80_roundingPrecision = state.ctx.prec == X87_PREC_24 ? 32 : state.ctx.prec == X87_PREC_53 ? 64 : 80;
        status.softfloat_roundingMode = state.ctx.round;
    }
    IVP_U_Float80 result(extFloat80_t value)
    {
        x87_state_raise_exceptions(&state, static_cast<unsigned>(status.softfloat_exceptionFlags));
        return IVP_U_Float80::from_bits(value.signExp, value.signif);
    }
};

IVP_U_Float80 IVP_U_Float80::from_bytes(const unsigned char *bytes)
{
    uint64_t fraction = 0;
    for(unsigned i = 0; i < 8; ++i)
        fraction |= static_cast<uint64_t>(bytes[i]) << (i * 8);
    const uint16_t exponent = static_cast<uint16_t>(bytes[8] | (bytes[9] << 8));
    return from_bits(exponent, fraction);
}

void IVP_U_Float80::to_bytes(unsigned char *bytes) const
{
    const uint64_t significand = get_significand();
    const uint16_t sign_exponent = get_sign_exponent();
    for(unsigned i = 0; i < 8; ++i)
        bytes[i] = static_cast<unsigned char>(significand >> (i * 8));
    bytes[8] = static_cast<unsigned char>(sign_exponent);
    bytes[9] = static_cast<unsigned char>(sign_exponent >> 8);
}

#if !IVP_X87_HARD_LONG_DOUBLE
IVP_X87_Arithmetic::IVP_X87_Arithmetic(Precision precision, Rounding rounding)
    : native_path(false)
{
    x87_state_init(&state, static_cast<x87_prec_t>(precision), static_cast<x87_round_t>(rounding));
    update_native_path();
}
#endif

#if !IVP_X87_HARD_LONG_DOUBLE
IVP_X87_Arithmetic::IVP_X87_Arithmetic(const IVP_X87_Control &control)
    : IVP_X87_Arithmetic(control.precision, control.rounding)
{
}
#endif

#if !IVP_X87_HARD_LONG_DOUBLE
void IVP_X87_Arithmetic::set_precision(Precision precision)
{
    x87_state_set_precision(&state, static_cast<x87_prec_t>(precision));
    update_native_path();
}
#endif

#if !IVP_X87_HARD_LONG_DOUBLE
void IVP_X87_Arithmetic::set_rounding(Rounding rounding)
{
    x87_state_set_rounding(&state, static_cast<x87_round_t>(rounding));
    update_native_path();
}
#endif

#if !IVP_X87_HARD_LONG_DOUBLE
void IVP_X87_Arithmetic::update_native_path()
{
#if (IVP_X87_ARITHMETIC == IVP_X87_HARD || IVP_X87_ARITHMETIC_TRANSCENDENTAL == IVP_X87_HARD)
    // The host evaluates with its own control word: use it only when it agrees.
    unsigned short control;
#if defined(_MSC_VER)
    __asm fnstcw control
#else
    __asm__ __volatile__("fnstcw %0" : "=m"(control));
#endif
    const unsigned precision = state.ctx.prec == X87_PREC_24 ? 0x0000u : state.ctx.prec == X87_PREC_53 ? 0x0200u : 0x0300u;
    native_path = (control & 0x0f00) == (precision | (static_cast<unsigned>(state.ctx.round) << 10));
#endif
}
#endif

#if !IVP_X87_HARD_LONG_DOUBLE
unsigned IVP_X87_Arithmetic::get_exception_flags() const
{
    return x87_state_get_exceptions(&state);
}
#endif

#if !IVP_X87_HARD_LONG_DOUBLE
void IVP_X87_Arithmetic::clear_exception_flags()
{
    x87_state_clear_exceptions(&state);
}
#endif

#if !IVP_X87_HARD_LONG_DOUBLE
IVP_U_Float80 IVP_X87_Arithmetic::load(int32_t value)
{
    return ivp_x87_output(x87_state_load_i32(&state, value));
}
#endif

#if IVP_X87_NATIVE_ABI
// Only transport uses the native ABI; arithmetic remains in the integer
// numerical backend. The byte encoding avoids depending on object padding.
static __declspec(naked) double __cdecl ivp_x87_return_double(const unsigned char *)
{
    __asm {
        mov eax, [esp+4]
        fld tbyte ptr [eax]
        ret
    }
}

static __declspec(naked) float __cdecl ivp_x87_return_float(const unsigned char *)
{
    __asm {
        mov eax, [esp+4]
        fld tbyte ptr [eax]
        ret
    }
}
#endif

#if !IVP_X87_HARD_LONG_DOUBLE
double IVP_X87_Arithmetic::return_double(const IVP_U_Float80 &value)
{
#if IVP_X87_NATIVE_ABI
    unsigned char bytes[10];
    value.to_bytes(bytes);
    return ivp_x87_return_double(bytes);
#else
    return store_double(value);
#endif
}
#endif

#if !IVP_X87_HARD_LONG_DOUBLE
float IVP_X87_Arithmetic::return_float(const IVP_U_Float80 &value)
{
#if IVP_X87_NATIVE_ABI
    unsigned char bytes[10];
    value.to_bytes(bytes);
    return ivp_x87_return_float(bytes);
#else
    return store_float(value);
#endif
}
#endif

#if !IVP_X87_HARD_LONG_DOUBLE
IVP_U_Float80 IVP_X87_Arithmetic::square_root(const IVP_U_Float80 &value)
{
#if IVP_X87_ARITHMETIC == IVP_X87_HARD
    if(native_path) return ivp_x87_native_square_root(value);
#endif
    return ivp_x87_output(x87_state_sqrt(&state, ivp_x87_input(value)));
}
#endif

#if !IVP_X87_HARD_LONG_DOUBLE
IVP_U_Float80 IVP_X87_Arithmetic::absolute(const IVP_U_Float80 &value)
{
    return IVP_U_Float80::from_bits(value.get_sign_exponent() & 0x7fff, value.get_significand());
}
#endif

#if !IVP_X87_HARD_LONG_DOUBLE
IVP_U_Float80 IVP_X87_Arithmetic::negate(const IVP_U_Float80 &value)
{
    return IVP_U_Float80::from_bits(value.get_sign_exponent() ^ 0x8000, value.get_significand());
}
#endif

#if !IVP_X87_HARD_LONG_DOUBLE
IVP_X87_Arithmetic::Relation IVP_X87_Arithmetic::compare(
    const IVP_U_Float80 &first, const IVP_U_Float80 &second, bool quiet)
{
    const x87_float80_t a = ivp_x87_input(first), b = ivp_x87_input(second);
    x87_rel_t relation;
    if(!x87_fast_compare(a, b, &relation)) relation = x87_state_compare(&state, a, b, quiet);
    return static_cast<Relation>(relation);
}
#endif

IVP_U_Float80 IVP_X87_Arithmetic::sine(const IVP_U_Float80 &value, bool *out_of_range)
{
#if IVP_X87_ARITHMETIC_TRANSCENDENTAL == IVP_X87_HARD
    if(native_path)
    {
        if(out_of_range) *out_of_range = (value.get_sign_exponent() & 0x7fff) >= 0x3fff + 63;
        return ivp_x87_native_sine(value);
    }
#endif
    IVP_X87_Softfloat model(software());
    extFloat80_t result = ivp_x87_softfloat(value);
    const int range = fsin(result, model.status);
    if(out_of_range) *out_of_range = range != 0;
    return model.result(result);
}

IVP_U_Float80 IVP_X87_Arithmetic::cosine(const IVP_U_Float80 &value, bool *out_of_range)
{
#if IVP_X87_ARITHMETIC_TRANSCENDENTAL == IVP_X87_HARD
    if(native_path)
    {
        if(out_of_range) *out_of_range = (value.get_sign_exponent() & 0x7fff) >= 0x3fff + 63;
        return ivp_x87_native_cosine(value);
    }
#endif
    IVP_X87_Softfloat model(software());
    extFloat80_t result = ivp_x87_softfloat(value);
    const int range = fcos(result, model.status);
    if(out_of_range) *out_of_range = range != 0;
    return model.result(result);
}

IVP_U_Float80 IVP_X87_Arithmetic::arctangent(const IVP_U_Float80 &y, const IVP_U_Float80 &x)
{
#if IVP_X87_ARITHMETIC_TRANSCENDENTAL == IVP_X87_HARD
    if(native_path) return ivp_x87_native_arctangent(y, x);
#endif
    IVP_X87_Softfloat model(software());
    return model.result(fpatan(ivp_x87_softfloat(x), ivp_x87_softfloat(y), model.status));
}

// The runtime classifies the binary64 copy of its argument and evaluates the
// extended argument itself. +-1 and the default NaN are its stored constants.
enum IVP_X87_Domain { IVP_X87_INSIDE, IVP_X87_PLUS_ONE, IVP_X87_MINUS_ONE, IVP_X87_NAN, IVP_X87_OUTSIDE };

static IVP_X87_Domain ivp_x87_unit_domain(IVP_X87_Arithmetic &fp, const IVP_U_Float80 &value)
{
    const double rounded = fp.store_double(value);
    uint64_t bits;
    memcpy(&bits, &rounded, sizeof(bits));
    const unsigned exponent = static_cast<unsigned>(bits >> 52) & 0x7ff;
    const uint64_t fraction = bits & UINT64_C(0xfffffffffffff);
    if(exponent < 0x3ff) return IVP_X87_INSIDE;
    if(exponent == 0x3ff && fraction == 0) return (bits >> 63) ? IVP_X87_MINUS_ONE : IVP_X87_PLUS_ONE;
    if(exponent == 0x7ff && fraction != 0) return IVP_X87_NAN;
    return IVP_X87_OUTSIDE;
}

static IVP_U_Float80 ivp_x87_unit_root(IVP_X87_Arithmetic &fp, const IVP_U_Float80 &value)
{
    const IVP_U_Float80 one = fp.load(1.0);
    return fp.square_root(fp.multiply(fp.add(one, value), fp.subtract(one, value)));
}

static IVP_U_Float80 ivp_x87_quiet(const IVP_U_Float80 &value)
{
    return IVP_U_Float80::from_bits(value.get_sign_exponent(), value.get_significand() | (UINT64_C(1) << 62));
}

static const uint64_t ivp_x87_pi_significand = UINT64_C(0xc90fdaa22168c235);

// The runtime evaluates with the caller's precision and nearest rounding. Unless
// the caller's control word is the default (53-bit, nearest), its exit hands an
// inexact result to the exception path, which stores and reloads it as
// binary64; the precision flag is sticky, so a running program always takes it.
static IVP_U_Float80 ivp_x87_runtime_result(x87_ctx_t caller, IVP_X87_Arithmetic &runtime,
    const IVP_U_Float80 &result)
{
    if(caller.prec == X87_PREC_53 && caller.round == X87_ROUND_NEAREST)
        return result;
    return runtime.load(runtime.store_double(result));
}

IVP_U_Float80 IVP_X87_Arithmetic::arcsine(const IVP_U_Float80 &value)
{
    const x87_ctx_t control = context();
    IVP_X87_Arithmetic runtime(static_cast<Precision>(control.prec), ROUND_NEAREST);
    IVP_U_Float80 result;
    switch(ivp_x87_unit_domain(runtime, value))
    {
    case IVP_X87_INSIDE: result = runtime.arctangent(value, ivp_x87_unit_root(runtime, value)); break;
    case IVP_X87_PLUS_ONE: result = IVP_U_Float80::from_bits(0x3fff, ivp_x87_pi_significand); break;
    case IVP_X87_MINUS_ONE: result = IVP_U_Float80::from_bits(0xbfff, ivp_x87_pi_significand); break;
    case IVP_X87_NAN: return ivp_x87_quiet(value);
    default: return IVP_U_Float80::from_bits(0xffff, UINT64_C(0xc000000000000000));
    }
    return ivp_x87_runtime_result(control, runtime, result);
}

IVP_U_Float80 IVP_X87_Arithmetic::arccosine(const IVP_U_Float80 &value)
{
    const x87_ctx_t control = context();
    IVP_X87_Arithmetic runtime(static_cast<Precision>(control.prec), ROUND_NEAREST);
    IVP_U_Float80 result;
    switch(ivp_x87_unit_domain(runtime, value))
    {
    case IVP_X87_INSIDE: result = runtime.arctangent(ivp_x87_unit_root(runtime, value), value); break;
    case IVP_X87_PLUS_ONE: return IVP_U_Float80::from_bits(0, 0);
    case IVP_X87_MINUS_ONE: result = IVP_U_Float80::from_bits(0x4000, ivp_x87_pi_significand); break;
    case IVP_X87_NAN: return ivp_x87_quiet(value);
    default: return IVP_U_Float80::from_bits(0xffff, UINT64_C(0xc000000000000000));
    }
    return ivp_x87_runtime_result(control, runtime, result);
}

IVP_U_Float80 IVP_X87_Arithmetic::power2_minus1(const IVP_U_Float80 &value)
{
#if IVP_X87_ARITHMETIC_TRANSCENDENTAL == IVP_X87_HARD
    if(native_path) return ivp_x87_native_power2_minus1(value);
#endif
    IVP_X87_Softfloat model(software());
    return model.result(f2xm1(ivp_x87_softfloat(value), model.status));
}

IVP_U_Float80 IVP_X87_Arithmetic::log2_multiply(const IVP_U_Float80 &x, const IVP_U_Float80 &y)
{
#if IVP_X87_ARITHMETIC_TRANSCENDENTAL == IVP_X87_HARD
    if(native_path) return ivp_x87_native_log2_multiply(x, y);
#endif
    IVP_X87_Softfloat model(software());
    return model.result(fyl2x(ivp_x87_softfloat(x), ivp_x87_softfloat(y), model.status));
}

IVP_U_Float80 IVP_X87_Arithmetic::round_integer(const IVP_U_Float80 &value)
{
#if IVP_X87_ARITHMETIC == IVP_X87_HARD
    if(native_path) return ivp_x87_native_round_integer(value);
#endif
    return ivp_x87_output(x87_state_round_int(&software(), ivp_x87_input(value)));
}

IVP_U_Float80 IVP_X87_Arithmetic::scale(const IVP_U_Float80 &value, const IVP_U_Float80 &exponent)
{
#if IVP_X87_ARITHMETIC == IVP_X87_HARD
    if(native_path) return ivp_x87_native_scale(value, exponent);
#endif
    return ivp_x87_output(x87_state_scale(&software(), ivp_x87_input(value), ivp_x87_input(exponent)));
}

// Constant loads round the internal constants according to RC, independently
// of arithmetic precision, and do not raise the inexact-result flag.
IVP_U_Float80 IVP_X87_Arithmetic::natural_logarithm_of_two() const
{
    return ivp_x87_output(x87_ln2(context()));
}

IVP_U_Float80 IVP_X87_Arithmetic::logarithm2_of_e() const
{
    return ivp_x87_output(x87_log2e(context()));
}

IVP_U_Float80 IVP_X87_Arithmetic::exponential(const IVP_U_Float80 &value)
{
    const IVP_U_Float80 exponent = multiply(value, logarithm2_of_e());
    const IVP_U_Float80 integral = round_integer(exponent);
    return scale(add(power2_minus1(subtract(exponent, integral)), load(1.0)), integral);
}

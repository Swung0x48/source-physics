#ifndef IVP_U_X87_INCLUDED
#define IVP_U_X87_INCLUDED

#include <ivu_fpu.hxx>
#include <ivu_x87_config.hxx>
#include <libx87/x87.h>
#include <assert.h>

// Keep the libx87 load/store in the same frame as its consumer. An
// out-of-line wrapper otherwise materializes the full register in memory.
#if IVP_X87_CERTIFICATES && defined(_MSC_VER) && defined(_M_X64)
#define IVP_X87_ACCESS __forceinline
#else
#define IVP_X87_ACCESS inline
#endif

#pragma pack(push, 8)

class IVP_U_Float80
{
    friend class IVP_X87_Arithmetic;
    x87_float80_t value;

#if defined(_MSC_VER) && !defined(__clang__) && defined(_M_X64)
    // MSVC can reload an entire 16-byte temporary after separate 8-byte
    // and 2-byte stores. Copy the register fields directly instead.
    void set(const x87_float80_t &input)
    {
        value.sig = input.sig;
        value.se = input.se;
    }
    IVP_U_Float80(const x87_float80_t &input) { set(input); }

public:
    IVP_U_Float80() { set(x87_from_bits(0, 0)); }
    IVP_U_Float80(const IVP_U_Float80 &input) { set(input.value); }
    IVP_U_Float80 &operator=(const IVP_U_Float80 &input)
    {
        set(input.value);
        return *this;
    }
#else
    IVP_U_Float80(x87_float80_t input) : value(input) {}

public:
    IVP_U_Float80() : value(x87_from_bits(0, 0)) {}
#endif
    static IVP_U_Float80 from_bits(uint16_t exponent, uint64_t significand)
    {
        return x87_from_bits(exponent, significand);
    }
    static IVP_U_Float80 from_bytes(const unsigned char *bytes) { return x87_from_bytes(bytes); }
    void to_bytes(unsigned char *bytes) const { x87_to_bytes(value, bytes); }
    uint64_t get_significand() const { return value.sig; }
    uint16_t get_sign_exponent() const { return value.se; }
};

struct IVP_X87_Control;

class IVP_X87_Arithmetic
{
    x87_state_t state;
    IVP_X87_Arithmetic(const IVP_X87_Arithmetic &);
    IVP_X87_Arithmetic &operator=(const IVP_X87_Arithmetic &);

public:
    enum Precision { PRECISION_24 = X87_PREC_24, PRECISION_53 = X87_PREC_53, PRECISION_64 = X87_PREC_64 };
    enum Rounding
    {
        ROUND_NEAREST = X87_ROUND_NEAREST, ROUND_DOWN = X87_ROUND_DOWN,
        ROUND_UP = X87_ROUND_UP, ROUND_TO_ZERO = X87_ROUND_TO_ZERO
    };
    enum Relation { LESS = X87_LESS, EQUAL = X87_EQUAL, GREATER = X87_GREATER, UNORDERED = X87_UNORDERED };
    enum Exception
    {
        EXCEPTION_INVALID_OPERATION = X87_EXC_INVALID,
        EXCEPTION_DENORMAL_INPUT = X87_EXC_DENORMAL,
        EXCEPTION_DIVISION_BY_ZERO = X87_EXC_DIVBYZERO,
        EXCEPTION_OVERFLOW = X87_EXC_OVERFLOW,
        EXCEPTION_UNDERFLOW = X87_EXC_UNDERFLOW,
        EXCEPTION_INEXACT_RESULT = X87_EXC_INEXACT
    };

    explicit IVP_X87_Arithmetic(Precision precision = PRECISION_64, Rounding rounding = ROUND_NEAREST)
    {
        x87_state_init_native(&state, static_cast<x87_prec_t>(precision), static_cast<x87_round_t>(rounding),
            IVP_X87_ARITHMETIC == IVP_X87_HARD, IVP_X87_ARITHMETIC_TRANSCENDENTAL == IVP_X87_HARD);
    }
    explicit IVP_X87_Arithmetic(const IVP_X87_Control &control);

    void set_precision(Precision p) { x87_state_set_precision(&state, static_cast<x87_prec_t>(p)); }
    void set_rounding(Rounding r) { x87_state_set_rounding(&state, static_cast<x87_round_t>(r)); }
    unsigned get_exception_flags() const { return x87_state_get_exceptions(&state); }
    void clear_exception_flags() { x87_state_clear_exceptions(&state); }
    void raise_exception_flags(unsigned flags) { x87_state_raise_exceptions(&state, flags); }

    IVP_X87_ACCESS IVP_U_Float80 load(float v) { return x87_state_load_f32(&state, v); }
    IVP_X87_ACCESS IVP_U_Float80 load(double v) { return x87_state_load_f64(&state, v); }
    IVP_X87_ACCESS IVP_U_Float80 load(int32_t v) { return x87_state_load_i32(&state, v); }
    IVP_X87_ACCESS float store_float(const IVP_U_Float80 &v) { return x87_state_store_f32(&state, v.value); }
    IVP_X87_ACCESS double store_double(const IVP_U_Float80 &v) { return x87_state_store_f64(&state, v.value); }
    IVP_X87_ACCESS float return_float(const IVP_U_Float80 &v) { return x87_state_return_f32(&state, v.value); }
    IVP_X87_ACCESS double return_double(const IVP_U_Float80 &v) { return x87_state_return_f64(&state, v.value); }

    IVP_U_Float80 add(const IVP_U_Float80 &a, const IVP_U_Float80 &b)
    {
        return x87_state_add(&state, a.value, b.value);
    }
    IVP_U_Float80 subtract(const IVP_U_Float80 &a, const IVP_U_Float80 &b)
    {
        return x87_state_sub(&state, a.value, b.value);
    }
    IVP_U_Float80 multiply(const IVP_U_Float80 &a, const IVP_U_Float80 &b)
    {
        return x87_state_mul(&state, a.value, b.value);
    }
    IVP_U_Float80 multiply_float(float a, float b)
    {
        return x87_state_mul_f32(&state, a, b);
    }
    IVP_U_Float80 square(const IVP_U_Float80 &v)
    {
        return x87_state_mul(&state, v.value, v.value);
    }
    IVP_U_Float80 twice(const IVP_U_Float80 &v)
    {
        if (!state.native_arithmetic && state.ctx.fast_64rn &&
            x87_fast_is_normal(v.value) && (v.value.se & 0x7fffu) < 0x7ffeu)
            return x87_from_bits((uint16_t)(v.value.se + 1u), v.value.sig);
        return add(v, v);
    }
    IVP_U_Float80 divide(const IVP_U_Float80 &a, const IVP_U_Float80 &b)
    {
        return x87_state_div(&state, a.value, b.value);
    }
    IVP_U_Float80 square_root(const IVP_U_Float80 &v) { return x87_state_sqrt(&state, v.value); }
    IVP_U_Float80 absolute(const IVP_U_Float80 &v) { return x87_abs(v.value); }
    IVP_U_Float80 negate(const IVP_U_Float80 &v) { return x87_neg(v.value); }
    Relation compare(const IVP_U_Float80 &a, const IVP_U_Float80 &b, bool quiet = false)
    {
        return static_cast<Relation>(x87_state_compare(&state, a.value, b.value, quiet));
    }

    IVP_U_Float80 sine(const IVP_U_Float80 &v, bool *out_of_range = 0)
    {
        return x87_state_sin(&state, v.value, out_of_range);
    }
    IVP_U_Float80 cosine(const IVP_U_Float80 &v, bool *out_of_range = 0)
    {
        return x87_state_cos(&state, v.value, out_of_range);
    }
    IVP_U_Float80 tangent(const IVP_U_Float80 &v, bool *out_of_range = 0)
    {
        return x87_state_tan(&state, v.value, out_of_range);
    }
    IVP_U_Float80 arctangent(const IVP_U_Float80 &y, const IVP_U_Float80 &x)
    {
        return x87_state_atan2(&state, y.value, x.value);
    }
    IVP_U_Float80 arcsine(const IVP_U_Float80 &v) { return x87_state_asin(&state, v.value); }
    IVP_U_Float80 arccosine(const IVP_U_Float80 &v) { return x87_state_acos(&state, v.value); }
    IVP_U_Float80 power2_minus1(const IVP_U_Float80 &v) { return x87_state_f2xm1(&state, v.value); }
    IVP_U_Float80 log2_multiply(const IVP_U_Float80 &x, const IVP_U_Float80 &y)
    {
        return x87_state_fyl2x(&state, x.value, y.value);
    }
    IVP_U_Float80 round_integer(const IVP_U_Float80 &v) { return x87_state_round_int(&state, v.value); }
    IVP_U_Float80 round_integer(const IVP_U_Float80 &v, Rounding mode)
    {
        const Rounding saved = static_cast<Rounding>(state.ctx.round);
        set_rounding(mode);
        const IVP_U_Float80 result = round_integer(v);
        set_rounding(saved);
        return result;
    }
    IVP_U_Float80 scale(const IVP_U_Float80 &v, const IVP_U_Float80 &exponent)
    {
        return x87_state_scale(&state, v.value, exponent.value);
    }
    IVP_U_Float80 natural_logarithm_of_two() const { return x87_state_ln2(&state); }
    IVP_U_Float80 logarithm2_of_e() const { return x87_state_log2e(&state); }
    IVP_U_Float80 exponential(const IVP_U_Float80 &v) { return x87_state_exp(&state, v.value); }
};

// Expression operands borrow one arithmetic environment. Keep only the
// register value across calls and round explicitly at the write-back site.
class IVP_X87_Value
{
    IVP_X87_Arithmetic &fp;

public:
    IVP_U_Float80 value;

    template <class T>
    IVP_X87_Value(IVP_X87_Arithmetic &arithmetic, T input)
        : fp(arithmetic), value(fp.load(input)) {}
    IVP_X87_Value(IVP_X87_Arithmetic &arithmetic, const IVP_U_Float80 &input)
        : fp(arithmetic), value(input) {}

    // Assignment updates the register without rebinding its environment.
    IVP_X87_Value &operator=(const IVP_X87_Value &rhs)
    {
        assert(&fp == &rhs.fp);
        value = rhs.value;
        return *this;
    }
    bool operator<(const IVP_X87_Value &rhs) const
    {
        assert(&fp == &rhs.fp);
        return fp.compare(value, rhs.value) == IVP_X87_Arithmetic::LESS;
    }
    bool operator>(const IVP_X87_Value &rhs) const
    {
        assert(&fp == &rhs.fp);
        return fp.compare(value, rhs.value) == IVP_X87_Arithmetic::GREATER;
    }
    bool operator>=(const IVP_X87_Value &rhs) const
    {
        assert(&fp == &rhs.fp);
        const IVP_X87_Arithmetic::Relation r = fp.compare(value, rhs.value);
        return r == IVP_X87_Arithmetic::GREATER || r == IVP_X87_Arithmetic::EQUAL;
    }
    IVP_X87_Value operator+(const IVP_X87_Value &rhs) const
    {
        assert(&fp == &rhs.fp);
        return IVP_X87_Value(fp, fp.add(value, rhs.value));
    }
    IVP_X87_Value operator-() const { return IVP_X87_Value(fp, fp.negate(value)); }
    IVP_X87_Value operator-(const IVP_X87_Value &rhs) const
    {
        assert(&fp == &rhs.fp);
        return IVP_X87_Value(fp, fp.subtract(value, rhs.value));
    }
    IVP_X87_Value operator*(const IVP_X87_Value &rhs) const
    {
        assert(&fp == &rhs.fp);
        return IVP_X87_Value(fp, fp.multiply(value, rhs.value));
    }
    IVP_X87_Value operator/(const IVP_X87_Value &rhs) const
    {
        assert(&fp == &rhs.fp);
        return IVP_X87_Value(fp, fp.divide(value, rhs.value));
    }
};

// Precision and rounding belong to the executing thread, as in an x87 control
// word. An explicit setting also works on processors without a native x87 FPU.
struct IVP_X87_Control
{
    IVP_X87_Arithmetic::Precision precision;
    IVP_X87_Arithmetic::Rounding rounding;

    static IVP_X87_Control current();
    static bool has_lanes();
    // A scope entered with set() needs to know whether to restore its
    // caller with another set() or with reset(), even for equal words.
    static bool is_explicit();
    static void set(const IVP_X87_Control &control);
    static void reset();
};

#pragma pack(pop)
#undef IVP_X87_ACCESS

#endif

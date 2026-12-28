#ifndef IVP_U_X87_INCLUDED
#define IVP_U_X87_INCLUDED

#include <stdint.h>
#include <string.h>
#include <ivu_x87_config.hxx>

class IVP_X87_Arithmetic;
struct IVP_X87_Control;

#if IVP_X87_HARD_LONG_DOUBLE
// An extended value in the host's x87 format (ivu_x87_config.hxx): the register itself, so HARD arithmetic
// compiles to plain x87 instructions. The bit accessors read the same 80 bits as the portable form.
class IVP_U_Float80
{
    long double value;

public:
    IVP_U_Float80() : value(0) {}
    static IVP_U_Float80 from_native(long double native)
    {
        IVP_U_Float80 result;
        result.value = native;
        return result;
    }
    long double native() const { return value; }
    static IVP_U_Float80 from_bits(uint16_t exponent, uint64_t fraction)
    {
        unsigned char bytes[sizeof(long double)] = {};
        memcpy(bytes, &fraction, 8);
        memcpy(bytes + 8, &exponent, 2);
        IVP_U_Float80 result;
        memcpy(&result.value, bytes, sizeof bytes);
        return result;
    }
    static IVP_U_Float80 from_bytes(const unsigned char *bytes);
    void to_bytes(unsigned char *bytes) const;
    uint64_t get_significand() const
    {
        uint64_t fraction;
        memcpy(&fraction, &value, 8);
        return fraction;
    }
    uint16_t get_sign_exponent() const
    {
        uint16_t exponent;
        memcpy(&exponent, reinterpret_cast<const unsigned char *>(&value) + 8, 2);
        return exponent;
    }
};
#else
// An extended value has no dependency on the host floating-point ABI.
class IVP_U_Float80
{
    uint64_t significand;
    uint16_t sign_exponent;

public:
    IVP_U_Float80() : significand(0), sign_exponent(0) {}
#if defined(_MSC_VER) && !defined(__clang__)
    // Member by member, with MSVC only: it otherwise copies 16 bytes that were just written in two pieces (14.38 and 14.44 on every
    // arithmetic result, 14.51 in some callers), which the processor cannot forward.  Not for GCC and Clang on x86-64: they keep the
    // value in two registers, and a copy constructor of its own would send every result through memory.
    IVP_U_Float80(const IVP_U_Float80 &other) : significand(other.significand), sign_exponent(other.sign_exponent) {}
    IVP_U_Float80 &operator=(const IVP_U_Float80 &other)
    {
        significand = other.significand;
        sign_exponent = other.sign_exponent;
        return *this;
    }
#endif
    static IVP_U_Float80 from_bits(uint16_t exponent, uint64_t fraction)
    {
        IVP_U_Float80 result;
        result.sign_exponent = exponent;
        result.significand = fraction;
        return result;
    }
    static IVP_U_Float80 from_bytes(const unsigned char *bytes);
    void to_bytes(unsigned char *bytes) const;
    uint64_t get_significand() const { return significand; }
    uint16_t get_sign_exponent() const { return sign_exponent; }
};
#endif

#include <libx87/x87.h>

// libx87 computes; these are the names and the class the engine's code uses.
#if defined(_MSC_VER)
#define IVP_X87_FORCEINLINE __forceinline
#define IVP_X87_NOINLINE __declspec(noinline)
#elif defined(__GNUC__)
#define IVP_X87_FORCEINLINE inline __attribute__((always_inline))
#define IVP_X87_NOINLINE __attribute__((noinline))
#else
#define IVP_X87_FORCEINLINE inline
#define IVP_X87_NOINLINE
#endif

IVP_X87_FORCEINLINE x87_float80_t ivp_x87_input(const IVP_U_Float80 &value)
{
    return x87_from_bits(value.get_sign_exponent(), value.get_significand());
}
IVP_X87_FORCEINLINE IVP_U_Float80 ivp_x87_output(x87_float80_t value)
{
    return IVP_U_Float80::from_bits(value.se, value.sig);
}
#if (IVP_X87_ARITHMETIC == IVP_X87_HARD || IVP_X87_ARITHMETIC_TRANSCENDENTAL == IVP_X87_HARD)
#include <ivu_x87_native.hxx>
#endif

#if IVP_X87_HARD_LONG_DOUBLE
// HARD arithmetic with an x87 long double (ivu_x87_config.hxx): the executing FPU computes, inline. Constructing
// an object makes the FPU's precision and rounding the object's (IVP_X87_Control::set keeps them so already, so
// normally nothing changes); the destructor restores the word it found. Results equal the SOFT selection's bit
// for bit. Only the transcendental operations use the software model (their last bit differs between
// processor vendors).
inline unsigned short ivp_x87_host_control()
{
    unsigned short control;
    __asm__ __volatile__("fnstcw %0" : "=m"(control));
    return control;
}

inline void ivp_x87_set_host_control(unsigned short control)
{
    __asm__ __volatile__("fldcw %0" : : "m"(control) : "memory");
}

class IVP_X87_Arithmetic
{
    x87_state_t state; // of the software operations (software())
    bool native_path;  // for the out-of-line members shared with the other selections
    unsigned short host_control;   // the FPU's word when this object was made
    unsigned short object_control; // host_control with this object's precision and rounding

    IVP_X87_Arithmetic(const IVP_X87_Arithmetic &);
    IVP_X87_Arithmetic &operator=(const IVP_X87_Arithmetic &);
    x87_ctx_t context() const { return x87_ctx_from_cw(object_control); }
    x87_state_t &software()
    {
        const x87_ctx_t control = context();
        x87_state_init(&state, static_cast<x87_prec_t>(control.prec), static_cast<x87_round_t>(control.round));
        return state;
    }
    void enter(unsigned bits)
    {
        native_path = true;
        host_control = ivp_x87_host_control();
        object_control = static_cast<unsigned short>((host_control & ~0x0f00u) | bits);
        if(object_control != host_control) ivp_x87_set_host_control(object_control);
    }
    void change(unsigned mask, unsigned bits)
    {
        object_control = static_cast<unsigned short>((object_control & ~mask) | bits);
        ivp_x87_set_host_control(object_control);
    }

public:
    enum Precision { PRECISION_24 = 24, PRECISION_53 = 53, PRECISION_64 = 64 };
    enum Rounding { ROUND_NEAREST = 0, ROUND_DOWN = 1, ROUND_UP = 2, ROUND_TO_ZERO = 3 };
    enum Relation { LESS = -1, EQUAL = 0, GREATER = 1, UNORDERED = 2 };
    enum Exception
    {
        EXCEPTION_INVALID_OPERATION = 0x01,
        EXCEPTION_DENORMAL_INPUT = 0x02,
        EXCEPTION_DIVISION_BY_ZERO = 0x04,
        EXCEPTION_OVERFLOW = 0x08,
        EXCEPTION_UNDERFLOW = 0x10,
        EXCEPTION_INEXACT_RESULT = 0x20
    };

    static unsigned control_bits(Precision precision, Rounding rounding)
    {
        return (precision == PRECISION_24 ? 0x0000u : precision == PRECISION_53 ? 0x0200u : 0x0300u)
            | (static_cast<unsigned>(rounding) << 10);
    }

    explicit IVP_X87_Arithmetic(Precision precision = PRECISION_64, Rounding rounding = ROUND_NEAREST)
    {
        enter(control_bits(precision, rounding));
    }
    explicit IVP_X87_Arithmetic(const IVP_X87_Control &control);
    ~IVP_X87_Arithmetic()
    {
        if(object_control != host_control) ivp_x87_set_host_control(host_control);
    }
    void set_precision(Precision precision) { change(0x0300, control_bits(precision, ROUND_NEAREST) & 0x0300); }
    void set_rounding(Rounding rounding) { change(0x0c00, static_cast<unsigned>(rounding) << 10); }
    // the executing FPU's flags (they are the thread's, not the object's)
    unsigned get_exception_flags() const
    {
        unsigned short status;
        __asm__ __volatile__("fnstsw %0" : "=m"(status));
        return status & 0x3f;
    }
    void clear_exception_flags() { __asm__ __volatile__("fnclex"); }

    IVP_U_Float80 load(float value) { return IVP_U_Float80::from_native(value); }
    IVP_U_Float80 load(double value) { return IVP_U_Float80::from_native(value); }
    IVP_U_Float80 load(int32_t value) { return IVP_U_Float80::from_native(value); }
    float store_float(const IVP_U_Float80 &value) { return ivp_x87_native_store_float(value); }
    double store_double(const IVP_U_Float80 &value) { return ivp_x87_native_store_double(value); }
    float return_float(const IVP_U_Float80 &value) { return store_float(value); }
    double return_double(const IVP_U_Float80 &value) { return store_double(value); }
    IVP_U_Float80 round_double(const IVP_U_Float80 &value) { return load(store_double(value)); }
    IVP_U_Float80 round_float(const IVP_U_Float80 &value) { return load(store_float(value)); }

    IVP_U_Float80 add(const IVP_U_Float80 &first, const IVP_U_Float80 &second)
    {
        return IVP_U_Float80::from_native(first.native() + second.native());
    }
    IVP_U_Float80 subtract(const IVP_U_Float80 &first, const IVP_U_Float80 &second)
    {
        return IVP_U_Float80::from_native(first.native() - second.native());
    }
    IVP_U_Float80 multiply(const IVP_U_Float80 &first, const IVP_U_Float80 &second)
    {
        return IVP_U_Float80::from_native(first.native() * second.native());
    }
    IVP_U_Float80 divide(const IVP_U_Float80 &first, const IVP_U_Float80 &second)
    {
        return IVP_U_Float80::from_native(first.native() / second.native());
    }
    IVP_U_Float80 square_root(const IVP_U_Float80 &value) { return ivp_x87_native_square_root(value); }
    IVP_U_Float80 absolute(const IVP_U_Float80 &value)
    {
        long double operand = value.native();
        __asm__("fabs" : "+t"(operand));
        return IVP_U_Float80::from_native(operand);
    }
    IVP_U_Float80 negate(const IVP_U_Float80 &value)
    {
        long double operand = value.native();
        __asm__("fchs" : "+t"(operand));
        return IVP_U_Float80::from_native(operand);
    }
    Relation compare(const IVP_U_Float80 &first, const IVP_U_Float80 &second, bool quiet = false)
    {
        (void)quiet;
        const long double a = first.native(), b = second.native();
        return a < b ? LESS : a > b ? GREATER : a == b ? EQUAL : UNORDERED;
    }

    IVP_U_Float80 sine(const IVP_U_Float80 &value, bool *out_of_range = 0);
    IVP_U_Float80 cosine(const IVP_U_Float80 &value, bool *out_of_range = 0);
    IVP_U_Float80 arctangent(const IVP_U_Float80 &y, const IVP_U_Float80 &x);
    IVP_U_Float80 arcsine(const IVP_U_Float80 &value);
    IVP_U_Float80 arccosine(const IVP_U_Float80 &value);
    IVP_U_Float80 power2_minus1(const IVP_U_Float80 &value);
    IVP_U_Float80 log2_multiply(const IVP_U_Float80 &x, const IVP_U_Float80 &y);
    IVP_U_Float80 round_integer(const IVP_U_Float80 &value);
    IVP_U_Float80 scale(const IVP_U_Float80 &value, const IVP_U_Float80 &exponent);
    IVP_U_Float80 natural_logarithm_of_two() const;
    IVP_U_Float80 logarithm2_of_e() const;
    IVP_U_Float80 exponential(const IVP_U_Float80 &value);
};
#else
// SOFT: how an operation reaches the caller (measured 2026-11-08 on the L12 / L8
// server journals). With MSVC each operation is one out-of-line function with
// its fast path inside, a single call per operation (x64 physics -21 to -26 %,
// x86 -10 to -13 %); inlined into every caller it is slower there. With GCC
// (arm64) the operations inlined into the callers are faster (-10 % against
// -6 %). IVP_X87_INLINE_OPERATIONS overrides the choice. HARD keeps the
// operations inline (the host path is one instruction) and its fallback to the
// fast path in one out-of-line function per operation.
#ifndef IVP_X87_INLINE_OPERATIONS
#if defined(_MSC_VER) && !defined(__clang__)
#define IVP_X87_INLINE_OPERATIONS 0
#else
#define IVP_X87_INLINE_OPERATIONS 1
#endif
#endif
#if IVP_X87_ARITHMETIC == IVP_X87_SOFT && !IVP_X87_INLINE_OPERATIONS
#define IVP_X87_OPERATION IVP_X87_NOINLINE
#else
#define IVP_X87_OPERATION
#endif
#if IVP_X87_ARITHMETIC == IVP_X87_HARD
#define IVP_X87_SOFT_PATH IVP_X87_NOINLINE
#else
#define IVP_X87_SOFT_PATH IVP_X87_FORCEINLINE
#endif

// Each numerical kernel has explicit precision, rounding and exception status: libx87's x87_state_t.
// Its storage is fixed; constructing or operating on it never allocates.
class IVP_X87_Arithmetic
{
    // The precision, the rounding and the exception flags so far.
    x87_state_t state;
    // HARD selections: 64-bit precision, nearest rounding, while the executing FPU also uses 64-bit
    // precision and nearest rounding. Those operations then run on the host
    // x87 and raise its exceptions, not the object's.
    bool native_path;

    IVP_X87_Arithmetic(const IVP_X87_Arithmetic &);
    IVP_X87_Arithmetic &operator=(const IVP_X87_Arithmetic &);
    void update_native_path();
    x87_ctx_t context() const { return state.ctx; }
    x87_state_t &software() { return state; }


public:
    enum Precision { PRECISION_24 = 24, PRECISION_53 = 53, PRECISION_64 = 64 };
    enum Rounding { ROUND_NEAREST = 0, ROUND_DOWN = 1, ROUND_UP = 2, ROUND_TO_ZERO = 3 };
    enum Relation { LESS = -1, EQUAL = 0, GREATER = 1, UNORDERED = 2 };
    enum Exception
    {
        EXCEPTION_INVALID_OPERATION = 0x01,
        EXCEPTION_DENORMAL_INPUT = 0x02,
        EXCEPTION_DIVISION_BY_ZERO = 0x04,
        EXCEPTION_OVERFLOW = 0x08,
        EXCEPTION_UNDERFLOW = 0x10,
        EXCEPTION_INEXACT_RESULT = 0x20
    };

    explicit IVP_X87_Arithmetic(Precision precision = PRECISION_64,
        Rounding rounding = ROUND_NEAREST);
    explicit IVP_X87_Arithmetic(const IVP_X87_Control &control);
    void set_precision(Precision precision);
    void set_rounding(Rounding rounding);
    unsigned get_exception_flags() const;
    void clear_exception_flags();

private:
    // The software operation, inline up to libx87's general case (SOFT: the operation's whole body).
    IVP_X87_SOFT_PATH IVP_U_Float80 load_float_soft(float value)
    {
        return ivp_x87_output(x87_state_load_f32(&state, value));
    }
    IVP_X87_SOFT_PATH IVP_U_Float80 load_double_soft(double value)
    {
        return ivp_x87_output(x87_state_load_f64(&state, value));
    }
    IVP_X87_SOFT_PATH float store_float_soft(const IVP_U_Float80 &value)
    {
        return x87_state_store_f32(&state, ivp_x87_input(value));
    }
    IVP_X87_SOFT_PATH double store_double_soft(const IVP_U_Float80 &value)
    {
        return x87_state_store_f64(&state, ivp_x87_input(value));
    }
    IVP_X87_SOFT_PATH IVP_U_Float80 round_double_soft(const IVP_U_Float80 &value)
    {
        return ivp_x87_output(x87_state_load_f64(&state, x87_state_store_f64(&state, ivp_x87_input(value))));
    }
    IVP_X87_SOFT_PATH IVP_U_Float80 round_float_soft(const IVP_U_Float80 &value)
    {
        return ivp_x87_output(x87_state_load_f32(&state, x87_state_store_f32(&state, ivp_x87_input(value))));
    }
    IVP_X87_SOFT_PATH IVP_U_Float80 add_soft(const IVP_U_Float80 &first, const IVP_U_Float80 &second)
    {
        return ivp_x87_output(x87_state_add(&state, ivp_x87_input(first), ivp_x87_input(second)));
    }
    IVP_X87_SOFT_PATH IVP_U_Float80 subtract_soft(const IVP_U_Float80 &first, const IVP_U_Float80 &second)
    {
        return ivp_x87_output(x87_state_sub(&state, ivp_x87_input(first), ivp_x87_input(second)));
    }
    IVP_X87_SOFT_PATH IVP_U_Float80 multiply_soft(const IVP_U_Float80 &first, const IVP_U_Float80 &second)
    {
        return ivp_x87_output(x87_state_mul(&state, ivp_x87_input(first), ivp_x87_input(second)));
    }
    IVP_X87_SOFT_PATH IVP_U_Float80 divide_soft(const IVP_U_Float80 &first, const IVP_U_Float80 &second)
    {
        return ivp_x87_output(x87_state_div(&state, ivp_x87_input(first), ivp_x87_input(second)));
    }

public:
    IVP_X87_OPERATION IVP_U_Float80 load(float value)
    {
#if IVP_X87_ARITHMETIC == IVP_X87_HARD
        if(native_path) return ivp_x87_native_load_float(value);
#endif
        return load_float_soft(value);
    }
    IVP_X87_OPERATION IVP_U_Float80 load(double value)
    {
#if IVP_X87_ARITHMETIC == IVP_X87_HARD
        if(native_path) return ivp_x87_native_load_double(value);
#endif
        return load_double_soft(value);
    }
    IVP_U_Float80 load(int32_t value);
    IVP_X87_OPERATION float store_float(const IVP_U_Float80 &value)
    {
#if IVP_X87_ARITHMETIC == IVP_X87_HARD
        if(native_path) return ivp_x87_native_store_float(value);
#endif
        return store_float_soft(value);
    }
    IVP_X87_OPERATION double store_double(const IVP_U_Float80 &value)
    {
#if IVP_X87_ARITHMETIC == IVP_X87_HARD
        if(native_path) return ivp_x87_native_store_double(value);
#endif
        return store_double_soft(value);
    }
    // load(store_double(value)) and load(store_float(value)): the original's
    // spill of an extended value to a double or float and back, in one call.
    IVP_X87_OPERATION IVP_U_Float80 round_double(const IVP_U_Float80 &value)
    {
#if IVP_X87_ARITHMETIC == IVP_X87_HARD
        if(native_path) return ivp_x87_native_load_double(ivp_x87_native_store_double(value));
#endif
        return round_double_soft(value);
    }
    IVP_X87_OPERATION IVP_U_Float80 round_float(const IVP_U_Float80 &value)
    {
#if IVP_X87_ARITHMETIC == IVP_X87_HARD
        if(native_path) return ivp_x87_native_load_float(ivp_x87_native_store_float(value));
#endif
        return round_float_soft(value);
    }
    // Scalar API returns use the host ABI. On a native x87 ABI this retains
    // the extended result; internal portable call chains use IVP_U_Float80.
    float return_float(const IVP_U_Float80 &value);
    double return_double(const IVP_U_Float80 &value);

    IVP_X87_OPERATION IVP_U_Float80 add(const IVP_U_Float80 &first, const IVP_U_Float80 &second)
    {
#if IVP_X87_ARITHMETIC == IVP_X87_HARD
        if(native_path) return ivp_x87_native_add(first, second);
#endif
        return add_soft(first, second);
    }
    IVP_X87_OPERATION IVP_U_Float80 subtract(const IVP_U_Float80 &first, const IVP_U_Float80 &second)
    {
#if IVP_X87_ARITHMETIC == IVP_X87_HARD
        if(native_path) return ivp_x87_native_subtract(first, second);
#endif
        return subtract_soft(first, second);
    }
    IVP_X87_OPERATION IVP_U_Float80 multiply(const IVP_U_Float80 &first, const IVP_U_Float80 &second)
    {
#if IVP_X87_ARITHMETIC == IVP_X87_HARD
        if(native_path) return ivp_x87_native_multiply(first, second);
#endif
        return multiply_soft(first, second);
    }
    IVP_X87_OPERATION IVP_U_Float80 divide(const IVP_U_Float80 &first, const IVP_U_Float80 &second)
    {
#if IVP_X87_ARITHMETIC == IVP_X87_HARD
        if(native_path) return ivp_x87_native_divide(first, second);
#endif
        return divide_soft(first, second);
    }
    IVP_U_Float80 square_root(const IVP_U_Float80 &value);
    IVP_U_Float80 absolute(const IVP_U_Float80 &value);
    IVP_U_Float80 negate(const IVP_U_Float80 &value);
    Relation compare(const IVP_U_Float80 &first, const IVP_U_Float80 &second,
        bool quiet = false);

    IVP_U_Float80 sine(const IVP_U_Float80 &value, bool *out_of_range = 0);
    IVP_U_Float80 cosine(const IVP_U_Float80 &value, bool *out_of_range = 0);
    IVP_U_Float80 arctangent(const IVP_U_Float80 &y, const IVP_U_Float80 &x);
    // The C runtime's x87 asin and acos: for |x| < 1, an arctangent of x and
    // the square root of (1 + x)(1 - x) at the current precision with nearest
    // rounding; stored constants for x = +-1; the default NaN outside the
    // domain. Unless the control is 53-bit nearest, the runtime returns the
    // result rounded to binary64.
    IVP_U_Float80 arcsine(const IVP_U_Float80 &value);
    IVP_U_Float80 arccosine(const IVP_U_Float80 &value);
    IVP_U_Float80 power2_minus1(const IVP_U_Float80 &value);
    IVP_U_Float80 log2_multiply(const IVP_U_Float80 &x, const IVP_U_Float80 &y);
    IVP_U_Float80 round_integer(const IVP_U_Float80 &value);
    IVP_U_Float80 scale(const IVP_U_Float80 &value, const IVP_U_Float80 &exponent);
    IVP_U_Float80 natural_logarithm_of_two() const;
    IVP_U_Float80 logarithm2_of_e() const;
    IVP_U_Float80 exponential(const IVP_U_Float80 &value);
};
#endif

// Precision and rounding belong to the executing thread, as in an x87 control
// word. An explicit setting also works on processors without a native x87 FPU.
struct IVP_X87_Control
{
    IVP_X87_Arithmetic::Precision precision;
    IVP_X87_Arithmetic::Rounding rounding;

    static IVP_X87_Control current();
    static bool is_explicit(); // false means a host must leave with reset(), even at 64 bits
    static bool is_extended_nearest(); // current() is 64-bit precision, nearest rounding
    static void set(const IVP_X87_Control &control);
    static void reset();
};


#if IVP_X87_HARD_LONG_DOUBLE
// The thread's selection, read inline (ivu_x87.cxx defines the variables).
extern thread_local bool ivp_x87_control_is_explicit;
extern thread_local IVP_X87_Control ivp_x87_control;

inline IVP_X87_Control IVP_X87_Control::current()
{
    if(ivp_x87_control_is_explicit) return ivp_x87_control;
    IVP_X87_Control result = {IVP_X87_Arithmetic::PRECISION_64, IVP_X87_Arithmetic::ROUND_NEAREST};
    return result;
}

inline IVP_X87_Arithmetic::IVP_X87_Arithmetic(const IVP_X87_Control &control)
{
    enter(control_bits(control.precision, control.rounding));
}
#endif

#endif

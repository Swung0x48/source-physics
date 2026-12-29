#ifndef IVP_U_X87_CERTIFIED_INCLUDED
#define IVP_U_X87_CERTIFIED_INCLUDED

#include <ivu_x87.hxx>

#ifndef IVP_X87_CERTIFICATES
#define IVP_X87_CERTIFICATES 0
#endif

#if IVP_X87_CERTIFICATES
#if IVP_X87_ARITHMETIC != IVP_X87_SOFT || UINTPTR_MAX <= UINT32_MAX
#error "Certificates require 64-bit software x87 arithmetic"
#endif
#if defined(__FAST_MATH__) || defined(_M_FP_FAST)
#error "Certificates require strict operation order and no contraction"
#endif

// Some Windows headers define near as a memory-model keyword. Keep it
// out of libx87's local variable names and restore the caller's macro.
#ifdef near
#pragma push_macro("near")
#undef near
#define IVP_RESTORE_NEAR 1
#endif
#include <libx87/cert.h>
#if defined(_M_X64) && defined(_MSC_VER) && !defined(__clang__)
#include <immintrin.h>
#define IVP_X87_FUSED_STORES 1
#endif
#ifdef IVP_RESTORE_NEAR
#pragma pop_macro("near")
#undef IVP_RESTORE_NEAR
#endif

// Only for private expressions with no observable exception state. A caller
// must stage every result and replay the entire expression with IVP_Eval on
// any refusal. Never apply to a borrowed arithmetic environment.
inline bool ivp_x87_can_certify(const IVP_X87_Control &control)
{
    if (control.precision != IVP_X87_Arithmetic::PRECISION_64 ||
        control.rounding != IVP_X87_Arithmetic::ROUND_NEAREST) return false;
#if defined(__x86_64__) || defined(_M_X64)
    // Round to nearest, masked exceptions, gradual underflow, no DAZ.
    return (_mm_getcsr() & 0xffc0u) == 0x1f80u;
#elif defined(__aarch64__) && (defined(__GNUC__) || defined(__clang__))
    uint64_t fpcr;
    __asm__ __volatile__("mrs %0, fpcr" : "=r"(fpcr));
    return !(fpcr & 0x01c09f03u);
#else
    return false;
#endif
}

// A difference with a gap below 40 bits needs at most 24 + 39 + 1
// significant bits. Above 55, even a second rounding cannot reach the
// nearest double midpoint. Conservatively group subnormals with zeros.
inline bool ivp_direct_float_difference(const float &left, const float &right)
{
    uint32_t a, b;
    memcpy(&a, &left, sizeof(a));
    memcpy(&b, &right, sizeof(b));
    const int x = int(a >> 23) & 255, y = int(b >> 23) & 255;
    const unsigned gap = unsigned(x < y ? y - x : x - y);
    return (x != 255) & (y != 255) & (gap - 40u > 15u);
}

// Keep intermediate triples in registers across the elementary operations.
// In particular, MSVC otherwise passes each product through a return buffer.
#if defined(_MSC_VER)
#define IVP_CERT_INLINE __forceinline
#elif defined(__GNUC__) && defined(__OPTIMIZE__)
#define IVP_CERT_INLINE inline __attribute__((always_inline))
#else
#define IVP_CERT_INLINE inline
#endif

#pragma pack(push, 8)
// The model's value is within `error` * (1 + 2^-20) of hi + lo, and |lo| is at most 2^14 * error (so the roundings of lo
// itself, 2^-53 of it, stay inside the factor): error 0 means the value is hi.
struct IVP_X87_Pair
{
    double hi, lo, error;
};

// A sum of doubles (products of two floats, mostly): lo is followed exactly and may stand beside error 0. Such a sum often
// fits the model's 64 bits, where the model does not round and the store must break ties as it does.
struct IVP_X87_Sum
{
    double hi, lo, error;
    operator IVP_X87_Pair() const
    {
        IVP_X87_Pair result = {hi, lo, error + fabs(lo) * (1.0 / 16384.0)};
        return result;
    }
};

// Keep the product residual in scalar registers on machines without FMA.
// A call to the C library's fma for each product is expensive there.
template <bool Fused>
class IVP_X87_Certified_As
{
    // not 0: a loaded value was out of range (2) or an answer undecided (1)
    unsigned undecided;

    static double smaller(double a, double b) { return a < b ? a : b; }
    static double magnitude(double x) { return fabs(x); }
    static double half_ulp() { return 1.0 / 18446744073709551616.0; } // 2^-64: the model's rounding, relative

    // A product of numbers that are not 0 must stay above 2^-900: then the rests, 2^-106 of it, do not underflow.
    void vanishing(double size, const IVP_X87_Pair &a, bool b_not_zero)
    {
        undecided |= static_cast<unsigned>(size < 1.1830521861667747e-271) & static_cast<unsigned>(a.hi != 0 || a.error != 0)
            & static_cast<unsigned>(b_not_zero);
    }
    static bool in_range(double x) // 2^-240 ... 2^240
    {
        return magnitude(x) > 5.6597994242667e-73 && magnitude(x) < 1.7668470647783843e72;
    }

    static IVP_CERT_INLINE double two_sum(double a, double b, double *rest)
    {
        const x87_cert_pair_t sum = x87_cert_two_sum(a, b);
        *rest = sum.lo;
        return sum.hi;
    }
    // Veltkamp: high (26 bits) + low (26 bits and sign) is a
    static double split(double a, double *low)
    {
        const double wide = 134217729.0 * a, high = wide - (wide - a);
        *low = a - high;
        return high;
    }
    static IVP_CERT_INLINE double two_product(double a, double b, double *rest)
    {
#if defined(__aarch64__)
        const x87_cert_pair_t p = x87_cert_two_prod(a, b);
        *rest = p.lo;
        return p.hi;
#else
#if IVP_X87_FUSED_STORES
        if (Fused)
        {
            const double product = a * b;
            *rest = _mm_cvtsd_f64(_mm_fmsub_sd(_mm_set_sd(a), _mm_set_sd(b), _mm_set_sd(product)));
            return product;
        }
#endif
        double a_low, b_low;
        const double product = a * b, a_high = split(a, &a_low), b_high = split(b, &b_low);
        *rest = (((a_high * b_high - product) + a_high * b_low) + a_low * b_high) + a_low * b_low;
        return product;
#endif
    }
    static IVP_CERT_INLINE double two_product(double a, float b, double *rest)
    {
#if defined(__aarch64__)
        return two_product(a, static_cast<double>(b), rest);
#else
        double low;
        if (Fused) return two_product(a, double(b), rest);
        const double wide_b = b, product = a * wide_b, high = split(a, &low);
        *rest = (high * wide_b - product) + low * wide_b;
        return product;
#endif
    }
    static IVP_CERT_INLINE double two_product(float a, double b, double *rest) { return two_product(b, a, rest); }

public:
    // hi and lo such that hi is the double nearest to hi + lo; a zero keeps the sign it has in hi
    static IVP_CERT_INLINE void normalize(IVP_X87_Pair *value)
    {
        double rest;
        const double sum = two_sum(value->hi, value->lo, &rest);
        value->hi = value->lo == 0 ? value->hi : sum; // not sum == hi ? hi : sum: with /arch:AVX, MSVC makes that sum
        value->lo = rest;
    }

private:
    // The model rounds the exact result once more. Half a unit bounds that, and so does the distance to any number of
    // 64 bits; hi is one, so a result that is a double keeps error 0.
    static IVP_CERT_INLINE IVP_X87_Pair rounded(double hi, double lo, double error)
    {
        IVP_X87_Pair result;
        result.hi = hi;
        result.lo = lo;
        result.error = error + smaller(half_ulp() * magnitude(hi), magnitude(lo) + error);
        return result;
    }
    // The same with a closer number of 64 bits: hi + grid, grid being lo to a multiple of 2^-62 of hi's binade (or
    // 2^-63, when the sum with hi / 1024 falls below its binade).
    static IVP_CERT_INLINE IVP_X87_Sum rounded_sum(double hi, double lo, double error)
    {
        const double step = hi * (1.0 / 1024.0), grid = (lo + step) - step;
        IVP_X87_Sum result;
        result.hi = hi;
        result.lo = lo;
        result.error = error + smaller(half_ulp() * magnitude(hi), magnitude(lo - grid) + error);
        return result;
    }

public:
    // In the rounded pass and solver rows, nonzero operands are
    // between 2^-432 and 2^432 in magnitude. The split fits and
    // even the lowest product bit (2^-968) stays normal.
    static IVP_CERT_INLINE x87_cert_pair_t exact_product(double a, double b)
    {
        double low;
        const double high = two_product(a, b, &low);
        return x87_cert_pair_make(high, low);
    }

    static IVP_X87_Pair pair(double value)
    {
        IVP_X87_Pair result = {value, 0, 0};
        return result;
    }
    static IVP_X87_Pair pair(const IVP_X87_Pair &value) { return value; }
    static IVP_X87_Pair pair(const IVP_X87_Sum &value) { return value; }

    typedef IVP_X87_Arithmetic::Relation Relation;
    typedef IVP_X87_Pair Register;

    IVP_X87_Certified_As() : undecided(0) {}
    bool decided() const { return undecided == 0; }
    void give_up() { undecided = 1; }

    // Loaded values stay plain: a float has 24 bits and a product of two is a double.
    IVP_CERT_INLINE float load(float value)
    {
        undecided |= static_cast<unsigned>(!x87_cert_input_safe_f32(value)) << 1;
        return value;
    }
    IVP_CERT_INLINE double load(int32_t value) { return value; }
    IVP_CERT_INLINE double load(double value)
    {
        uint64_t bits;
        memcpy(&bits, &value, sizeof(bits));
        const unsigned exponent = static_cast<unsigned>(bits >> 52) & 0x7ff;
        undecided |= (static_cast<unsigned>(exponent - (1023 - 190) > 310) & static_cast<unsigned>((bits << 1) != 0)) << 1;
        return value;
    }

    IVP_CERT_INLINE double multiply(float a, float b) { return static_cast<double>(a) * b; }
    IVP_CERT_INLINE IVP_X87_Pair multiply(double a, float b)
    {
        double rest;
        const double product = two_product(a, b, &rest);
        return rounded(product, rest, 0);
    }
    IVP_CERT_INLINE IVP_X87_Pair multiply(float a, double b) { return multiply(b, a); }
    IVP_CERT_INLINE IVP_X87_Pair multiply(double a, double b)
    {
        double rest;
        const double product = two_product(a, b, &rest);
        return rounded(product, rest, 0);
    }
    IVP_CERT_INLINE IVP_X87_Pair multiply(IVP_X87_Pair a, double b)
    {
        double rest;
        normalize(&a);
        const double product = two_product(a.hi, b, &rest), error = a.error * magnitude(b);
        vanishing(magnitude(product) + error, a, b != 0);
        return rounded(product, rest + a.lo * b, error);
    }
    IVP_CERT_INLINE IVP_X87_Pair multiply(double a, const IVP_X87_Pair &b) { return multiply(b, a); }
    IVP_CERT_INLINE IVP_X87_Pair multiply(const IVP_X87_Pair &a, float b) { return multiply(a, static_cast<double>(b)); }
    IVP_CERT_INLINE IVP_X87_Pair multiply(float a, const IVP_X87_Pair &b) { return multiply(b, static_cast<double>(a)); }
    IVP_CERT_INLINE IVP_X87_Pair multiply(IVP_X87_Pair a, IVP_X87_Pair b)
    {
        double rest;
        normalize(&a);
        normalize(&b);
        const double product = two_product(a.hi, b.hi, &rest),
            error = magnitude(a.hi) * b.error + (magnitude(b.hi) + b.error) * a.error;
        vanishing(magnitude(product) + error, a, b.hi != 0 || b.error != 0);
        return rounded(product, rest + (a.hi * b.lo + a.lo * b.hi), error);
    }

    IVP_CERT_INLINE IVP_X87_Sum add(double a, double b)
    {
        double rest;
        const double sum = two_sum(a, b, &rest);
        return rounded_sum(sum, rest, 0);
    }
    IVP_CERT_INLINE IVP_X87_Sum add(const IVP_X87_Sum &a, double b)
    {
        double rest, last;
        const double sum = two_sum(a.hi, b, &rest), lo = two_sum(rest, a.lo, &last);
        return rounded_sum(sum, lo, a.error + magnitude(last));
    }
    IVP_CERT_INLINE IVP_X87_Sum add(double a, const IVP_X87_Sum &b) { return add(b, a); }
    IVP_CERT_INLINE IVP_X87_Sum add(const IVP_X87_Sum &a, const IVP_X87_Sum &b)
    {
        double rest, last, lost;
        const double sum = two_sum(a.hi, b.hi, &rest), part = two_sum(rest, a.lo, &last), lo = two_sum(part, b.lo, &lost);
        return rounded_sum(sum, lo, (a.error + b.error) + (magnitude(last) + magnitude(lost)));
    }
    IVP_CERT_INLINE IVP_X87_Pair add(const IVP_X87_Pair &a, double b)
    {
        double rest;
        const double sum = two_sum(a.hi, b, &rest);
        return rounded(sum, rest + a.lo, a.error);
    }
    IVP_CERT_INLINE IVP_X87_Pair add(double a, const IVP_X87_Pair &b) { return add(b, a); }
    IVP_CERT_INLINE IVP_X87_Pair add(const IVP_X87_Pair &a, const IVP_X87_Pair &b)
    {
        double rest;
        const double sum = two_sum(a.hi, b.hi, &rest);
        return rounded(sum, (rest + a.lo) + b.lo, a.error + b.error);
    }
    template <class A, class B>
    IVP_CERT_INLINE IVP_X87_Pair subtract(const A &a, const B &b) { return add(pair(a), negate(pair(b))); }
    double negate(double a) { return -a; }
    template <class V>
    V negate(const V &a)
    {
        const V result = {-a.hi, -a.lo, a.error};
        return result;
    }
    float negate(float a) { return -a; }
    // IVP_Fast_Math::isqrt_extended as one expression: the inverse root, the iteration's own error (left after two or
    // three steps from the integer seed) and three roundings of its last correction.
    IVP_CERT_INLINE IVP_X87_Pair inverse_root(IVP_X87_Pair square, int resolution_steps)
    {
        normalize(&square);
        uint64_t bits;
        memcpy(&bits, &square.hi, sizeof(bits));
        // The seed is made from the high word of the square stored as a double: hi's own, unless the store could land
        // in the next word.
        const uint32_t low = static_cast<uint32_t>(bits), high = static_cast<uint32_t>(bits >> 32);
        if (!in_range(square.hi) || !(square.hi > 0) || !(square.error <= square.hi * (1.0 / 1125899906842624.0)) // 2^-50
            || (square.error != 0 && low - 16u >= 0xffffffe0u) || resolution_steps < 2)
        {
            give_up();
            return pair(0.0);
        }
        const double root = sqrt(square.hi), inverse = 1.0 / root;
        double square_rest, unit_rest;
        const double inverse_square = two_product(inverse, inverse, &square_rest);
        const double unit = two_product(square.hi, inverse_square, &unit_rest);
        double correction = 0.5 * (((1.0 - unit) - unit_rest) - (square.hi * square_rest + square.lo * inverse_square));
        if (resolution_steps == 2)
        {
            bits = static_cast<uint64_t>(((0x7ff00000u - high) >> 1) + 0x1ff00000u) << 32;
            double seed;
            memcpy(&seed, &bits, sizeof(seed));
            double relative = seed * root - 1.0;
            for (int i = 0; i < 4; ++i) relative = -(relative * relative) * (1.5 + 0.5 * relative);
            correction += relative;
        }
        IVP_X87_Pair result;
        result.hi = inverse;
        result.lo = inverse * correction;
        result.error = inverse * (3.01 * half_ulp() + 0.51 * (square.error * (inverse * inverse)));
        return result;
    }
    IVP_CERT_INLINE IVP_X87_Pair inverse_root(double square, int resolution_steps) { return inverse_root(pair(square), resolution_steps); }

    IVP_CERT_INLINE IVP_X87_Pair square_root(IVP_X87_Pair value)
    {
        normalize(&value);
        if (value.hi == 0 && value.error == 0) return value;
        undecided |= static_cast<unsigned>(!in_range(value.hi)) | static_cast<unsigned>(!(value.hi > 0))
            | static_cast<unsigned>(!(value.error <= value.hi * (1.0 / 1125899906842624.0))); // 2^-50
        double rest;
        const double root = sqrt(value.hi), square = two_product(root, root, &rest), half_inverse = 0.5 / root;
        return rounded(root, (((value.hi - square) - rest) + value.lo) * half_inverse, value.error * half_inverse);
    }
    IVP_X87_Pair square_root(double value) { return square_root(pair(value)); }
    IVP_X87_Pair divide(IVP_X87_Pair a, IVP_X87_Pair b)
    {
        normalize(&a);
        normalize(&b);
        undecided |= static_cast<unsigned>(!in_range(b.hi))
            | static_cast<unsigned>(!(b.error <= magnitude(b.hi) * (1.0 / 1125899906842624.0)));
        double rest;
        const double quotient = a.hi / b.hi, product = two_product(quotient, b.hi, &rest);
        vanishing(magnitude(quotient), a, true);
        return rounded(quotient, ((((a.hi - product) - rest) + a.lo) - quotient * b.lo) / b.hi,
            (a.error + magnitude(quotient) * b.error) / magnitude(b.hi));
    }
    template <class A, class B>
    IVP_X87_Pair divide(const A &a, const B &b) { return divide(pair(a), pair(b)); }
    // libx87 src/trans.c credits Bochs for the sequence and polynomial
    // coefficients. The angle table below is generated independently.
    // The model's sine below 1/4, where it has neither its table nor multiples of pi / 2 to subtract: a + a * (A1 s + A2 s^2
    // + ... + A6 s^6), s = a * a, with the model's own coefficients (third_party/libx87/src/trans.c), evaluated
    // closer than the model does. tools/x87_trig_bounds.py derives the bound, the roundings of both sides, in units of
    // 2^-64 of the result. An error of the angle passes with a factor of at most 1.
    IVP_CERT_INLINE IVP_X87_Pair sine(IVP_X87_Pair angle)
    {
        static const double sine_bound = 1.8;
        static const double A[7] = {-0.16666666666666666, -9.251293849911468e-18, 0.008333333333333333, -0.0001984126984126825,
            2.7557319216902944e-06, -2.50520924413028e-08, 1.6041387688451354e-10}; // A1 and its rest, A2 ... A6
        normalize(&angle);
        if (angle.hi == 0 && angle.error == 0) return angle;
        undecided |= static_cast<unsigned>(!in_range(angle.hi)) | static_cast<unsigned>(!(magnitude(angle.hi) + angle.error < 0.2499999999));
        double square_rest, first_rest, product_rest, sum_rest;
        const double square = two_product(angle.hi, angle.hi, &square_rest), square_low = square_rest + 2 * angle.hi * angle.lo;
        const double tail = A[2] + square * (A[3] + square * (A[4] + square * (A[5] + square * A[6])));
        const double high = two_product(A[0], square, &first_rest),
            low = square * square * tail + (first_rest + (A[0] * square_low + A[1] * square));
        const double product = two_product(angle.hi, high, &product_rest);
        IVP_X87_Pair result;
        result.hi = two_sum(angle.hi, product, &sum_rest);
        result.lo = sum_rest + (angle.lo + (product_rest + (angle.hi * low + angle.lo * high)));
        result.error = angle.error + sine_bound * half_ulp() * magnitude(angle.hi);
        normalize(&result);
        return result;
    }
    IVP_X87_Pair sine(double angle) { return sine(pair(angle)); }

    // The angle of (x, y), as libx87 gives it. With v / u the smaller of |y / x| and |x / y| and k near 32 v / u it is
    // atan(k / 32) + atan((32 v - k u) / (32 u + k v)), and that from pi / 2 or pi where the quadrant asks for it. Both
    // sides are bounded against the true angle, so the choices (which is smaller, k) need not be the model's.
    IVP_X87_Pair arctangent(IVP_X87_Pair y, IVP_X87_Pair x)
    {
        static const double arctangent_bound = 4.7;
        // atan(k / 32), pi / 2, pi
        static const double angles[35][2] = {
            {0.0, 0.0}, {0.031239833430268277, -1.188442711587748e-18},
            {0.06241880999595735, -1.5490756308295046e-18}, {0.09347678115858947, -6.2844725995420954e-18},
            {0.12435499454676144, -3.1253241424539383e-18}, {0.15499674192394097, 9.585415594114324e-18},
            {0.18534794999569476, 4.180692268843079e-18}, {0.21535769969773805, 4.738160130078733e-19},
            {0.24497866312686414, 1.0698755618734451e-17}, {0.2741674511196588, 8.261353575163773e-18},
            {0.3028848683749714, -1.1010827903001369e-17}, {0.3310960767041321, -7.952610375793799e-18},
            {0.35877067027057225, -2.4623815582638635e-17}, {0.38588266939807375, 2.378822732491941e-17},
            {0.4124104415973873, -1.587652227770689e-17}, {0.43833655985795783, -2.494277030626541e-17},
            {0.4636476090008061, 2.2698777452961687e-17}, {0.48833395105640554, -1.1373236189329585e-17},
            {0.5123894603107377, -2.5462781472855804e-17}, {0.5358112379604637, -4.0637956834825575e-18},
            {0.5585993153435624, -5.4556305485916264e-18}, {0.5807563535676704, -1.441464378193067e-17},
            {0.6022873461349642, 2.950430737228402e-17}, {0.6231993299340659, 2.672403885140095e-17},
            {0.6435011087932844, 1.5834785051444286e-17}, {0.6632029927060933, -3.076054864429649e-17},
            {0.6823165548747481, 6.943223671560008e-18}, {0.7008544078844502, -1.987626234335816e-17},
            {0.7188299996216245, -2.1478388444456983e-17}, {0.7362574289814281, 3.473937648299457e-17},
            {0.7531512809621944, -2.4256934659182068e-17}, {0.7695264804056583, -3.704991905602721e-17},
            {0.7853981633974483, 3.061616997868383e-17}, {1.5707963267948966, 6.123233995736766e-17},
            {3.141592653589793, 1.2246467991473532e-16},
        };
        normalize(&y);
        normalize(&x);
        if (y.hi == 0 && y.error == 0 && x.hi > 0 && x.error <= x.hi * (1.0 / 1024.0)) return y;
        undecided |= static_cast<unsigned>(!in_range(y.hi)) | static_cast<unsigned>(!in_range(x.hi))
            | static_cast<unsigned>(!(y.error <= magnitude(y.hi) * (1.0 / 1125899906842624.0)))
            | static_cast<unsigned>(!(x.error <= magnitude(x.hi) * (1.0 / 1125899906842624.0))); // 2^-50
        if (undecided) return y;
        const bool down = y.hi < 0, left = x.hi < 0, steep = magnitude(y.hi) > magnitude(x.hi);
        if (down) y = negate(y);
        if (left) x = negate(x);
        const IVP_X87_Pair u = steep ? y : x, v = steep ? x : y;
        const double ratio = v.hi / u.hi;
        const int k = static_cast<int>(32 * ratio + 0.5);
        double rest, sum_rest, low;
        // 32 v - k u and 32 u + k v
        double product = two_product(static_cast<double>(k), u.hi, &rest);
        const double over = two_sum(32 * v.hi, -product, &sum_rest), over_low = (sum_rest - rest) + (32 * v.lo - k * u.lo);
        product = two_product(static_cast<double>(k), v.hi, &rest);
        const double under = two_sum(32 * u.hi, product, &sum_rest), under_low = (sum_rest + rest) + (32 * u.lo + k * v.lo);
        const double z = over / under;
        product = two_product(z, under, &rest);
        const double z_low = (((over - product) - rest) + (over_low - z * under_low)) / under;
        const double s = z * z, cube = s * z * (-1.0 / 3 + s * (1.0 / 5 + s * (-1.0 / 7 + s * (1.0 / 9 + s * (-1.0 / 11)))));
        IVP_X87_Pair result;
        result.hi = two_sum(angles[k][0], z, &sum_rest);
        result.lo = sum_rest + (angles[k][1] + (z_low + cube));
        normalize(&result);
        if (steep || left)
        {
            const double (&whole)[2] = angles[steep ? 33 : 34];
            const double sign = steep && left ? 1 : -1;
            result.hi = two_sum(whole[0], sign * result.hi, &low);
            result.lo = low + (whole[1] + sign * result.lo);
            normalize(&result);
        }
        result.error = arctangent_bound * half_ulp() * magnitude(result.hi) + 1.001 * (v.error + ratio * u.error) / u.hi;
        return down ? negate(result) : result;
    }
    template <class A, class B>
    IVP_X87_Pair arctangent(const A &y, const B &x) { return arctangent(pair(y), pair(x)); }

    double absolute(double value) { return magnitude(value); }
    // libx87 computes acos and asin through (1+x)*(1-x), with separate
    // register roundings. Replacing it by 1-x*x changes the angle near
    // an endpoint. Leave the endpoint and exceptional cases to libx87.
    IVP_X87_Pair arc(double x, bool cosine)
    {
        if (!(magnitude(load(x)) < 1))
        {
            give_up();
            return pair(0);
        }
        const IVP_X87_Pair plus = add(1.0, x);
        const IVP_X87_Pair minus = add(1.0, -x);
        const IVP_X87_Pair root = square_root(multiply(plus, minus));
        return cosine ? arctangent(root, pair(x)) : arctangent(pair(x), root);
    }

    template <class V>
    V absolute(const V &value)
    {
        const double reach = (magnitude(value.lo) + value.error) * (1.0 + 1.0 / 1048576.0);
        undecided |= static_cast<unsigned>(!(magnitude(value.hi) >= reach));
        const V result = {magnitude(value.hi), value.hi < 0 ? -value.lo : value.lo, value.error};
        return result;
    }

    IVP_CERT_INLINE double store_double(double value)
    {
        undecided |= static_cast<unsigned>(value != value); // which NaN is the model's business
        return value;
    }
    // The model's value v has 64 bits, so v beyond the tie between hi and its neighbour is beyond it by 2^-64 of hi or
    // more, and the rounding of lo +- reach (2^-106) cannot hide that.
    template <class V>
    IVP_CERT_INLINE double store_double(const V &extended)
    {
        IVP_X87_Pair value = {extended.hi, extended.lo, extended.error};
        normalize(&value);
        const double reach = value.error * (1.0 + 1.0 / 1048576.0);
        undecided |= static_cast<unsigned>(!(magnitude(value.hi) <= 1.0e300))
            | static_cast<unsigned>(!(value.hi + (value.lo + reach) == value.hi))
            | static_cast<unsigned>(!(value.hi + (value.lo - reach) == value.hi));
        return value.hi;
    }
    IVP_CERT_INLINE float store_float(float value) { return store_float(static_cast<double>(value)); }
    IVP_CERT_INLINE float store_float(double value) { return static_cast<float>(store_double(value)); }
    template <class V>
    IVP_CERT_INLINE float store_float(const V &value)
    {
        // Rounding is monotonic: both ends give one float, so everything between does. The ends are themselves rounded.
        const double reach = (magnitude(value.lo) + value.error) * (1.0 + 1.0 / 1048576.0),
            slack = reach == 0 ? 0 : reach + magnitude(value.hi) * (1.0 / 4503599627370496.0);
        const float low = static_cast<float>(value.hi - slack), high = static_cast<float>(value.hi + slack);
        // A value too small for a float becomes a zero of its sign, which hi has when the ends do.
        undecided |= static_cast<unsigned>(!(low == high)) | static_cast<unsigned>(!(magnitude(value.hi) >= slack));
        return static_cast<float>(value.hi);
    }
    template <class V> double round_double(const V &value) { return load(store_double(value)); }
    template <class V> float round_float(const V &value) { return store_float(value); }
    Relation compare(double a, double b)
    {
        return a < b ? IVP_X87_Arithmetic::LESS : a > b ? IVP_X87_Arithmetic::GREATER
            : a == b ? IVP_X87_Arithmetic::EQUAL : IVP_X87_Arithmetic::UNORDERED;
    }
    template <class A, class B>
    IVP_CERT_INLINE Relation compare(const A &a, const B &b)
    {
        const IVP_X87_Pair difference = subtract(pair(a), pair(b));
        const double reach = (magnitude(difference.lo) + difference.error) * (1.0 + 1.0 / 1048576.0);
        if (difference.hi > reach) return IVP_X87_Arithmetic::GREATER;
        if (difference.hi < -reach) return IVP_X87_Arithmetic::LESS;
        undecided |= static_cast<unsigned>(!(difference.hi == 0 && reach == 0));
        return IVP_X87_Arithmetic::EQUAL;
    }
};

typedef IVP_X87_Certified_As<false> IVP_X87_Certified;
#pragma pack(pop)

// Document a failed certificate at the call site. Only CHECK builds run
// the accepted operation a second time.
#if IVP_X87_CERTIFICATES == 2
#include <stdio.h>
#include <stdlib.h>
template <class Number>
inline void ivp_x87_check_store(const char *site, const Number &candidate, const Number &expected)
{
    if (memcmp(&candidate, &expected, sizeof(Number)))
    {
        fprintf(stderr, "IVP certificate failed at %s\n", site);
        abort();
    }
}
#endif
#endif
#endif

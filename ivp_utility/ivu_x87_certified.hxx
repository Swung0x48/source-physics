#ifndef IVP_U_X87_CERTIFIED_INCLUDED
#define IVP_U_X87_CERTIFIED_INCLUDED

// The restored x87 sequences in hardware double arithmetic, with a certificate at every store.
//
// A sequence is written once, as a template over its arithmetic. With IVP_X87_Arithmetic it is the model. With
// IVP_X87_Certified every intermediate is a pair of doubles and a bound on its distance from the value the model has at
// that place; a store, a spill or a comparison is decided only when every number within the bound gives the same answer.
// One undecided answer and the caller discards everything and asks IVP_X87_Careful, which follows the model's own values
// at the price of two or three times the operations, and after that the model, so the result is the model's in every case.
// ivp_docs/x87-arithmetic.md ("Certified double arithmetic") derives the bounds.
//
// Conditions, all checked here or by ivp_x87_evaluate:
//   the object's control is 64-bit precision, nearest rounding (else the model runs);
//   the compiler evaluates double as double: no fast-math, no contraction (the build passes -ffp-contract=off), no x87;
//   the thread's SSE / NEON control word is the default one (nearest, no flush to zero), as every other double here needs;
//   a loaded double is zero or within 2^-190 ... 2^120, a sequence multiplies at most five loaded values together
//   between two roundings, or more only where a comparison bounds them, and a product of extended values that falls below
//   2^-900 is undecided: no product, rest or bound then leaves the normal range.
// The model's exception flags are not raised; nothing outside the tests reads them.

#include <ivu_x87.hxx>
#include <math.h>

// IVP_X87_CERTIFICATES (CMake): OFF the model alone; ON; COUNT, ON with counts per place; CHECK, COUNT with both ways for
// every call and an abort on the first difference (COUNT and CHECK for tests, one thread).
#define IVP_X87_CERTIFICATES_OFF 0
#define IVP_X87_CERTIFICATES_ON 1
#define IVP_X87_CERTIFICATES_COUNT 2
#define IVP_X87_CERTIFICATES_CHECK 3
#ifndef IVP_X87_CERTIFICATES
#define IVP_X87_CERTIFICATES IVP_X87_CERTIFICATES_OFF
#endif
// 32-bit x86 returns doubles in ST0 and may evaluate in x87 registers: the model alone.
#if IVP_X87_ARITHMETIC != IVP_X87_SOFT || defined(_M_IX86) || defined(__i386__)
#undef IVP_X87_CERTIFICATES
#define IVP_X87_CERTIFICATES IVP_X87_CERTIFICATES_OFF
#endif

#if IVP_X87_CERTIFICATES
#if defined(__FAST_MATH__) || defined(_M_FP_FAST)
#error "the certificates need the written order of floating-point operations: no fast-math"
#endif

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

// The rest of a product comes from a fused multiply-add or from Dekker's product: the same number. ARM64 always has the
// first; on x64 ivp_x87_evaluate asks the processor. Never a * b + c rounded once in place of the model's roundings.
#if defined(__aarch64__) || defined(_M_ARM64)
#define IVP_X87_ALWAYS_FUSED true
#else
#define IVP_X87_ALWAYS_FUSED false
#define IVP_X87_FUSED_BY_PROCESSOR 1
#endif
#if IVP_X87_FUSED_BY_PROCESSOR && defined(_MSC_VER) && !defined(__clang__)
#include <immintrin.h>
#define IVP_X87_FUSED_TARGET
#elif IVP_X87_FUSED_BY_PROCESSOR // __builtin_fma is the instruction in what is inlined there, and a library call elsewhere
#define IVP_X87_FUSED_TARGET __attribute__((target("avx2,fma"), flatten))
#endif

template <bool Fused>
class IVP_X87_Careful_As;

template <bool Fused>
class IVP_X87_Certified_As
{
    friend class IVP_X87_Careful_As<Fused>;
    // not 0: a loaded value was out of range (2) or an answer undecided (1)
    unsigned undecided;

    static double smaller(double a, double b) { return a < b ? a : b; }
    static double magnitude(double x) { return fabs(x); }
    static double half_ulp() { return 1.0 / 18446744073709551616.0; } // 2^-64: the model's rounding, relative

    // A product of numbers that are not 0 must stay above 2^-900: then the rests, 2^-106 of it, do not underflow.
    IVP_X87_FORCEINLINE void vanishing(double size, const IVP_X87_Pair &a, bool b_not_zero)
    {
        undecided |= static_cast<unsigned>(size < 1.1830521861667747e-271) & static_cast<unsigned>(a.hi != 0 || a.error != 0)
            & static_cast<unsigned>(b_not_zero);
    }
    static bool in_range(double x) // 2^-240 ... 2^240
    {
        return magnitude(x) > 5.6597994242667e-73 && magnitude(x) < 1.7668470647783843e72;
    }

    // Knuth: sum + rest is a + b
    static IVP_X87_FORCEINLINE double two_sum(double a, double b, double *rest)
    {
        const double sum = a + b, part = sum - a;
        *rest = (a - (sum - part)) + (b - part);
        return sum;
    }
    // Veltkamp: high (26 bits) + low (26 bits and sign) is a
    static IVP_X87_FORCEINLINE double split(double a, double *low)
    {
        const double wide = 134217729.0 * a, high = wide - (wide - a);
        *low = a - high;
        return high;
    }
    static IVP_X87_FORCEINLINE double fused_rest(double a, double b, double product)
    {
#if IVP_X87_FUSED_BY_PROCESSOR && defined(_MSC_VER) && !defined(__clang__)
        return _mm_cvtsd_f64(_mm_fmsub_sd(_mm_set_sd(a), _mm_set_sd(b), _mm_set_sd(product)));
#elif defined(_MSC_VER) && !defined(__clang__)
        return fma(a, b, -product);
#else
        return __builtin_fma(a, b, -product);
#endif
    }
    // product + rest is a * b; Dekker's without the fused operation
    static IVP_X87_FORCEINLINE double two_product(double a, double b, double *rest)
    {
        if (Fused)
        {
            const double fused_product = a * b;
            *rest = fused_rest(a, b, fused_product);
            return fused_product;
        }
        double a_low, b_low;
        const double product = a * b, a_high = split(a, &a_low), b_high = split(b, &b_low);
        *rest = (((a_high * b_high - product) + a_high * b_low) + a_low * b_high) + a_low * b_low;
        return product;
    }
    static IVP_X87_FORCEINLINE double two_product(double a, float b, double *rest)
    {
        if (Fused) return two_product(a, static_cast<double>(b), rest);
        double low;
        const double wide_b = b, product = a * wide_b, high = split(a, &low);
        *rest = (high * wide_b - product) + low * wide_b;
        return product;
    }
    static IVP_X87_FORCEINLINE double two_product(float a, double b, double *rest) { return two_product(b, a, rest); }

public:
    // hi and lo such that hi is the double nearest to hi + lo; a zero keeps the sign it has in hi
    static IVP_X87_FORCEINLINE void normalize(IVP_X87_Pair *value)
    {
        double rest;
        const double sum = two_sum(value->hi, value->lo, &rest);
        value->hi = value->lo == 0 ? value->hi : sum; // not sum == hi ? hi : sum: with /arch:AVX, MSVC makes that sum
        value->lo = rest;
    }

private:
    // The model rounds the exact result once more. Half a unit bounds that, and so does the distance to any number of
    // 64 bits; hi is one, so a result that is a double keeps error 0.
    static IVP_X87_FORCEINLINE IVP_X87_Pair rounded(double hi, double lo, double error)
    {
        IVP_X87_Pair result;
        result.hi = hi;
        result.lo = lo;
        result.error = error + smaller(half_ulp() * magnitude(hi), magnitude(lo) + error);
        return result;
    }
    // The same with a closer number of 64 bits: hi + grid, grid being lo to a multiple of 2^-62 of hi's binade (or
    // 2^-63, when the sum with hi / 1024 falls below its binade).
    static IVP_X87_FORCEINLINE IVP_X87_Sum rounded_sum(double hi, double lo, double error)
    {
        const double step = hi * (1.0 / 1024.0), grid = (lo + step) - step;
        IVP_X87_Sum result;
        result.hi = hi;
        result.lo = lo;
        result.error = error + smaller(half_ulp() * magnitude(hi), magnitude(lo - grid) + error);
        return result;
    }

public:
    static IVP_X87_FORCEINLINE IVP_X87_Pair pair(double value)
    {
        IVP_X87_Pair result = {value, 0, 0};
        return result;
    }
    static IVP_X87_FORCEINLINE IVP_X87_Pair pair(const IVP_X87_Pair &value) { return value; }
    static IVP_X87_FORCEINLINE IVP_X87_Pair pair(const IVP_X87_Sum &value) { return value; }

    typedef IVP_X87_Arithmetic::Relation Relation;

    IVP_X87_Certified_As() : undecided(0) {}
    bool decided() const { return undecided == 0; }
    bool out_of_range() const { return (undecided & 2) != 0; } // a loaded value
    void give_up() { undecided = 1; }

    // Loaded values stay plain: a float has 24 bits and a product of two is a double.
    IVP_X87_FORCEINLINE float load(float value) { return value; }
    IVP_X87_FORCEINLINE double load(int32_t value) { return value; }
    IVP_X87_FORCEINLINE double load(double value)
    {
        uint64_t bits;
        memcpy(&bits, &value, sizeof(bits));
        const unsigned exponent = static_cast<unsigned>(bits >> 52) & 0x7ff;
        undecided |= (static_cast<unsigned>(exponent - (1023 - 190) > 310) & static_cast<unsigned>((bits << 1) != 0)) << 1;
        return value;
    }

    IVP_X87_FORCEINLINE double multiply(float a, float b) { return static_cast<double>(a) * b; }
    IVP_X87_FORCEINLINE IVP_X87_Pair multiply(double a, float b)
    {
        double rest;
        const double product = two_product(a, b, &rest);
        return rounded(product, rest, 0);
    }
    IVP_X87_FORCEINLINE IVP_X87_Pair multiply(float a, double b) { return multiply(b, a); }
    IVP_X87_FORCEINLINE IVP_X87_Pair multiply(double a, double b)
    {
        double rest;
        const double product = two_product(a, b, &rest);
        return rounded(product, rest, 0);
    }
    // The model's product itself, error 0: the exact one, product + rest, to the nearest multiple of its last of 64 bits.
    // Where the next step cancels most of it. A tie goes to the even multiple, as in the model: product is an even one.
    IVP_X87_FORCEINLINE IVP_X87_Sum multiply_exactly(double a, double b)
    {
        double rest;
        const double product = two_product(a, b, &rest);
        uint64_t bits;
        memcpy(&bits, &product, sizeof(bits));
        const bool below = (bits << 12) == 0 && product * rest < 0; // the exact product is in the binade below
        bits &= UINT64_C(0x7ff0000000000000);
        double step; // 1.5 * 2^52 units, a unit being the last of 64 bits: a sum with it has units for its last bit
        memcpy(&step, &bits, sizeof(step));
        step *= below ? 1.5 / 4096 : 1.5 / 2048;
        IVP_X87_Sum result;
        result.hi = product;
        result.lo = (rest + step) - step;
        result.error = 0;
        return result;
    }
    IVP_X87_FORCEINLINE IVP_X87_Sum multiply_exactly(double a, const IVP_X87_Sum &b) // when b is a double, as it mostly is
    {
        if (b.lo == 0 && b.error == 0) return multiply_exactly(a, b.hi);
        const IVP_X87_Pair product = multiply(b, a);
        const IVP_X87_Sum result = {product.hi, product.lo, product.error};
        return result;
    }
    // a - b where that is a double
    IVP_X87_FORCEINLINE double exact_difference(double a, double b)
    {
        double rest;
        const double difference = two_sum(a, -b, &rest);
        undecided |= static_cast<unsigned>(!(rest == 0));
        return difference;
    }
    IVP_X87_FORCEINLINE IVP_X87_Pair multiply(IVP_X87_Pair a, double b)
    {
        double rest;
        normalize(&a);
        const double product = two_product(a.hi, b, &rest), error = a.error * magnitude(b);
        vanishing(magnitude(product) + error, a, b != 0);
        return rounded(product, rest + a.lo * b, error);
    }
    IVP_X87_FORCEINLINE IVP_X87_Pair multiply(double a, const IVP_X87_Pair &b) { return multiply(b, a); }
    IVP_X87_FORCEINLINE IVP_X87_Pair multiply(const IVP_X87_Pair &a, float b) { return multiply(a, static_cast<double>(b)); }
    IVP_X87_FORCEINLINE IVP_X87_Pair multiply(float a, const IVP_X87_Pair &b) { return multiply(b, static_cast<double>(a)); }
    IVP_X87_FORCEINLINE IVP_X87_Pair multiply(IVP_X87_Pair a, IVP_X87_Pair b)
    {
        double rest;
        normalize(&a);
        normalize(&b);
        const double product = two_product(a.hi, b.hi, &rest),
            error = magnitude(a.hi) * b.error + (magnitude(b.hi) + b.error) * a.error;
        vanishing(magnitude(product) + error, a, b.hi != 0 || b.error != 0);
        return rounded(product, rest + (a.hi * b.lo + a.lo * b.hi), error);
    }

    IVP_X87_FORCEINLINE IVP_X87_Sum add(double a, double b)
    {
        double rest;
        const double sum = two_sum(a, b, &rest);
        return rounded_sum(sum, rest, 0);
    }
    IVP_X87_FORCEINLINE IVP_X87_Sum add(const IVP_X87_Sum &a, double b)
    {
        double rest, last;
        const double sum = two_sum(a.hi, b, &rest), lo = two_sum(rest, a.lo, &last);
        return rounded_sum(sum, lo, a.error + magnitude(last));
    }
    IVP_X87_FORCEINLINE IVP_X87_Sum add(double a, const IVP_X87_Sum &b) { return add(b, a); }
    IVP_X87_FORCEINLINE IVP_X87_Sum add(const IVP_X87_Sum &a, const IVP_X87_Sum &b)
    {
        double rest, last, lost;
        const double sum = two_sum(a.hi, b.hi, &rest), part = two_sum(rest, a.lo, &last), lo = two_sum(part, b.lo, &lost);
        return rounded_sum(sum, lo, (a.error + b.error) + (magnitude(last) + magnitude(lost)));
    }
    IVP_X87_FORCEINLINE IVP_X87_Pair add(const IVP_X87_Pair &a, double b)
    {
        double rest;
        const double sum = two_sum(a.hi, b, &rest);
        return rounded(sum, rest + a.lo, a.error);
    }
    IVP_X87_FORCEINLINE IVP_X87_Pair add(double a, const IVP_X87_Pair &b) { return add(b, a); }
    IVP_X87_FORCEINLINE IVP_X87_Pair add(const IVP_X87_Pair &a, const IVP_X87_Pair &b)
    {
        double rest;
        const double sum = two_sum(a.hi, b.hi, &rest);
        return rounded(sum, (rest + a.lo) + b.lo, a.error + b.error);
    }
    template <class A, class B>
    IVP_X87_FORCEINLINE auto subtract(const A &a, const B &b) { return add(a, negate(b)); }
    IVP_X87_FORCEINLINE double negate(double a) { return -a; }
    template <class V>
    IVP_X87_FORCEINLINE V negate(const V &a)
    {
        const V result = {-a.hi, -a.lo, a.error};
        return result;
    }
    IVP_X87_FORCEINLINE float negate(float a) { return -a; }

    // (a0 * b0 + a1 * b1) + a2 * b2 of loaded values with one bound: the model rounds three products and two sums, each by
    // at most 2^-64 of itself; the four roundings of lo are 2^-105 of the same numbers. No rounding is larger than the
    // distance to a number of 53 bits either: of a product that is its rest, of the sums the rests and the roundings
    // before; altogether at most 7 times the rests, and nothing when all are 0.
    template <class A, class B>
    IVP_X87_FORCEINLINE IVP_X87_Pair dot3(A a0, B b0, A a1, B b1, A a2, B b2)
    {
        double rest0, rest1, rest2, rest3, rest4;
        const double product0 = two_product(a0, b0, &rest0), product1 = two_product(a1, b1, &rest1),
            product2 = two_product(a2, b2, &rest2);
        const double part = two_sum(product0, product1, &rest3), sum = two_sum(part, product2, &rest4);
        IVP_X87_Pair result;
        result.hi = sum;
        result.lo = ((rest0 + rest1) + rest3) + (rest2 + rest4);
        result.error = smaller(half_ulp() * (((magnitude(product0) + magnitude(product1)) + magnitude(product2))
            + (magnitude(part) + magnitude(sum))),
            8 * (((magnitude(rest0) + magnitude(rest1)) + magnitude(rest2)) + (magnitude(rest3) + magnitude(rest4))));
        return result;
    }
    // ((a0 * b0 + a1 * b1) + a2 * b2) + a3 * b3, the same way: four products, three sums; at most 15 times the rests.
    IVP_X87_FORCEINLINE IVP_X87_Pair dot4(double a0, double b0, double a1, double b1, double a2, double b2, double a3, double b3)
    {
        double rest0, rest1, rest2, rest3, rest4, rest5, rest6;
        const double product0 = two_product(a0, b0, &rest0), product1 = two_product(a1, b1, &rest1),
            product2 = two_product(a2, b2, &rest2), product3 = two_product(a3, b3, &rest3);
        const double part = two_sum(product0, product1, &rest4), most = two_sum(part, product2, &rest5),
            sum = two_sum(most, product3, &rest6);
        IVP_X87_Pair result;
        result.hi = sum;
        result.lo = (((rest0 + rest1) + rest4) + (rest2 + rest5)) + (rest3 + rest6);
        result.error = smaller(half_ulp() * (((magnitude(product0) + magnitude(product1)) + (magnitude(product2) + magnitude(product3)))
            + ((magnitude(part) + magnitude(most)) + magnitude(sum))),
            16 * (((magnitude(rest0) + magnitude(rest1)) + (magnitude(rest2) + magnitude(rest3)))
            + ((magnitude(rest4) + magnitude(rest5)) + magnitude(rest6))));
        return result;
    }
    // Products of floats are exact: the sum is followed exactly.
    IVP_X87_FORCEINLINE IVP_X87_Sum dot3(float a0, float b0, float a1, float b1, float a2, float b2)
    {
        return add(add(multiply(a0, b0), multiply(a1, b1)), multiply(a2, b2));
    }

    // IVP_Fast_Math::isqrt_extended as one expression: the inverse root, the iteration's own error (left after two or
    // three steps from the integer seed) and three roundings of its last correction.
    IVP_X87_FORCEINLINE IVP_X87_Pair inverse_root(IVP_X87_Pair square, int resolution_steps)
    {
        normalize(&square);
        uint64_t bits;
        memcpy(&bits, &square.hi, sizeof(bits));
        // The seed is made from the high word of the square stored as a double: hi's own, unless the store could land
        // in the next word.
        const uint32_t low = static_cast<uint32_t>(bits), high = static_cast<uint32_t>(bits >> 32);
        if (!in_range(square.hi) || !(square.hi > 0) || !(square.error <= square.hi * (1.0 / 1125899906842624.0)) // 2^-50
            || (square.error != 0 && low - 16u >= 0xffffffe0u) || resolution_steps < 2)
            undecided = 1;
        const double root = sqrt(square.hi), inverse = 1.0 / root;
        double square_rest, unit_rest;
        const double inverse_square = two_product(inverse, inverse, &square_rest);
        const double unit = two_product(square.hi, inverse_square, &unit_rest);
        double correction = 0.5 * (((1.0 - unit) - unit_rest) - (square.hi * square_rest + square.lo * inverse_square));
        if (resolution_steps == 2)
        {
            bits = static_cast<uint64_t>(static_cast<uint32_t>(static_cast<int32_t>(0x7ff00000u - high) >> 1) + 0x1ff00000u) << 32;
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
    IVP_X87_FORCEINLINE IVP_X87_Pair inverse_root(double square, int resolution_steps) { return inverse_root(pair(square), resolution_steps); }

    IVP_X87_FORCEINLINE IVP_X87_Pair square_root(IVP_X87_Pair value)
    {
        normalize(&value);
        if (value.hi == 0 && value.error == 0) return value;
        undecided |= static_cast<unsigned>(!in_range(value.hi)) | static_cast<unsigned>(!(value.hi > 0))
            | static_cast<unsigned>(!(value.error <= value.hi * (1.0 / 1125899906842624.0))); // 2^-50
        double rest;
        const double root = sqrt(value.hi), square = two_product(root, root, &rest), half_inverse = 0.5 / root;
        return rounded(root, (((value.hi - square) - rest) + value.lo) * half_inverse, value.error * half_inverse);
    }
    IVP_X87_FORCEINLINE IVP_X87_Pair square_root(double value) { return square_root(pair(value)); }
    IVP_X87_FORCEINLINE IVP_X87_Pair divide(IVP_X87_Pair a, IVP_X87_Pair b)
    {
        normalize(&a);
        normalize(&b);
        undecided |= static_cast<unsigned>(!in_range(b.hi))
            | static_cast<unsigned>(!(b.error <= magnitude(b.hi) * (1.0 / 1125899906842624.0)));
        double rest;
        const double quotient = a.hi / b.hi, product = two_product(quotient, b.hi, &rest);
        return rounded(quotient, ((((a.hi - product) - rest) + a.lo) - quotient * b.lo) / b.hi,
            (a.error + magnitude(quotient) * b.error) / magnitude(b.hi));
    }
    template <class A, class B>
    IVP_X87_FORCEINLINE IVP_X87_Pair divide(const A &a, const B &b) { return divide(pair(a), pair(b)); }

    // The model's sine below 1/4, where it has neither its table nor multiples of pi / 2 to subtract: a + a * (A1 s + A2 s^2
    // + ... + A6 s^6), s = a * a, with the model's own coefficients (third_party/libx87/src/trans.c), evaluated
    // closer than the model does. tools/x87_trig_bounds.py derives the bound, the roundings of both sides, in units of
    // 2^-64 of the result. An error of the angle passes with a factor of at most 1.
    IVP_X87_FORCEINLINE IVP_X87_Pair sine(IVP_X87_Pair angle)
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
    IVP_X87_FORCEINLINE IVP_X87_Pair sine(double angle) { return sine(pair(angle)); }

    // The angle of (x, y), as libx87 gives it. With v / u the smaller of |y / x| and |x / y| and k near 32 v / u it is
    // atan(k / 32) + atan((32 v - k u) / (32 u + k v)), and that from pi / 2 or pi where the quadrant asks for it. Both
    // sides are bounded against the true angle, so the choices (which is smaller, k) need not be the model's.
    IVP_X87_FORCEINLINE IVP_X87_Pair arctangent(IVP_X87_Pair y, IVP_X87_Pair x)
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
    IVP_X87_FORCEINLINE IVP_X87_Pair arctangent(const A &y, const B &x) { return arctangent(pair(y), pair(x)); }

    // The C runtime's asin and acos: the arc tangent, then once through a double (ivp_x87_runtime_result).
    IVP_X87_FORCEINLINE double arcsine(double value) { return arc(value, false); }
    IVP_X87_FORCEINLINE double arccosine(double value) { return arc(value, true); }

private:
    IVP_X87_FORCEINLINE double arc(double value, bool of_cosine)
    {
        undecided |= static_cast<unsigned>(!(magnitude(value) < 1));
        if (undecided) return 0;
        const IVP_X87_Pair root = square_root(multiply(add(1.0, value), add(1.0, -value)));
        return store_double(of_cosine ? arctangent(root, value) : arctangent(value, root));
    }

public:
    IVP_X87_FORCEINLINE double absolute(double value) { return magnitude(value); }
    template <class V>
    IVP_X87_FORCEINLINE V absolute(const V &value)
    {
        const double reach = (magnitude(value.lo) + value.error) * (1.0 + 1.0 / 1048576.0);
        undecided |= static_cast<unsigned>(!(magnitude(value.hi) >= reach));
        const V result = {magnitude(value.hi), value.hi < 0 ? -value.lo : value.lo, value.error};
        return result;
    }

    IVP_X87_FORCEINLINE double store_double(double value)
    {
        undecided |= static_cast<unsigned>(value != value); // which NaN is the model's business
        return value;
    }
    // The model's value v has 64 bits, so v beyond the tie between hi and its neighbour is beyond it by 2^-64 of hi or
    // more, and the rounding of lo +- reach (2^-106) cannot hide that.
    template <class V>
    IVP_X87_FORCEINLINE double store_double(const V &extended)
    {
        IVP_X87_Pair value = {extended.hi, extended.lo, extended.error};
        normalize(&value);
        const double reach = value.error * (1.0 + 1.0 / 1048576.0);
        undecided |= static_cast<unsigned>(!(value.hi + (value.lo + reach) == value.hi))
            | static_cast<unsigned>(!(value.hi + (value.lo - reach) == value.hi));
        return value.hi;
    }
    IVP_X87_FORCEINLINE float store_float(float value) { return store_float(static_cast<double>(value)); }
    IVP_X87_FORCEINLINE float store_float(double value) { return static_cast<float>(store_double(value)); }
    template <class V>
    IVP_X87_FORCEINLINE float store_float(const V &value)
    {
        // Rounding is monotonic: both ends give one float, so everything between does. The ends are themselves rounded.
        const double reach = (magnitude(value.lo) + value.error) * (1.0 + 1.0 / 1048576.0),
            slack = reach == 0 ? 0 : reach + magnitude(value.hi) * (1.0 / 4503599627370496.0);
        const float low = static_cast<float>(value.hi - slack), high = static_cast<float>(value.hi + slack);
        // A value too small for a float becomes a zero of its sign, which hi has when the ends do.
        undecided |= static_cast<unsigned>(!(low == high)) | static_cast<unsigned>(!(magnitude(value.hi) >= slack));
        return static_cast<float>(value.hi);
    }
    template <class V> IVP_X87_FORCEINLINE double round_double(const V &value) { return load(store_double(value)); }
    template <class V> IVP_X87_FORCEINLINE float round_float(const V &value) { return store_float(value); }
    // What the model's double may be, not which: for a value that is only compared, or stored as a float.
    template <class V>
    IVP_X87_FORCEINLINE IVP_X87_Pair within_double(const V &value)
    {
        IVP_X87_Pair result = pair(value);
        if (result.lo != 0 || result.error != 0) // else a double already
            result.error += ((magnitude(result.hi) + magnitude(result.lo)) + result.error) * (1.0 / 4503599627370496.0); // 2^-52
        return result;
    }

    IVP_X87_FORCEINLINE Relation compare(double a, double b) // UNORDERED only for a NaN that a float load brought
    {
        return a < b ? IVP_X87_Arithmetic::LESS : a > b ? IVP_X87_Arithmetic::GREATER
            : a == b ? IVP_X87_Arithmetic::EQUAL : IVP_X87_Arithmetic::UNORDERED;
    }
    template <class A, class B>
    IVP_X87_FORCEINLINE Relation compare(const A &a, const B &b)
    {
        const IVP_X87_Pair difference = subtract(pair(a), pair(b));
        const double reach = (magnitude(difference.lo) + difference.error) * (1.0 + 1.0 / 1048576.0);
        if (difference.hi > reach) return IVP_X87_Arithmetic::GREATER;
        if (difference.hi < -reach) return IVP_X87_Arithmetic::LESS;
        undecided |= static_cast<unsigned>(!(difference.hi == 0 && reach == 0));
        return IVP_X87_Arithmetic::EQUAL;
    }
};

// The arithmetic for sequences that store floats and compare: the model's value is within `error` of the double hi, which is
// all that they mostly need. Every operation costs its own rounding, 2^-53 of its result, and the model's 2^-64. A store as
// a double is decided only for what is exact; ivp_x87_evaluate_quick goes on to IVP_X87_Certified if anything is undecided.
struct IVP_X87_Near
{
    double hi, error;
};
class IVP_X87_Quick
{
    typedef IVP_X87_Near Near;
    typedef IVP_X87_Arithmetic::Relation Relation;
    unsigned undecided = 0;

    static IVP_X87_FORCEINLINE double magnitude(double value) { return value < 0 ? -value : value; }
    static IVP_X87_FORCEINLINE Near reached(double hi, double error)
    {
        const Near result = {hi, error + magnitude(hi) * (1.001 / 9007199254740992.0)};
        return result;
    }

    // a result that is not a true zero, and whose rounding or error may have been lost below the normal numbers
    IVP_X87_FORCEINLINE void below_normal(double value, unsigned real) { undecided |= static_cast<unsigned>(magnitude(value) < 1e-290) & real; }

public:
    IVP_X87_FORCEINLINE bool decided() const { return undecided == 0; }
    IVP_X87_FORCEINLINE void give_up() { undecided = 1; }

    IVP_X87_FORCEINLINE Near load(float value) { return load_exactly(value); }
    IVP_X87_FORCEINLINE Near load(int32_t value) { return load_exactly(value); }
    IVP_X87_FORCEINLINE Near load(double value) // 0, or 2^-190 ... below 2^121, as in IVP_X87_Certified
    {
        const double size = magnitude(value);
        undecided |= static_cast<unsigned>(!(size < 2.6584559915698317e36)) | (static_cast<unsigned>(size < 6.372367644529809e-58) & static_cast<unsigned>(size != 0));
        return load_exactly(value);
    }
    IVP_X87_FORCEINLINE Near add(const Near &a, const Near &b) { return reached(a.hi + b.hi, a.error + b.error); }
    IVP_X87_FORCEINLINE Near subtract(const Near &a, const Near &b) { return reached(a.hi - b.hi, a.error + b.error); }
    IVP_X87_FORCEINLINE Near negate(const Near &a)
    {
        const Near result = {-a.hi, a.error};
        return result;
    }
    IVP_X87_FORCEINLINE Near absolute(const Near &a)
    {
        const Near result = {magnitude(a.hi), a.error};
        return result;
    }
    IVP_X87_FORCEINLINE Near multiply(const Near &a, const Near &b)
    {
        const double product = a.hi * b.hi;
        below_normal(product, (static_cast<unsigned>(a.hi != 0) | static_cast<unsigned>(a.error != 0)) & (static_cast<unsigned>(b.hi != 0) | static_cast<unsigned>(b.error != 0)));
        return reached(product, (magnitude(a.hi) + a.error) * b.error + magnitude(b.hi) * a.error);
    }
    IVP_X87_FORCEINLINE Near divide(const Near &a, const Near &b)
    {
        const double quotient = a.hi / b.hi, size = magnitude(b.hi);
        undecided |= static_cast<unsigned>(!(size > b.error * 1048576.0));
        below_normal(quotient, static_cast<unsigned>(a.hi != 0) | static_cast<unsigned>(a.error != 0));
        return reached(quotient, (a.error + magnitude(quotient) * b.error) / size * (1.0 + 1.0 / 65536.0));
    }
    // |sqrt(v) - sqrt(hi)| <= |v - hi| / sqrt(hi)
    IVP_X87_FORCEINLINE Near square_root(const Near &a)
    {
        const double root = sqrt(a.hi);
        undecided |= static_cast<unsigned>(!(a.hi > a.error * 1048576.0));
        return reached(root, a.error / root);
    }
    // IVP_X87_Certified::inverse_root for a square that is a double. The integer seed is off by at most 0.0887 (at 8/3 of a
    // power of four) and each correction takes that to 1.5 times its square: two steps, four corrections, leave 2^-46.8.
    IVP_X87_FORCEINLINE Near inverse_root(double square, int resolution_steps)
    {
        undecided |= static_cast<unsigned>(!(square > 0 && square < 1e300)) | static_cast<unsigned>(resolution_steps < 2);
        const double inverse = 1.0 / sqrt(square);
        const Near result = {inverse, inverse * (1.0 / 70368744177664.0)}; // 2^-46, with a root and a quotient, and the model's
        return result;
    }

    IVP_X87_FORCEINLINE double store_double(const Near &a)
    {
        undecided |= static_cast<unsigned>(!(a.error == 0)) | static_cast<unsigned>(a.hi != a.hi);
        return a.hi;
    }
    // Rounding is monotonic, as in IVP_X87_Certified.
    IVP_X87_FORCEINLINE float store_float(const Near &a)
    {
        const double slack = a.error * (1.0 + 1.0 / 1048576.0) + (a.error == 0 ? 0 : magnitude(a.hi) * (1.0 / 4503599627370496.0));
        const float low = static_cast<float>(a.hi - slack), high = static_cast<float>(a.hi + slack);
        undecided |= static_cast<unsigned>(!(low == high)) | static_cast<unsigned>(!(magnitude(a.hi) >= slack));
        return static_cast<float>(a.hi);
    }
    // the model's double is within 2^-53 of its value
    IVP_X87_FORCEINLINE Near round_double(const Near &a) { return a.error == 0 ? a : reached(a.hi, a.error * (1.0 + 1.0 / 1048576.0)); }
    IVP_X87_FORCEINLINE Near round_float(const Near &a) { return load_exactly(store_float(a)); }
    IVP_X87_FORCEINLINE Relation compare(const Near &a, const Near &b)
    {
        const double difference = a.hi - b.hi, reach = (a.error + b.error) * (1.0 + 1.0 / 1048576.0);
        if (difference > reach) return IVP_X87_Arithmetic::GREATER;
        if (difference < -reach) return IVP_X87_Arithmetic::LESS;
        undecided |= static_cast<unsigned>(!(difference == 0 && reach == 0));
        return IVP_X87_Arithmetic::EQUAL;
    }

private:
    static IVP_X87_FORCEINLINE Near load_exactly(double value)
    {
        const Near result = {value, 0};
        return result;
    }
};

// A value of the model: hi + lo exactly, lo being a multiple of the last of its 64 bits and at most half a unit of hi.
struct IVP_X87_Value
{
    double hi, lo;
};
// An operation that only the model has, on such values; sets *undecided where the result is no such value.
enum IVP_X87_Model_Operation { IVP_X87_SINE, IVP_X87_ARCTANGENT, IVP_X87_ARCSINE, IVP_X87_ARCCOSINE, IVP_X87_EXPONENTIAL };
IVP_X87_Value ivp_x87_value_of_model(IVP_X87_Model_Operation operation, const IVP_X87_Value &a, const IVP_X87_Value &b, unsigned *undecided);

// The second arithmetic, for a sequence that IVP_X87_Certified left undecided. It has no bounds to carry: every operation
// finds the exact result as a sum of doubles, or that to 2^-100 of itself, and rounds it to 64 bits as the model does.
// Only a result that is nearer to a tie than its own error stays undecided. So ties, cancellation and zeros, where the
// bounds of the first are too wide, are answered here.
template <bool Fused>
class IVP_X87_Careful_As
{
    unsigned undecided; // not 0: a number out of range, or a rounding not certain

    typedef IVP_X87_Certified_As<Fused> Steps;
    typedef IVP_X87_Value Value;
    static double magnitude(double x) { return fabs(x); }

    // The model's rounding of a number within `error` of hi + lo, where hi is the double nearest to hi + lo (error 0: of
    // hi + lo itself). A unit is the last of 64 bits; `step` is 1.5 * 2^52 units, so the sum with it ends at a unit, a tie
    // at the even one, as the model's: hi is an even number of units. A power of two may stand for a number just below it,
    // where the units are half as large; they are taken unless lo leads away from there.
    IVP_X87_FORCEINLINE Value rounded(double hi, double lo, double error)
    {
        uint64_t bits;
        memcpy(&bits, &hi, sizeof(bits));
        const bool below = (bits << 12) == 0 && (hi < 0 ? !(lo < 0) : !(lo > 0));
        bits &= UINT64_C(0x7ff0000000000000);
        double power;
        memcpy(&power, &bits, sizeof(power));
        const double step = power * (below ? 1.5 / 4096 : 1.5 / 2048),
            half = power * (below ? 0.5 / 18446744073709551616.0 : 1.0 / 18446744073709551616.0);
        const Value result = {hi, (lo + step) - step};
        undecided |= static_cast<unsigned>(error != 0) & static_cast<unsigned>(!(magnitude(lo - result.lo) + error < half));
        return result;
    }
    // A loaded value, a product, a quotient and a root are 0 or within 2^-900 ... 2^500: rests of products, 2^-106 of them,
    // are then exact, and sums, which have no smaller units, too. A sum out of range (they cannot reach an infinity) is
    // found where it is used next.
    IVP_X87_FORCEINLINE void ranged(double hi)
    {
        undecided |= static_cast<unsigned>(!(magnitude(hi) < 3.273390607896142e150))
            | (static_cast<unsigned>(magnitude(hi) < 1.1830521861667747e-271) & static_cast<unsigned>(hi != 0));
    }
    // first + second, |second| far below |first|, to 2^-100 of it
    IVP_X87_FORCEINLINE Value rounded_sum(double first, double second)
    {
        double rest;
        const double sum = Steps::two_sum(first, second, &rest);
        return rounded(second == 0 ? first : sum, rest, magnitude(sum) * (1.0 / 1267650600228229401496703205376.0));
    }
    static Value value(double x)
    {
        const Value result = {x, 0};
        return result;
    }

public:
    IVP_X87_Careful_As() : undecided(0) {}
    bool decided() const { return undecided == 0; }

    IVP_X87_FORCEINLINE Value load(float x)
    {
        undecided |= static_cast<unsigned>(!(magnitude(x) < 3.5e38)); // an infinity or a NaN
        return value(x);
    }
    IVP_X87_FORCEINLINE Value load(int32_t x) { return value(x); }
    IVP_X87_FORCEINLINE Value load(double x)
    {
        ranged(x);
        return value(x);
    }

    IVP_X87_FORCEINLINE Value add(const Value &a, const Value &b)
    {
        double rest, lost, last, lo;
        const double sum = Steps::two_sum(a.hi, b.hi, &rest), low = Steps::two_sum(a.lo, b.lo, &lost),
            part = Steps::two_sum(rest, low, &last), hi = Steps::two_sum(sum, part, &lo);
        return rounded(part == 0 ? sum : hi, lo, magnitude(lost) + magnitude(last)); // a zero keeps its sign
    }
    IVP_X87_FORCEINLINE Value negate(const Value &a)
    {
        const Value result = {-a.hi, -a.lo};
        return result;
    }
    IVP_X87_FORCEINLINE Value subtract(const Value &a, const Value &b) { return add(a, negate(b)); }
    IVP_X87_FORCEINLINE Value absolute(const Value &a)
    {
        const Value result = {magnitude(a.hi), a.hi < 0 ? -a.lo : a.lo};
        return result;
    }
    // The products with a low part are at most 2^-53 of the whole, so what they lose is at most 10 * 2^-106 of it.
    IVP_X87_FORCEINLINE Value multiply(const Value &a, const Value &b)
    {
        double rest;
        const double product = Steps::two_product(a.hi, b.hi, &rest);
        undecided |= static_cast<unsigned>(product == 0) & static_cast<unsigned>(a.hi != 0) & static_cast<unsigned>(b.hi != 0);
        ranged(product);
        if (a.lo == 0 && b.lo == 0) return rounded(product, rest, 0);
        return rounded_sum(product, (rest + (a.hi * b.lo + a.lo * b.hi)) + a.lo * b.lo);
    }
    // a.hi - product - rest is exact, and at most 2^-52 of a.hi, as the terms with a low part are. A quotient of numbers of
    // 64 bits is no tie, nor is a root.
    IVP_X87_FORCEINLINE Value divide(const Value &a, const Value &b)
    {
        undecided |= static_cast<unsigned>(b.hi == 0);
        double rest;
        const double quotient = a.hi / b.hi, product = Steps::two_product(quotient, b.hi, &rest);
        ranged(a.hi);
        ranged(b.hi);
        ranged(quotient);
        return rounded_sum(quotient, ((((a.hi - product) - rest) + a.lo) - quotient * b.lo) / b.hi);
    }
    IVP_X87_FORCEINLINE Value square_root(const Value &a)
    {
        undecided |= static_cast<unsigned>(a.hi < 0);
        ranged(a.hi);
        if (!(a.hi > 0)) return a;
        double rest;
        const double root = sqrt(a.hi), square = Steps::two_product(root, root, &rest);
        return rounded_sum(root, (((a.hi - square) - rest) + a.lo) * (0.5 / root));
    }
    IVP_X87_FORCEINLINE Value sine(const Value &a) { return ivp_x87_value_of_model(IVP_X87_SINE, a, a, &undecided); }
    IVP_X87_FORCEINLINE Value arctangent(const Value &y, const Value &x) { return ivp_x87_value_of_model(IVP_X87_ARCTANGENT, y, x, &undecided); }
    IVP_X87_FORCEINLINE Value arcsine(const Value &a) { return ivp_x87_value_of_model(IVP_X87_ARCSINE, a, a, &undecided); }
    IVP_X87_FORCEINLINE Value arccosine(const Value &a) { return ivp_x87_value_of_model(IVP_X87_ARCCOSINE, a, a, &undecided); }
    IVP_X87_FORCEINLINE Value exponential(const Value &a) { return ivp_x87_value_of_model(IVP_X87_EXPONENTIAL, a, a, &undecided); }

    IVP_X87_FORCEINLINE double store_double(const Value &a) { return a.lo == 0 ? a.hi : a.hi + a.lo; }
    // Through the odd one of the two doubles around the value, which is on the value's side of every tie between floats.
    IVP_X87_FORCEINLINE float store_float(const Value &a)
    {
        uint64_t bits;
        memcpy(&bits, &a.hi, sizeof(bits));
        if (a.lo != 0 && (bits & 1) == 0) bits += (a.lo < 0) == (a.hi < 0) ? 1 : ~UINT64_C(0);
        double odd;
        memcpy(&odd, &bits, sizeof(odd));
        return static_cast<float>(odd);
    }
    IVP_X87_FORCEINLINE Value round_double(const Value &a) { return value(store_double(a)); }
    IVP_X87_FORCEINLINE Value round_float(const Value &a) { return load(store_float(a)); }

    IVP_X87_FORCEINLINE IVP_X87_Arithmetic::Relation compare(const Value &a, const Value &b)
    {
        const double difference = subtract(a, b).hi;
        return difference < 0 ? IVP_X87_Arithmetic::LESS : difference > 0 ? IVP_X87_Arithmetic::GREATER : IVP_X87_Arithmetic::EQUAL;
    }
};
typedef IVP_X87_Careful_As<true> IVP_X87_Careful;

typedef IVP_X87_Certified_As<IVP_X87_ALWAYS_FUSED> IVP_X87_Certified;
typedef IVP_X87_Certified_As<true> IVP_X87_Certified_Fused;
#if IVP_X87_FUSED_BY_PROCESSOR
// AVX2 and FMA (ivu_x87_rows.cxx); false before that file's initialization, which is only slower
extern const bool ivp_x87_processor_fuses;
#endif

#if IVP_X87_CERTIFICATES >= IVP_X87_CERTIFICATES_COUNT
struct IVP_X87_Certificate_Count
{
    const char *place;
    unsigned long long calls, undecided, model; // undecided by the certificates; by IVP_X87_Careful too, so left to the model
};
extern IVP_X87_Certificate_Count ivp_x87_certificate_counts[256];
IVP_X87_Certificate_Count *ivp_x87_certificate_count(const char *place); // the place's entry, made when first asked for
void ivp_x87_certificate_differs(const char *place);                     // reports and aborts
#endif
#endif

template <class T>
struct IVP_X87_Vector // a result of three numbers
{
    T k[3];
};

// a * b of loaded values, before a sum that cancels most of it or that often ends at a tie
template <class Fp, class A, class B>
IVP_X87_FORCEINLINE auto ivp_x87_multiply_exactly(Fp &fp, const A &a, const B &b) { return fp.multiply(a, b); }
// a - b of loaded floats, near enough to each other that a double holds it
template <class Fp, class V>
IVP_X87_FORCEINLINE auto ivp_x87_exact_difference(Fp &fp, const V &a, const V &b) { return fp.subtract(a, b); }
#if IVP_X87_CERTIFICATES
template <bool Fused, class A, class B>
IVP_X87_FORCEINLINE auto ivp_x87_multiply_exactly(IVP_X87_Certified_As<Fused> &fp, const A &a, const B &b) { return fp.multiply_exactly(a, b); }
template <bool Fused, class V>
IVP_X87_FORCEINLINE double ivp_x87_exact_difference(IVP_X87_Certified_As<Fused> &fp, const V &a, const V &b) { return fp.exact_difference(a, b); }
#endif

// value stored as a double and loaded again, where only comparisons or a store as a float follow
template <class Fp, class V>
IVP_X87_FORCEINLINE auto ivp_x87_within_double(Fp &fp, const V &value) { return fp.round_double(value); }
// e to the value
template <class Fp, class V>
IVP_X87_FORCEINLINE auto ivp_x87_exponential(Fp &fp, const V &value) { return fp.exponential(value); }
#if IVP_X87_CERTIFICATES
template <bool Fused, class V>
IVP_X87_FORCEINLINE auto ivp_x87_within_double(IVP_X87_Certified_As<Fused> &fp, const V &value) { return fp.within_double(value); }
// e to the value within 2^-51 of itself, for sizes below 128: 2^n * e^r with r = value - n * ln 2 within 0.35 of 0, of whose
// series the terms after the 14th are below 2^-62. n * ln 2 is subtracted in two parts, the first one exactly; the
// roundings of r and of the sum, whose terms fall by three and more, stay below 3 * 2^-53.
inline double ivp_x87_exponential_near(double value)
{
    static const double inverse[15] = {1.0, 1.0, 1.0 / 2, 1.0 / 6, 1.0 / 24, 1.0 / 120, 1.0 / 720, 1.0 / 5040, 1.0 / 40320, 1.0 / 362880,
        1.0 / 3628800, 1.0 / 39916800, 1.0 / 479001600, 1.0 / 6227020800.0, 1.0 / 87178291200.0};
    const int n = static_cast<int>(value * 1.4426950408889634 + (value < 0 ? -0.5 : 0.5));
    const double r = (value - n * 6.93147180369123816490e-01) - n * 1.90821492927058770002e-10;
    double sum = inverse[14];
    for (int i = 13; i >= 0; --i) sum = sum * r + inverse[i];
    const uint64_t bits = static_cast<uint64_t>(1023 + n) << 52;
    double power;
    memcpy(&power, &bits, sizeof(power));
    return sum * power;
}
// The model multiplies by its log2(e), subtracts the integral part, and has f2xm1, a sum and a scaling: within
// 2^-63 * |value| + 2^-61 of the exponential, and with the above within 2^-50.
template <bool Fused, class V>
IVP_X87_FORCEINLINE IVP_X87_Pair ivp_x87_exponential(IVP_X87_Certified_As<Fused> &fp, const V &value)
{
    const IVP_X87_Pair exponent = IVP_X87_Certified_As<Fused>::pair(value);
    const double beside = (exponent.lo < 0 ? -exponent.lo : exponent.lo) + exponent.error;
    IVP_X87_Pair result = {1, 0, 0};
    if (!(exponent.hi < 128 && exponent.hi > -128 && beside < 1.0 / 1048576.0))
    {
        fp.give_up();
        return result;
    }
    result.hi = ivp_x87_exponential_near(exponent.hi);
    result.error = result.hi * (1.0 / 1125899906842624.0 + 1.01 * beside);
    return result;
}
IVP_X87_FORCEINLINE IVP_X87_Near ivp_x87_exponential(IVP_X87_Quick &fp, const IVP_X87_Near &value)
{
    IVP_X87_Near result = {1, 0};
    if (!(value.hi < 128 && value.hi > -128 && value.error < 1.0 / 1048576.0))
    {
        fp.give_up();
        return result;
    }
    result.hi = ivp_x87_exponential_near(value.hi);
    result.error = result.hi * (1.0 / 1125899906842624.0 + 1.01 * value.error);
    return result;
}
#endif

// value in the type that holds any extended value: for a variable that is assigned more than once
template <class Fp, class V>
IVP_X87_FORCEINLINE V ivp_x87_wide(Fp &, const V &value) { return value; }
#if IVP_X87_CERTIFICATES
template <bool Fused, class V>
IVP_X87_FORCEINLINE IVP_X87_Pair ivp_x87_wide(IVP_X87_Certified_As<Fused> &, const V &value) { return IVP_X87_Certified_As<Fused>::pair(value); }
#endif
// The original's dot product of two points, (z z + y y) + x x, and square length, (x x + y y) + z z.
template <class Fp, class A, class B>
IVP_X87_FORCEINLINE auto ivp_x87_point_dot(Fp &fp, const A &a, const B &b)
{
    return ivp_x87_dot3(fp, fp.load(a.k[2]), fp.load(b.k[2]), fp.load(a.k[1]), fp.load(b.k[1]), fp.load(a.k[0]), fp.load(b.k[0]));
}
template <class Fp, class A>
IVP_X87_FORCEINLINE auto ivp_x87_point_square(Fp &fp, const A &a)
{
    const auto x = fp.load(a.k[0]), y = fp.load(a.k[1]), z = fp.load(a.k[2]);
    return ivp_x87_dot3(fp, x, x, y, y, z, z);
}
// The original's compare and test of C0: a < b, or unordered.
template <class Fp, class A, class B>
IVP_X87_FORCEINLINE bool ivp_x87_below(Fp &fp, const A &a, const B &b)
{
    const IVP_X87_Arithmetic::Relation relation = fp.compare(a, b);
    return relation == IVP_X87_Arithmetic::LESS || relation == IVP_X87_Arithmetic::UNORDERED;
}

template <class Fp, class V>
IVP_X87_FORCEINLINE void ivp_x87_store(Fp &fp, const V &value, float *to) { *to = fp.store_float(value); }
template <class Fp, class V>
IVP_X87_FORCEINLINE void ivp_x87_store(Fp &fp, const V &value, double *to) { *to = fp.store_double(value); }

// What holds any extended value of an arithmetic: for functions that return one of several.
template <class Fp>
struct IVP_X87_Wide
{
    typedef IVP_U_Float80 type;
    static IVP_X87_FORCEINLINE type from(const IVP_U_Float80 &value) { return value; }
};
#if IVP_X87_CERTIFICATES
template <bool Fused>
struct IVP_X87_Wide<IVP_X87_Certified_As<Fused> >
{
    typedef IVP_X87_Pair type;
    static IVP_X87_FORCEINLINE type from(double value) { return IVP_X87_Certified_As<Fused>::pair(value); }
};
template <>
struct IVP_X87_Wide<IVP_X87_Quick>
{
    typedef IVP_X87_Near type;
    static IVP_X87_FORCEINLINE type from(const IVP_X87_Near &value) { return value; }
};
template <bool Fused>
struct IVP_X87_Wide<IVP_X87_Careful_As<Fused> >
{
    typedef IVP_X87_Value type;
    static IVP_X87_FORCEINLINE type from(const IVP_X87_Value &value) { return value; }
};
#endif

// (a0 * b0 + a1 * b1) + a2 * b2
template <class Fp, class A, class B>
IVP_X87_FORCEINLINE auto ivp_x87_dot3(Fp &fp, const A &a0, const B &b0, const A &a1, const B &b1, const A &a2, const B &b2)
{
    return fp.add(fp.add(fp.multiply(a0, b0), fp.multiply(a1, b1)), fp.multiply(a2, b2));
}
#if IVP_X87_CERTIFICATES
template <bool Fused>
IVP_X87_FORCEINLINE auto ivp_x87_dot3(IVP_X87_Certified_As<Fused> &fp, double a0, double b0, double a1, double b1, double a2, double b2)
{
    return fp.dot3(a0, b0, a1, b1, a2, b2);
}
template <bool Fused>
IVP_X87_FORCEINLINE auto ivp_x87_dot3(IVP_X87_Certified_As<Fused> &fp, double a0, float b0, double a1, float b1, double a2, float b2)
{
    return fp.dot3(a0, b0, a1, b1, a2, b2);
}
template <bool Fused>
IVP_X87_FORCEINLINE auto ivp_x87_dot3(IVP_X87_Certified_As<Fused> &fp, float a0, double b0, float a1, double b1, float a2, double b2)
{
    return fp.dot3(b0, a0, b1, a1, b2, a2);
}
#endif

// The same of loaded values whose products and sums often end at a tie of doubles: every step is followed exactly.
template <class Fp, class A, class B>
IVP_X87_FORCEINLINE auto ivp_x87_dot3_exactly(Fp &fp, const A &a0, const B &b0, const A &a1, const B &b1, const A &a2, const B &b2)
{
    return fp.add(fp.add(ivp_x87_multiply_exactly(fp, a0, b0), ivp_x87_multiply_exactly(fp, a1, b1)), ivp_x87_multiply_exactly(fp, a2, b2));
}

// A component of a quaternion product, of loaded doubles: ((a0 * b0 + a1 * b1) + a2 * b2) - a3 * b3, or with Real
// ((a0 * b0 - a1 * b1) - a2 * b2) - a3 * b3.
template <bool Real, class Fp, class V>
IVP_X87_FORCEINLINE auto ivp_x87_quat_sum(Fp &fp, const V &a0, const V &b0, const V &a1, const V &b1, const V &a2, const V &b2,
    const V &a3, const V &b3)
{
    const auto first = fp.multiply(a0, b0), second = fp.multiply(a1, b1), third = fp.multiply(a2, b2), last = fp.multiply(a3, b3);
    return fp.subtract(Real ? fp.subtract(fp.subtract(first, second), third) : fp.add(fp.add(first, second), third), last);
}
#if IVP_X87_CERTIFICATES
template <bool Real, bool Fused>
IVP_X87_FORCEINLINE auto ivp_x87_quat_sum(IVP_X87_Certified_As<Fused> &fp, const double &a0, const double &b0, const double &a1,
    const double &b1, const double &a2, const double &b2, const double &a3, const double &b3)
{
    return fp.dot4(a0, b0, Real ? -a1 : a1, b1, Real ? -a2 : a2, b2, -a3, b3);
}
#endif

// The model alone: a place where the certificates gave up.
template <class Result, class Sequence>
IVP_X87_NOINLINE Result ivp_x87_evaluate_model(const Sequence &sequence)
{
    IVP_X87_Arithmetic fp(IVP_X87_Control::current());
    Result result = Result();
    sequence(fp, result);
    return result;
}

#if IVP_X87_CERTIFICATES
// COUNT and CHECK: an answer, and whether the certificates gave it
template <class Result, class Sequence>
IVP_X87_FORCEINLINE void ivp_x87_certificate_seen(const char *place, const Sequence &sequence, const Result &result, bool decided)
{
    (void)place, (void)sequence, (void)result, (void)decided;
#if IVP_X87_CERTIFICATES >= IVP_X87_CERTIFICATES_COUNT
    static IVP_X87_Certificate_Count *const count = ivp_x87_certificate_count(place);
    ++count->calls;
    count->undecided += !decided;
#endif
#if IVP_X87_CERTIFICATES == IVP_X87_CERTIFICATES_CHECK
    const Result model = ivp_x87_evaluate_model<Result>(sequence);
    if (decided && memcmp(&result, &model, sizeof(Result))) ivp_x87_certificate_differs(place);
#endif
}
#endif

#if IVP_X87_FUSED_BY_PROCESSOR && IVP_X87_CERTIFICATES
// Functions of their own: their caller then holds a call and not the sequence twice, and with GCC and Clang every fused
// operation is in a function of this name (or in ivu_x87_rows.cxx), which the server's build checks.
template <class Result, class Sequence>
IVP_X87_NOINLINE IVP_X87_FUSED_TARGET bool ivp_x87_evaluate_fused(const Sequence &sequence, Result &result)
{
    IVP_X87_Certified_Fused fp;
    sequence(fp, result);
    return fp.decided();
}
template <class Result, class Sequence>
IVP_X87_NOINLINE bool ivp_x87_evaluate_split(const Sequence &sequence, Result &result)
{
    IVP_X87_Certified fp;
    sequence(fp, result);
    return fp.decided();
}
#endif
#if IVP_X87_CERTIFICATES
#if IVP_X87_FUSED_BY_PROCESSOR
#define IVP_X87_CAREFUL_TARGET IVP_X87_FUSED_TARGET
#else
#define IVP_X87_CAREFUL_TARGET
#endif
template <class Result, class Sequence>
IVP_X87_NOINLINE IVP_X87_CAREFUL_TARGET bool ivp_x87_evaluate_fused_carefully(const Sequence &sequence, Result &result)
{
    IVP_X87_Careful fp;
    sequence(fp, result);
    return fp.decided();
}
#endif
// What the certificates left undecided: IVP_X87_Careful, where the processor has the fused operation, then the model.
template <class Result, class Sequence>
IVP_X87_NOINLINE Result ivp_x87_evaluate_undecided(const char *place, const Sequence &sequence)
{
    (void)place;
#if IVP_X87_CERTIFICATES
#if IVP_X87_FUSED_BY_PROCESSOR
    if (ivp_x87_processor_fuses)
#endif
    {
        Result result = Result();
        const bool decided = ivp_x87_evaluate_fused_carefully<Result>(sequence, result);
#if IVP_X87_CERTIFICATES >= IVP_X87_CERTIFICATES_COUNT
        ivp_x87_certificate_count(place)->model += !decided;
#endif
#if IVP_X87_CERTIFICATES == IVP_X87_CERTIFICATES_CHECK
        const Result model = ivp_x87_evaluate_model<Result>(sequence);
        if (decided && memcmp(&result, &model, sizeof(Result))) ivp_x87_certificate_differs(place);
#endif
        if (decided) return result;
    }
#endif
    return ivp_x87_evaluate_model<Result>(sequence);
}

// Runs `sequence`, a function of (auto &fp, Result &result) that writes nothing but `result`, and returns the result the
// model gives. Result is a plain struct without padding (the check compares bytes).
template <class Result, class Sequence>
IVP_X87_FORCEINLINE Result ivp_x87_evaluate(const char *place, const Sequence &sequence)
{
    (void)place;
#if IVP_X87_CERTIFICATES
    if (IVP_X87_Control::is_extended_nearest())
    {
        Result result = Result();
#if IVP_X87_FUSED_BY_PROCESSOR
        const bool decided = ivp_x87_processor_fuses ? ivp_x87_evaluate_fused<Result>(sequence, result) :
            ivp_x87_evaluate_split<Result>(sequence, result);
#else
        IVP_X87_Certified fp;
        sequence(fp, result);
        const bool decided = fp.decided();
#endif
        ivp_x87_certificate_seen<Result>(place, sequence, result, decided);
        return decided ? result : ivp_x87_evaluate_undecided<Result>(place, sequence);
    }
#endif
    return ivp_x87_evaluate_model<Result>(sequence);
}

// ivp_x87_evaluate for a sequence that stores floats, or mostly ends at a comparison.
#if IVP_X87_CERTIFICATES
template <class Result, class Sequence>
IVP_X87_NOINLINE Result ivp_x87_evaluate_after_quick(const char *place, const Sequence &sequence) { return ivp_x87_evaluate<Result>(place, sequence); }
#endif
template <class Result, class Sequence>
IVP_X87_FORCEINLINE Result ivp_x87_evaluate_quick(const char *place, const Sequence &sequence)
{
#if IVP_X87_CERTIFICATES
    if (IVP_X87_Control::is_extended_nearest())
    {
        Result result = Result();
        IVP_X87_Quick fp;
        sequence(fp, result);
        if (!fp.decided()) return ivp_x87_evaluate_after_quick<Result>(place, sequence);
        ivp_x87_certificate_seen<Result>(place, sequence, result, true);
        return result;
    }
#endif
    return ivp_x87_evaluate<Result>(place, sequence);
}

// to[i] = element(fp, common, i), stored as a double, for i = 0 ... size - 1 in this order; `common` is the extended value
// that shared(fp) gives, the same for the whole row. Every element is decided, or left to the model, by itself.
// element reads the row that it writes at most at i.
template <class Shared, class Element>
IVP_X87_FORCEINLINE void ivp_x87_evaluate_row(const char *place, double *to, int size, const Shared &shared, const Element &element)
{
    (void)place;
#if IVP_X87_CERTIFICATES
    IVP_X87_Certified row;
    const auto certified_common = shared(row);
    if (row.decided() && IVP_X87_Control::is_extended_nearest())
    {
        for (int i = 0; i < size; ++i)
        {
            IVP_X87_Certified fp;
            double value = fp.store_double(element(fp, certified_common, i));
            const auto alone = [&](auto &other, double &result) { result = other.store_double(element(other, shared(other), i)); };
            ivp_x87_certificate_seen<double>(place, alone, value, fp.decided());
            if (!fp.decided()) value = ivp_x87_evaluate_undecided<double>(place, alone);
            to[i] = value;
        }
        return;
    }
#endif
    IVP_X87_Arithmetic fp(IVP_X87_Control::current());
    const IVP_U_Float80 common = shared(fp);
    for (int i = 0; i < size; ++i) to[i] = fp.store_double(element(fp, common, i));
}
// Points and matrices, one lane an axis: ivu_x87_rows.cxx, on processors with AVX2 and FMA. Each returns whether all it
// wrote is certain.
#if IVP_X87_CERTIFICATES && (defined(_M_X64) || defined(__x86_64__))
#define IVP_X87_POINT_LANES 1
bool ivp_x87_direction_lanes(const double *const rows[3], bool inverse, const double *point, double *out);
bool ivp_x87_direction_lanes(const double *const rows[3], bool inverse, const float *point, float *out);
bool ivp_x87_inverse_position_lanes(const double *const rows[3], const double *origin, const double *point, double *out);
bool ivp_x87_inverse_position_lanes(const double *const rows[3], const double *origin, const double *point, float *out);
bool ivp_x87_inverse_position_lanes(const double *const rows[3], const double *origin, const float *point, double *out);
bool ivp_x87_inverse_position_lanes(const double *const rows[3], const double *origin, const float *point, float *out);
bool ivp_x87_position_lanes(const double *const rows[3], const double *origin, const double *point, bool first_sum, double *out);
bool ivp_x87_cross_product_lanes(const double *a, const double *b, double *out);
bool ivp_x87_quat_matrix_lanes(const double *quat, double out[3][3]);
bool ivp_x87_quat_cosine_lanes(const double *from, const double *to, double limit, double *value, float *sign, int32_t *below);
bool ivp_x87_quat_between_lanes(const double *from, const double *to, double time, float sign, double *out);
bool ivp_x87_triangle_normal_lanes(const float *p0, const float *p1, const float *p2, double *out);
bool ivp_x87_s_values_lanes(const float *p0, const float *p1, const double *point, float *out);
bool ivp_x87_qr_values_lanes(const float *tp, const float *next, const float *prev, const double *point, float *out);
bool ivp_x87_surface_speed_lanes(const double *const rows[3], const float *rotation, const float *point, const float *center, float *out);
// by * (time - since) + start
bool ivp_x87_multiple_lanes(const double *by, double time, double since, const double *start, double *out);
bool ivp_x87_multiple_lanes(const float *by, double time, double since, const double *start, double *out);
bool ivp_x87_multiple_lanes(const float *by, double time, double since, const float *start, float *out);
// this one: a bit for every row
unsigned ivp_x87_matrix_product_lanes(const double factors[3][3], const double *const rows[3], bool transposed, double out[3][3]);
#endif
// ivp_x87_evaluate for a sequence that has such a form: lanes(result) runs it.
template <class Result, class Lanes, class Sequence>
IVP_X87_FORCEINLINE Result ivp_x87_evaluate_lanes(const char *place, const Lanes &lanes, const Sequence &sequence)
{
    (void)lanes;
#if IVP_X87_POINT_LANES
    if (ivp_x87_processor_fuses && IVP_X87_Control::is_extended_nearest())
    {
        Result result;
        const bool decided = lanes(result);
        ivp_x87_certificate_seen<Result>(place, sequence, result, decided);
        return decided ? result : ivp_x87_evaluate_undecided<Result>(place, sequence);
    }
#endif
    return ivp_x87_evaluate<Result>(place, sequence);
}
#if IVP_X87_POINT_LANES
#define IVP_X87_LANES_CALL(call) [&](auto &out) { return call; }
#else
#define IVP_X87_LANES_CALL(call) 0
#endif

// out = the inverse of the placement (rows, origin) times point: the offsets stay extended, each axis sums the rows from
// the last one and is stored once.
template <class Out, class In>
inline IVP_X87_Vector<Out> ivp_x87_inverse_position(const char *place, const double *row0, const double *row1, const double *row2,
    const double *origin, const In *point)
{
    const double *const rows[3] = {row0, row1, row2};
    return ivp_x87_evaluate_lanes<IVP_X87_Vector<Out> >(place, IVP_X87_LANES_CALL(ivp_x87_inverse_position_lanes(rows, origin, point, out.k)),
        [&](auto &fp, IVP_X87_Vector<Out> &out) {
            const auto x = fp.subtract(fp.load(point[0]), fp.load(origin[0]));
            const auto y = fp.subtract(fp.load(point[1]), fp.load(origin[1]));
            const auto z = fp.subtract(fp.load(point[2]), fp.load(origin[2]));
            for (int axis = 0; axis < 3; ++axis)
                ivp_x87_store(fp, ivp_x87_dot3(fp, fp.load(row2[axis]), z, fp.load(row1[axis]), y, fp.load(row0[axis]), x), &out.k[axis]);
        });
}

// ivu_x87_rows.cxx has these, several elements at a time where the processor can.
// to[i] = factor * from[i] + to[i]
void ivp_x87_add_multiple_row(double *to, const double *from, double factor, int size);
// The same where most of the sums cancel, as in an elimination: the products are the model's own.
void ivp_x87_eliminate_row(double *to, const double *from, double factor, int size);
// row[i] = (1 / divisor) * row[i], the reciprocal extended
void ivp_x87_multiply_row_by_reciprocal(double *row, double divisor, int size);
// The same one element at a time.
inline void ivp_x87_add_multiple_row_scalar(double *to, const double *from, double factor, int size)
{
    ivp_x87_evaluate_row("row plus multiple", to, size, [&](auto &fp) { return fp.load(factor); },
        [&](auto &fp, const auto &loaded, int i) { return fp.add(fp.multiply(loaded, fp.load(from[i])), fp.load(to[i])); });
}
inline void ivp_x87_multiply_row_by_reciprocal_scalar(double *row, double divisor, int size)
{
    ivp_x87_evaluate_row("row times reciprocal", row, size, [&](auto &fp) { return fp.divide(fp.load(1.0), fp.load(divisor)); },
        [&](auto &fp, const auto &reciprocal, int i) { return fp.multiply(reciprocal, fp.load(row[i])); });
}

// The same for a sequence, a function of (auto &fp), whose value a function returns as a double: 32-bit x86 may return
// the model's extended value in ST0 unrounded (IVP_X87_Arithmetic::return_double).
template <class Sequence>
IVP_X87_FORCEINLINE double ivp_x87_evaluate_returned(const char *place, const Sequence &sequence)
{
#if IVP_X87_CERTIFICATES
    return ivp_x87_evaluate<double>(place, [&](auto &fp, double &result) { result = fp.store_double(sequence(fp)); });
#else
    (void)place;
    IVP_X87_Arithmetic fp(IVP_X87_Control::current());
    return fp.return_double(sequence(fp));
#endif
}

#endif

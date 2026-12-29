#ifndef IVP_U_X87_ROUNDED_INCLUDED
#define IVP_U_X87_ROUNDED_INCLUDED

#include <ivu_x87_certified.hxx>

#if IVP_X87_CERTIFICATES
// Second pass for ambiguous private stores. Each accepted pair represents
// the model register exactly. Keep the order of the original expression,
// including the rounding of every addition before cancellation.
class IVP_Rounded
{
public:
    typedef x87_cert_pair_t Register;

private:
    bool valid;

    // Stay clear of underflow in residuals and of overflow in products.
    void check(double x)
    {
        valid &= fabs(x) < 2.5822498780869086e120 && (x == 0 || fabs(x) >= 3.8725919148493183e-121);
    }

    // As in libx87's rounded product, hi is an even number of units.
    // Rounding lo against a shift of 1.5 * 2^52 units therefore breaks
    // ties to even. At a binade boundary use the spacing on lo's side.
    IVP_CERT_INLINE Register rounded(double hi, double lo, double error)
    {
        check(hi);
        if (hi == 0)
        {
            valid &= lo == 0 && error == 0;
            return pair(hi);
        }
        uint64_t bits;
        memcpy(&bits, &hi, sizeof(bits));
        const bool below = (bits << 12) == 0 && (hi < 0 ? lo >= 0 : lo <= 0);
        bits &= UINT64_C(0x7ff0000000000000);
        double power;
        memcpy(&power, &bits, sizeof(power));
        const double step = power * (below ? 1.5 / 4096 : 1.5 / 2048);
        const double rest = (lo + step) - step;
        if (error != 0)
        {
            const double half = power * (below ? 0.5 : 1.0) / 18446744073709551616.0;
            valid &= fabs(lo - rest) + error < half;
        }
        return x87_cert_pair_make(hi, rest);
    }

    // The correction is within 2^-53 of the leading result. Its products
    // and additions lose less than 2^-100 of the result, including the
    // omitted terms of the quotient and square root corrections.
    IVP_CERT_INLINE Register corrected(double high, double correction)
    {
        const Register sum = x87_cert_two_sum(high, correction);
        return rounded(correction == 0 ? high : sum.hi, sum.lo,
                       fabs(high) / 1267650600228229401496703205376.0);
    }

public:
    IVP_Rounded() : valid(true) {}
    bool decided() const { return valid; }
    static Register pair(double a) { return x87_cert_pair_make(a, 0); }
    static Register negate(Register a) { return x87_cert_pair_make(-a.hi, -a.lo); }
    double load(double a) { check(a); return a; }
    float load(float a) { check(a); return a; }
    double load(int a) { return a; }
    void give_up() { valid = false; }

    Register product(double a, double b)
    {
        const x87_cert_dd_t exact = x87_cert_dd_mul_f64_rounded(a, b);
        valid &= exact.err == 0;
        return x87_cert_pair_make(exact.hi, exact.lo);
    }

    IVP_CERT_INLINE Register add(Register a, Register b)
    {
        const Register sum = x87_cert_two_sum(a.hi, b.hi);
        if (a.lo == 0 && b.lo == 0) return rounded(sum.hi, sum.lo, 0);
        const Register low = x87_cert_two_sum(a.lo, b.lo);
        const Register part = x87_cert_two_sum(sum.lo, low.hi);
        const Register total = x87_cert_two_sum(sum.hi, part.hi);
        // Adding a zero residual to -0 would lose the sign.
        return rounded(part.hi == 0 ? sum.hi : total.hi, total.lo,
                       fabs(low.lo) + fabs(part.lo));
    }

    Register add(double a, double b) { return add(pair(a), pair(b)); }
    Register add(Register a, double b) { return add(a, pair(b)); }
    Register subtract(Register a, Register b) { return add(a, negate(b)); }
    Register absolute(Register a) { return a.hi == 0 ? pair(0) : a.hi < 0 ? negate(a) : a; }
    IVP_X87_Arithmetic::Relation compare(Register a, Register b)
    {
        const double d = subtract(a, b).hi;
        return d < 0 ? IVP_X87_Arithmetic::LESS : d > 0 ? IVP_X87_Arithmetic::GREATER : IVP_X87_Arithmetic::EQUAL;
    }

    double multiply(float a, float b) { return double(a) * b; }
    Register multiply(double a, double b) { return product(a, b); }
    Register multiply(float a, double b) { return product(a, b); }
    Register multiply(double a, float b) { return product(a, b); }
    Register multiply(Register a, double b) { return multiply(a, pair(b)); }
    Register multiply(double a, Register b) { return multiply(pair(a), b); }
    Register multiply(Register a, Register b)
    {
        const Register p = IVP_X87_Certified::exact_product(a.hi, b.hi);
        if (a.lo == 0 && b.lo == 0) return rounded(p.hi, p.lo, 0);
        return corrected(p.hi, p.lo + (a.hi * b.lo + a.lo * b.hi) + a.lo * b.lo);
    }
    Register divide(Register a, Register b)
    {
        if (b.hi == 0) { give_up(); return pair(0); }
        const double q = a.hi / b.hi;
        check(q);
        const Register p = IVP_X87_Certified::exact_product(q, b.hi);
        return corrected(q, ((((a.hi - p.hi) - p.lo) + a.lo) - q * b.lo) / b.hi);
    }
    Register square_root(Register a)
    {
        if (!(a.hi > 0))
        {
            valid &= a.hi == 0;
            return a;
        }
        const double root = sqrt(a.hi);
        const Register p = IVP_X87_Certified::exact_product(root, root);
        return corrected(root, (((a.hi - p.hi) - p.lo) + a.lo) * (0.5 / root));
    }

    // Round to an odd double on the way to binary32. A midpoint between
    // floats is even in binary64. Keep the side selected by the low part.
    float store_float(Register a) const
    {
        uint64_t bits;
        memcpy(&bits, &a.hi, sizeof(bits));
        if (a.lo != 0 && (bits & 1) == 0)
            bits += (a.lo < 0) == (a.hi < 0) ? 1 : ~UINT64_C(0);
        double odd;
        memcpy(&odd, &bits, sizeof(odd));
        return static_cast<float>(odd);
    }

    Register inverse_root(Register square, int steps)
    {
        if (!(square.hi > 0)) { give_up(); return pair(0); }
        uint64_t bits;
        const double input = store_double(square);
        memcpy(&bits, &input, sizeof(bits));
        bits = uint64_t(((0x7ff00000u - uint32_t(bits >> 32)) >> 1) + 0x1ff00000u) << 32;
        double seed;
        memcpy(&seed, &bits, sizeof(seed));
        Register x = pair(load(seed));
        const Register half = pair(0.5), h = multiply(square, half);
        // The first product is (h*x)*x. Later iterations square x first.
        const int count = 2 + (steps > 0) + (steps > 1) + (steps > 2);
        for (int j = 0; j < count; ++j)
        {
            const Register p = j == 0 ? multiply(multiply(h, x), x) : multiply(multiply(x, x), h);
            x = multiply(x, add(pair(1), subtract(half, p)));
        }
        return x;
    }

    // For a rotation outside the short-angle interval, use libx87 for
    // just the sine. A 64-bit significand splits exactly at the binary64
    // store. Preserve a signed zero and reject a lost leading component.
    Register sine(Register a)
    {
        if (!valid) return a;
        IVP_X87_Arithmetic model;
        const IVP_U_Float80 input = a.lo == 0 ? model.load(a.hi)
            : model.add(model.load(a.hi), model.load(a.lo));
        const IVP_U_Float80 value = model.sine(input);
        const double hi = model.store_double(value);
        check(hi);
        valid &= hi != 0 || value.get_significand() == 0;
        return x87_cert_pair_make(hi, model.store_double(model.subtract(value, model.load(hi))));
    }
    Register exponential(Register a) { give_up(); return a; }
    Register arctangent(Register a, Register) { give_up(); return a; }
    int truncate_int(Register) { give_up(); return 0; }

    double store_double(Register a) const { return a.lo == 0 ? a.hi : a.hi + a.lo; }
};
#endif
#endif

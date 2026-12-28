// Every accepted store must agree with the general libx87 model. Compare
// intermediate bounds too, since final rounding can hide an incorrect bound.
#include <ivu_float.hxx>
#include <ivu_x87_certified.hxx>
#include <ivu_x87_rounded.hxx>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>

namespace
{
struct Corpus
{
    int failures = 0;
    uint64_t state = 0x9e3779b97f4a7c15ull;

    uint64_t next()
    {
        uint64_t z = (state += 0x9e3779b97f4a7c15ull);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
        return z ^ (z >> 31);
    }

    double random_double(int bits, int span) // `bits` significant bits, exponents within +- span
    {
        const uint64_t mantissa = (next() >> 11) & ~((1ull << (53 - bits)) - 1);
        return ldexp(static_cast<double>(mantissa | (1ull << 52)), static_cast<int>(next() % (2 * span + 1)) - span - 52)
            * (next() & 1 ? 1 : -1);
    }

    double special()
    {
        static const double values[] = {0.0, -0.0, 1.0, -1.0, 0.5, 1e-300, 4.9e-324, -1e300, 1.7e308, 1e-38, 1e-45, 3.5e38,
            1.3292279957849159e36, 7.52316384526264e-37, std::numeric_limits<double>::infinity(),
            -std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN(),
            std::numeric_limits<double>::signaling_NaN()};
        return values[next() % (sizeof(values) / sizeof(values[0]))];
    }

    struct Input
    {
        double d[8];
        float f[8];
    };

    enum Kind { ORDINARY, FEW_BITS, WIDE, CANCELLING, TIES, SPECIAL, TINY, POWERS, KINDS };
    const char *kind_names[KINDS] = {"ordinary", "few bits", "wide", "cancelling", "ties", "special", "tiny", "powers"};

    Input input(Kind kind)
    {
        Input in;
        for (int i = 0; i < 8; ++i)
            in.d[i] = kind == WIDE ? random_double(53, 60) : kind == FEW_BITS ? random_double(1 + next() % 30, 3) : random_double(53, 3);
        if (kind == CANCELLING || kind == TINY) // d0 * d1 + d2 * d3 and d4 - d5 lose most of their bits
        {
            in.d[2] = -in.d[0] * (1 + ldexp(static_cast<double>(next() % 9) - 4, -52 + static_cast<int>(next() % 40)));
            in.d[3] = in.d[1] * (1 + ldexp(static_cast<double>(next() % 9) - 4, -52));
            in.d[5] = in.d[4] * (1 + ldexp(static_cast<double>(next() % 9) - 4, -52));
            if (next() % 8 == 0) // the two products differ by less than the model's rounding of either
            {
                const double little = ldexp(1.0, -33 - static_cast<int>(next() % 8));
                in.d[0] = random_double(10, 3);
                in.d[1] = random_double(10, 3);
                in.d[2] = -in.d[0] * (1 + little);
                in.d[3] = in.d[1] * (1 - little);
            }
        }
        if (kind == TIES) // d4 + d5 at, or a little beside, the middle of two doubles; d6 + d7 the same for floats
        {
            int exponent;
            frexp(in.d[4], &exponent);
            const double beside = 1 + ldexp(static_cast<double>(next() % 5) - 2, -static_cast<int>(8 + next() % 45));
            in.d[5] = ldexp(beside, exponent - 54) * (next() & 1 ? 1 : -1);
            in.d[6] = static_cast<float>(in.d[6]);
            frexp(in.d[6], &exponent);
            in.d[7] = ldexp(beside, exponent - 25) * (next() & 1 ? 1 : -1);
            in.d[1] = in.d[3] = 1; // d0 * d1 is d0 itself, exactly
            if (next() % 4 == 0) // d0 * d1 + d2 * d3 is the middle of two floats but for a bit that the model's 64 lose; d5 is that middle
            {
                const int low = 42 + next() % 10, side = next() & 1 ? 1 : -1;
                in.d[0] = 1 + ldexp(1.0, -24);
                in.d[1] = 1 + ldexp(side, -low);
                in.d[2] = -side;
                in.d[3] = ldexp(1.0, -low);
                in.d[4] = in.d[6] = 0;
                in.d[5] = next() & 1 ? in.d[0] : in.d[5];
            }
        }
        if (kind == POWERS) // factors a few units beside a power of two: products just below one, sums that cancel to a unit
            for (int i = 0; i < 8; ++i)
                in.d[i] = ldexp(1 + ldexp(static_cast<double>(next() % 5) - 2, -static_cast<int>(20 + next() % 34)),
                    next() % 4 ? static_cast<int>(next() % 3) : static_cast<int>(next() % 141) - 70) * (next() & 1 ? 1 : -1);
        if (kind == TINY) // near the smallest numbers that are loaded, some below
        {
            const int scale[4] = {static_cast<int>(next() % 100), static_cast<int>(next() % 100), static_cast<int>(next() % 100),
                static_cast<int>(next() % 100)};
            for (int i = 0; i < 8; ++i) in.d[i] = ldexp(in.d[i], -100 - scale[i < 4 ? i % 2 : i / 2]);
        }
        if (kind == SPECIAL)
            for (int i = 0; i < 8; ++i)
                if (next() % 3 == 0) in.d[i] = special();
        for (int i = 0; i < 8; ++i) in.f[i] = static_cast<float>(in.d[i]);
        return in;
    }

    struct Output
    {
        double d[4];
        float f[4];
        int64_t relation[2];
    };

    struct Sums
    {
        static const char *name() { return "sums of products"; }
        template <class Fp> void operator()(Fp &fp, const Input &in, Output &out) const
        {
            const auto a = fp.multiply(fp.load(in.d[0]), fp.load(in.d[1])), b = fp.multiply(fp.load(in.d[2]), fp.load(in.d[3]));
            const auto c = fp.multiply(fp.load(in.f[4]), fp.load(in.d[5]));
            const auto sum = fp.add(fp.add(a, b), c);
            out.d[0] = fp.store_double(sum);
            out.f[0] = fp.store_float(sum);
            out.d[1] = fp.store_double(fp.subtract(a, b));
            out.d[2] = fp.store_double(fp.multiply(sum, fp.subtract(b, c)));
            out.relation[0] = fp.compare(sum, a);
        }
    };
    struct Exact_Ties
    {
        static const char *name() { return "sum of three"; }
        template <class Fp> void operator()(Fp &fp, const Input &in, Output &out) const
        {
            const auto sum = fp.add(fp.add(fp.load(in.d[4]), fp.load(in.d[5])), fp.multiply(fp.load(in.d[4]), fp.load(in.f[1])));
            out.d[0] = fp.store_double(sum);
            out.d[1] = fp.store_double(fp.absolute(fp.negate(sum)));
            out.d[2] = fp.store_double(fp.add(fp.multiply(fp.load(in.d[4]), fp.load(in.d[1])), fp.multiply(fp.load(in.d[5]), fp.load(in.d[3]))));
        }
    };
    struct Quotient
    {
        static const char *name() { return "quotient"; }
        template <class Fp> void operator()(Fp &fp, const Input &in, Output &out) const
        {
            const auto above = fp.add(fp.multiply(fp.load(in.d[0]), fp.load(in.d[1])), fp.load(in.d[2]));
            const auto below = fp.add(fp.multiply(fp.load(in.f[4]), fp.load(in.f[5])), fp.load(in.f[6]));
            out.d[0] = fp.store_double(fp.divide(above, below));
            out.d[1] = fp.store_double(fp.divide(fp.load(in.d[0]), fp.load(in.d[1])));
            out.f[0] = fp.store_float(fp.divide(fp.load(1.0), below));
        }
    };
    struct Root
    {
        static const char *name() { return "square root"; }
        template <class Fp> void operator()(Fp &fp, const Input &in, Output &out) const
        {
            const auto square = fp.add(fp.multiply(fp.load(in.d[0]), fp.load(in.d[0])), fp.multiply(fp.load(in.f[1]), fp.load(in.f[1])));
            const auto root = fp.square_root(square);
            out.d[0] = fp.store_double(root);
            out.d[1] = fp.store_double(fp.square_root(fp.absolute(fp.load(in.d[2]))));
            out.f[0] = fp.store_float(fp.multiply(root, fp.load(in.f[3])));
        }
    };
    template <class Fast, class Sequence>
    void run_as(const char *way, int cases, double least)
    {
        std::printf("%-24s%s", Sequence::name(), way);
        for (int kind = 0; kind < KINDS; ++kind)
        {
            int decided = 0;
            for (int i = 0; i < cases; ++i)
            {
                const Input in = input(static_cast<Kind>(kind));
                Output certified = Output(), model = Output();
                Fast fast;
                Sequence()(fast, in, certified);
                if (!fast.decided()) continue;
                ++decided;
                IVP_X87_Arithmetic fp;
                Sequence()(fp, in, model);
                if (!memcmp(&certified, &model, sizeof(Output))) continue;
                if (++failures > 10) continue;
                std::printf("\nmismatch (%s):", kind_names[kind]);
                for (int j = 0; j < 8; ++j) std::printf(" %a", in.d[j]);
                for (int j = 0; j < 4; ++j) std::printf("\n  %a %a  %a %a", certified.d[j], model.d[j], certified.f[j], model.f[j]);
                std::printf("\n");
            }
            std::printf(" %s %.2f%%", kind_names[kind], 100.0 * decided / cases);
            if (kind == ORDINARY && decided < cases * (least / 100))
            {
                ++failures;
                std::printf(" (too few)");
            }
        }
        std::printf("\n");
    }

    // How far the model is from hi + lo, against the bound: a wrong derivation shows here long before a store goes wrong.
    // `inside` is what the model's closing rounding cannot explain, in units of 2^-64 of the result.
    struct Distance
    {
        double worst, inside;
        void look(const IVP_X87_Certified &fp, const IVP_X87_Pair &certified, const IVP_U_Float80 &model)
        {
            if (!fp.decided() || certified.hi == 0) return;
            const int scale = (model.get_sign_exponent() & 0x7fff) - 16383 - 63;
            const double sign = model.get_sign_exponent() & 0x8000 ? -1 : 1,
                high = ldexp(sign * static_cast<double>(model.get_significand() >> 32), scale + 32),
                low = ldexp(sign * static_cast<double>(model.get_significand() & 0xffffffffu), scale);
            const double distance = fabs(((high - certified.hi) + low) - certified.lo);
            worst = fmax(worst, distance / certified.error);
            inside = fmax(inside, (distance - ldexp(0.5, scale)) / ldexp(fabs(certified.hi), -64));
        }
    };


    void inverse_angles(int cases)
    {
        int accepted = 0;
        for (int i = 0; i < cases; ++i)
        {
            const double magnitude = i & 1 ? ldexp(random_double(53, 0), -1)
                : 1.0 - ldexp(1.0, -int(next() % 55));
            const double x = i & 2 ? -magnitude : magnitude;
            const bool cosine = (i & 4) != 0;
            IVP_X87_Certified fp;
            const double result = fp.store_double(fp.arc(x, cosine));
            if (!fp.decided()) continue;
            IVP_X87_Arithmetic model;
            const IVP_U_Float80 a = model.load(x);
            const double expected = model.return_double(cosine ? model.arccosine(a) : model.arcsine(a));
            if (memcmp(&expected, &result, sizeof(result)) || fabs(x) >= 1.0) ++failures;
            ++accepted;
        }
        if (accepted < cases * 3 / 4) ++failures;
    }

    void angles(int cases)
    {
        Distance sine = {}, tangent = {};
        int accepted = 0;
        for (int i = 0; i < cases; ++i)
        {
            IVP_X87_Arithmetic model;
            const double angle = i % 16 ? ldexp(random_double(53, 0), -3 - int(next() % 70))
                : 0.2499999998 * (1 - ldexp(1.0, -int(next() % 50) - 1));
            IVP_X87_Certified fp;
            IVP_X87_Pair a = fp.sine(angle);
            IVP_U_Float80 b = model.sine(model.load(angle));
            sine.look(fp, a, b);
            double f = fp.store_double(a), m = model.store_double(b);
            if (fp.decided())
            {
                ++accepted;
                if (memcmp(&f, &m, sizeof(f))) ++failures;
            }
            const double x = random_double(53, 2);
            double ratio = ldexp(random_double(53, 0), int(next() % 90) - 6);
            if (i % 4 == 0)
                ratio = (double(next() % 33) + 0.5 * (next() % 2)) / 32 * (1 + ldexp(1.0, -2 - int(next() % 51)));
            if (ratio == 0) continue;
            const double y = next() % 2 ? x * ratio : x / ratio;
            IVP_X87_Certified atan_fp;
            a = atan_fp.arctangent(y, x);
            b = model.arctangent(model.load(y), model.load(x));
            tangent.look(atan_fp, a, b);
            f = atan_fp.store_double(a);
            m = model.store_double(b);
            if (atan_fp.decided())
            {
                ++accepted;
                if (memcmp(&f, &m, sizeof(f))) ++failures;
            }
        }
        if (accepted < cases * 18 / 10 || sine.worst > 1 || tangent.worst > 1) ++failures;
        std::printf("sine and arctangent bounds used: %.4f, %.4f\n", sine.worst, tangent.worst);
    }

    void inverse_roots(int cases)
    {
        int accepted = 0;
        for (int i = 0; i < cases; ++i)
        {
            const double x = fabs(random_double(53, 110));
            const int steps = 2 + (i & 1);
            IVP_X87_Certified fp;
            const IVP_X87_Pair root = fp.inverse_root(fp.load(x), steps);
            IVP_X87_Arithmetic model;
            const IVP_U_Float80 value = IVP_Fast_Math::isqrt_extended(model, x, steps);
            Distance distance = {};
            distance.look(fp, root, value);
            if (!(distance.worst <= 1 + 1.0 / 1048576)) ++failures;
            const double result = fp.store_double(root);
            if (!fp.decided()) continue;
            ++accepted;
            if (result != model.store_double(value)) ++failures;
        }
        if (accepted < cases * 9 / 10) ++failures;
        for (int steps = 0; steps < 2; ++steps)
        {
            IVP_X87_Certified fp;
            fp.inverse_root(1.5, steps);
            if (fp.decided()) ++failures;
        }
    }

    void rounded_rows(int cases)
    {
        for (int i = 0; i < cases; ++i)
        {
            const Input in = input(static_cast<Kind>(i % KINDS));
            IVP_Rounded fp;
            IVP_X87_Arithmetic model;
            IVP_Rounded::Register sum = fp.pair(0.0);
            IVP_U_Float80 expected = model.load(0.0);
            for (int j = 6; j >= 0; j -= 2)
            {
                sum = fp.add(sum, fp.product(in.d[j], in.d[j + 1]));
                expected = model.add(expected, model.multiply(model.load(in.d[j]), model.load(in.d[j + 1])));
                if (!fp.decided()) break;
                const double actual = fp.store_double(sum);
                const double wanted = model.store_double(expected);
                const IVP_U_Float80 rebuilt = sum.lo == 0 ? model.load(sum.hi)
                    : model.add(model.load(sum.hi), model.load(sum.lo));
                if (memcmp(&actual, &wanted, sizeof(actual)) ||
                    rebuilt.get_sign_exponent() != expected.get_sign_exponent() ||
                    rebuilt.get_significand() != expected.get_significand())
                {
                    std::fprintf(stderr, "rounded row at case %d, column %d\\n", i, j);
                    ++failures;
                    return;
                }
            }
        }
    }

    void rounded_chains(int cases)
    {
        for (int i = 0; i < cases; ++i)
        {
            const Input in = input(static_cast<Kind>(i % KINDS));
            IVP_Rounded fp;
            IVP_X87_Arithmetic model;
            const double left = in.d[0], right = in.d[1];
            if (x87_cert_input_safe(left) && x87_cert_input_safe(right))
            {
                const x87_cert_pair_t product = IVP_X87_Certified::exact_product(left, right);
                const x87_cert_pair_t expected = x87_cert_two_prod(left, right);
                if (product.hi != expected.hi || product.lo != expected.lo)
                {
                    std::fprintf(stderr, "product residual at case %d\n", i);
                    ++failures;
                    return;
                }
            }
            IVP_Rounded::Register x = fp.pair(fp.load(in.d[0]));
            IVP_U_Float80 y = model.load(in.d[0]);
            for (int j = 1; j < 8 && fp.decided(); ++j)
            {
                const IVP_Rounded::Register a = fp.pair(fp.load(in.d[j]));
                const IVP_U_Float80 b = model.load(in.d[j]);
                switch (next() % 6)
                {
                case 0: x = fp.add(a, x); y = model.add(b, y); break;
                case 1: x = fp.subtract(a, x); y = model.subtract(b, y); break;
                case 2: x = fp.multiply(a, x); y = model.multiply(b, y); break;
                case 3: x = fp.divide(x, a); y = model.divide(y, b); break;
                case 4: x = fp.square_root(fp.absolute(x)); y = model.square_root(model.absolute(y)); break;
                default:
                    x = fp.inverse_root(fp.absolute(x), j % 4);
                    y = IVP_Fast_Math::isqrt_extended(model, model.absolute(y), j % 4);
                    break;
                }
                if (!fp.decided()) break;
                const float actual = fp.store_float(x), wanted = model.store_float(y);
                const IVP_U_Float80 z = x.lo == 0 ? model.load(x.hi) : model.add(model.load(x.hi), model.load(x.lo));
                if (memcmp(&actual, &wanted, sizeof(actual)) ||
                    y.get_sign_exponent() != z.get_sign_exponent() || y.get_significand() != z.get_significand())
                {
                    std::fprintf(stderr, "rounded chain at case %d, step %d\\n", i, j);
                    ++failures;
                    return;
                }
            }
        }
    }

    void chains(int cases)
    {
        for (int i = 0; i < cases; ++i)
        {
            const Input in = input(static_cast<Kind>(i % KINDS));
            IVP_X87_Arithmetic model;
            IVP_X87_Certified fp;
            IVP_X87_Pair a = fp.pair(fp.load(in.d[0]));
            IVP_U_Float80 value = model.load(in.d[0]);
            for (int step = 1; step < 7; ++step)
            {
                const int operation = next() % 6;
                const double b = fp.load(in.d[step]);
                const IVP_U_Float80 beside = model.load(b);
                switch (operation)
                {
                case 0: a = fp.add(a, b); value = model.add(value, beside); break;
                case 1: a = fp.subtract(b, a); value = model.subtract(beside, value); break;
                case 2: a = fp.multiply(a, b); value = model.multiply(value, beside); break;
                case 3: a = fp.divide(b, a); value = model.divide(beside, value); break;
                case 4:
                    a = fp.square_root(fp.multiply(a, a));
                    value = model.square_root(model.multiply(value, value));
                    break;
                default:
                    a = fp.pair(fp.round_double(a));
                    value = model.load(model.store_double(value));
                    break;
                }
                if (!fp.decided()) break;
                IVP_X87_Pair bound = a;
                if (bound.error == 0) bound.error = 1e-300;
                Distance distance = {};
                distance.look(fp, bound, value);
                if (!(distance.worst <= 1 + 1.0 / 1048576))
                {
                    std::fprintf(stderr, "bound exceeded at case %d, step %d, operation %d\n", i, step, operation);
                    ++failures;
                    return;
                }
            }
        }
    }
};
}

int main(int argc, char **argv)
{
    IVP_X87_Control control = {IVP_X87_Arithmetic::PRECISION_53, IVP_X87_Arithmetic::ROUND_NEAREST};
    if (ivp_x87_can_certify(control)) return 1;
    control.precision = IVP_X87_Arithmetic::PRECISION_64;
    control.rounding = IVP_X87_Arithmetic::ROUND_DOWN;
    if (ivp_x87_can_certify(control)) return 1;
    control.rounding = IVP_X87_Arithmetic::ROUND_NEAREST;
    if (!ivp_x87_can_certify(control)) return 77;
    Corpus test;
    const int count = argc > 1 ? std::atoi(argv[1]) : 10000;
    if (count <= 0) return 2;
    for (int i = 2; i < argc; ++i) test.state ^= std::strtoull(argv[i], nullptr, 0);
    test.run_as<IVP_X87_Certified, Corpus::Sums>("", count, 90);
    test.run_as<IVP_X87_Certified, Corpus::Exact_Ties>("", count, 90);
    test.run_as<IVP_X87_Certified, Corpus::Quotient>("", count, 90);
    test.run_as<IVP_X87_Certified, Corpus::Root>("", count, 90);
#if IVP_X87_ARITHMETIC_TRANSCENDENTAL == IVP_X87_SOFT
    test.angles(5 * count);
    test.inverse_angles(5 * count);
#endif
    test.inverse_roots(10 * count);
    test.rounded_rows(10 * count);
    test.rounded_chains(10 * count);
    test.chains(10 * count);
#if IVP_X87_FUSED_STORES
    if (IVP_X87_Control::has_lanes())
    {
        test.run_as<IVP_X87_Certified_As<true>, Corpus::Sums>("fused ", count, 90);
        test.run_as<IVP_X87_Certified_As<true>, Corpus::Quotient>("fused ", count, 90);
    }
#endif
    return test.failures != 0;
}

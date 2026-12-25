// The certified double arithmetic (ivu_x87_certified.hxx) against the model: whatever it decides must be the model's
// answer, bit for bit, and on ordinary numbers it must decide nearly always.
#include <ivu_types.hxx>
#include <ivu_float.hxx>
#include <ivu_x87_certified.hxx>

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>

#if !IVP_X87_CERTIFICATES
int main()
{
    std::printf("no certificates in this build\n");
    return 0;
}
#else
namespace
{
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
const char *const kind_names[KINDS] = {"ordinary", "few bits", "wide", "cancelling", "ties", "special", "tiny", "powers"};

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
struct Dots
{
    static const char *name() { return "dot products"; }
    template <class Fp> void operator()(Fp &fp, const Input &in, Output &out) const
    {
        const auto wide = ivp_x87_dot3(fp, fp.load(in.d[0]), fp.load(in.d[1]), fp.load(in.d[2]), fp.load(in.d[3]),
            fp.load(in.d[4]), fp.load(in.d[7]));
        const auto mixed = ivp_x87_dot3(fp, fp.load(in.d[0]), fp.load(in.f[1]), fp.load(in.d[2]), fp.load(in.f[3]),
            fp.load(in.d[4]), fp.load(in.f[5]));
        const auto swapped = ivp_x87_dot3(fp, fp.load(in.f[3]), fp.load(in.d[2]), fp.load(in.f[1]), fp.load(in.d[0]),
            fp.load(in.f[6]), fp.load(in.d[5]));
        out.d[0] = fp.store_double(wide);
        out.d[1] = fp.store_double(mixed);
        out.d[2] = fp.store_double(swapped);
        out.d[3] = fp.store_double(fp.add(wide, fp.load(in.d[6])));
        out.f[0] = fp.store_float(wide);
        out.f[1] = fp.store_float(fp.add(mixed, fp.load(in.f[6])));
        out.relation[0] = fp.compare(wide, mixed);
    }
};
struct Dot_Order
{
    static const char *name() { return "dot product compared"; }
    template <class Fp> void operator()(Fp &fp, const Input &in, Output &out) const
    {
        out.relation[0] = fp.compare(ivp_x87_dot3(fp, fp.load(in.d[0]), fp.load(in.d[1]), fp.load(in.d[2]), fp.load(in.d[3]),
            fp.load(in.d[4]), fp.load(in.d[7])), fp.load(in.d[5]));
    }
};
struct Float_Sums
{
    static const char *name() { return "sums of float products"; }
    template <class Fp> void operator()(Fp &fp, const Input &in, Output &out) const
    {
        const auto sum = fp.add(fp.add(fp.multiply(fp.load(in.f[0]), fp.load(in.f[1])),
            fp.multiply(fp.load(in.f[2]), fp.load(in.f[3]))), fp.multiply(fp.load(in.f[4]), fp.load(in.f[5])));
        out.d[0] = fp.store_double(sum);
        out.f[0] = fp.store_float(sum);
        out.d[1] = fp.store_double(fp.multiply(sum, fp.load(in.d[6])));
        out.d[2] = fp.store_double(fp.multiply(sum, sum));
        out.relation[0] = fp.compare(sum, fp.load(in.d[7]));
    }
};
struct Pairs
{
    static const char *name() { return "sums of two"; }
    template <class Fp> void operator()(Fp &fp, const Input &in, Output &out) const
    {
        const auto sum = fp.add(fp.load(in.d[4]), fp.load(in.d[5]));
        out.d[0] = fp.store_double(sum);
        out.d[1] = fp.store_double(fp.subtract(fp.load(in.d[5]), fp.load(in.d[4])));
        out.f[0] = fp.store_float(fp.add(fp.load(in.d[6]), fp.load(in.d[7])));
        out.f[1] = fp.store_float(fp.round_float(fp.subtract(fp.load(in.d[7]), fp.load(in.d[6]))));
        out.relation[0] = fp.compare(sum, fp.load(in.d[4]));
        out.relation[1] = fp.compare(fp.load(in.d[4]), fp.load(in.f[4]));
    }
};
struct Quat_Sums
{
    static const char *name() { return "quaternion sums"; }
    template <class Fp> void operator()(Fp &fp, const Input &in, Output &out) const
    {
        const auto a = fp.load(in.d[0]), b = fp.load(in.d[1]), c = fp.load(in.d[2]), d = fp.load(in.d[3]), e = fp.load(in.d[4]),
            f = fp.load(in.d[5]), g = fp.load(in.d[6]), h = fp.load(in.d[7]);
        out.d[0] = fp.store_double(ivp_x87_quat_sum<false>(fp, a, b, c, d, e, f, g, h));
        out.d[1] = fp.store_double(ivp_x87_quat_sum<true>(fp, a, b, c, d, f, g, h, e));
    }
};
struct Quat_Sum_Few // products that differ from a double by few bits, one store
{
    static const char *name() { return "quaternion sum"; }
    template <class Fp> void operator()(Fp &fp, const Input &in, Output &out) const
    {
        const auto a = fp.load(in.d[0]), b = fp.load(in.d[1]), c = fp.load(in.d[2]), d = fp.load(in.d[3]);
        out.d[0] = fp.store_double(ivp_x87_quat_sum<false>(fp, a, b, c, d, fp.load(in.d[6]), fp.load(in.d[1]), fp.load(in.d[6]), fp.load(in.d[1])));
    }
};
struct Float_Difference // alone: an undecided neighbour would hide it
{
    static const char *name() { return "difference to a float"; }
    template <class Fp> void operator()(Fp &fp, const Input &in, Output &out) const
    {
        out.f[0] = fp.store_float(fp.add(fp.multiply(fp.load(in.d[0]), fp.load(in.d[1])), fp.multiply(fp.load(in.d[2]), fp.load(in.d[3]))));
    }
};
struct Cubes
{
    static const char *name() { return "cubes of sums"; }
    template <class Fp> void operator()(Fp &fp, const Input &in, Output &out) const
    {
        const auto sum = fp.add(fp.multiply(fp.load(in.d[0]), fp.load(in.d[1])), fp.multiply(fp.load(in.d[2]), fp.load(in.d[3])));
        const auto cube = fp.multiply(fp.multiply(sum, sum), sum);
        out.d[0] = fp.store_double(cube);
        out.d[1] = fp.store_double(fp.multiply(cube, fp.load(in.d[4])));
    }
};
struct Zero_Signs // a determinant's cofactor times an inverse, with many zeros: the sign of a zero result
{
    static const char *name() { return "zeros' signs"; }
    template <class Fp> void operator()(Fp &fp, const Input &in, Output &out) const
    {
        float v[5];
        for (int i = 0; i < 5; ++i) // +-0, +-1/4, +-1/2
        {
            uint64_t bits;
            memcpy(&bits, &in.d[i], sizeof(bits));
            v[i] = static_cast<float>(bits % 1000003 % 3) / 4 * (bits >> 63 ? -1.0f : 1.0f);
        }
        const auto third = fp.divide(fp.load(1.0f), fp.load(3.0f));
        const auto minor = fp.subtract(fp.multiply(fp.load(v[0]), fp.load(v[1])), fp.multiply(fp.load(v[2]), fp.load(v[3])));
        out.f[0] = fp.store_float(fp.multiply(minor, third));
        out.f[1] = fp.store_float(fp.negate(fp.multiply(minor, third)));
        out.d[0] = fp.store_double(fp.add(fp.multiply(fp.load(v[4]), third), fp.multiply(fp.load(v[0]), third)));
    }
};
struct Rows // the row functions: each element decided by itself
{
    static bool same(const Input &in, bool reciprocal, int size, int way) // 0 lanes, 1 one at a time, 2 elimination
    {
        double row[8], model[8];
        IVP_X87_Arithmetic fp(IVP_X87_Control::current());
        const IVP_U_Float80 common = reciprocal ? fp.divide(fp.load(1.0), fp.load(in.d[1])) : fp.load(in.d[1]);
        for (int i = 0; i < 8; ++i)
        {
            row[i] = in.d[(i + 2) % 8];
            const IVP_U_Float80 product = fp.multiply(common, fp.load(reciprocal ? row[i] : in.d[i]));
            model[i] = fp.store_double(reciprocal ? product : fp.add(product, fp.load(row[i])));
        }
        for (int i = size; i < 8; ++i) model[i] = row[i]; // not the row's
        if (reciprocal) (way ? ivp_x87_multiply_row_by_reciprocal_scalar : ivp_x87_multiply_row_by_reciprocal)(row, in.d[1], size);
        else (way == 1 ? ivp_x87_add_multiple_row_scalar : way == 2 ? ivp_x87_eliminate_row : ivp_x87_add_multiple_row)(row, in.d, in.d[1], size);
        return !memcmp(row, model, sizeof(row));
    }
};
// Exact products before a sum, and the difference of floats that is a double.
struct Before_Cancelling
{
    static const char *name() { return "exact before a sum"; }
    template <class Fp> void operator()(Fp &fp, const Input &in, Output &out) const
    {
        const auto step = fp.subtract(fp.load(in.d[4]), fp.load(in.d[5]));
        const auto a = ivp_x87_multiply_exactly(fp, fp.load(in.d[0]), fp.load(in.d[1])), b = ivp_x87_multiply_exactly(fp, fp.load(in.d[2]), fp.load(in.d[3]));
        const auto sum = fp.add(a, b);
        out.d[0] = fp.store_double(sum);
        out.f[0] = fp.store_float(sum);
        out.d[1] = fp.store_double(fp.subtract(sum, a));
        out.d[2] = fp.store_double(fp.add(ivp_x87_multiply_exactly(fp, fp.load(in.f[6]), step), fp.load(in.d[7])));
    }
};
struct Float_Edges
{
    static const char *name() { return "edges of floats"; }
    template <class Fp> void operator()(Fp &fp, const Input &in, Output &out) const
    {
        const auto x = ivp_x87_exact_difference(fp, fp.load(in.f[0]), fp.load(in.f[1])), y = ivp_x87_exact_difference(fp, fp.load(in.f[4]), fp.load(in.f[5])),
            z = ivp_x87_exact_difference(fp, fp.load(in.f[6]), fp.load(in.f[7]));
        const auto square = fp.round_double(ivp_x87_dot3(fp, x, x, y, y, z, z)), other = fp.round_double(ivp_x87_dot3(fp, x, y, y, z, z, x));
        out.d[0] = fp.store_double(square);
        out.d[1] = fp.store_double(fp.subtract(ivp_x87_multiply_exactly(fp, square, square), ivp_x87_multiply_exactly(fp, other, other)));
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
template <int Steps>
struct Inverse_Root
{
    static const char *name() { return Steps == 3 ? "inverse root, 3 steps" : "inverse root, 2 steps"; }
    template <class Fp> void operator()(Fp &fp, const Input &in, Output &out) const
    {
        const auto square = fp.add(fp.multiply(fp.load(in.d[0]), fp.load(in.d[0])), fp.multiply(fp.load(in.d[2]), fp.load(in.d[2])));
        out.d[0] = fp.store_double(IVP_Fast_Math::isqrt_extended(fp, square, Steps));
        const auto inverse = IVP_Fast_Math::isqrt_extended(fp, fp.absolute(fp.load(in.d[4])), Steps);
        out.d[1] = fp.store_double(inverse);
        out.d[2] = fp.store_double(fp.multiply(inverse, fp.load(in.d[1])));
        out.f[0] = fp.store_float(inverse);
    }
};
struct Angles // the arguments: products and quotients of in, brought to the sizes that the solver has
{
    static const char *name() { return "angles"; }
    template <class Fp> void operator()(Fp &fp, const Input &in, Output &out) const
    {
        const auto small = fp.multiply(fp.load(in.d[0]), fp.load(0.013)), other = fp.multiply(fp.load(in.f[1]), fp.load(0.0013));
        out.d[0] = fp.store_double(fp.sine(small));
        const auto wide = fp.sine(other);
        out.d[1] = fp.store_double(fp.multiply(wide, wide));
        out.f[0] = fp.store_float(wide);
        out.d[2] = fp.store_double(fp.arctangent(fp.multiply(fp.load(in.d[2]), fp.load(in.d[3])), fp.load(in.d[4])));
        out.d[3] = fp.store_double(fp.arctangent(fp.load(in.d[5]), fp.load(in.d[6])));
        out.f[1] = fp.store_float(fp.arctangent(fp.load(in.f[0]), fp.load(1.0f)));
    }
};
struct Arcs
{
    static const char *name() { return "arc sine and cosine"; }
    template <class Fp> void operator()(Fp &fp, const Input &in, Output &out) const
    {
        const auto value = fp.load(in.d[0] * 0.0625);
        out.d[0] = fp.store_double(fp.arcsine(value));
        out.d[1] = fp.store_double(fp.arccosine(value));
        out.d[2] = fp.store_double(fp.arccosine(fp.load(1 - fabs(in.d[1]) * 0.0009765625)));
    }
};
struct Rounded_Between
{
    static const char *name() { return "rounded in between"; }
    template <class Fp> void operator()(Fp &fp, const Input &in, Output &out) const
    {
        const auto middle = fp.round_double(fp.add(fp.multiply(fp.load(in.d[0]), fp.load(in.f[1])), fp.load(in.d[2])));
        const auto last = fp.multiply(fp.multiply(fp.multiply(middle, fp.load(in.d[3])), fp.load(in.d[4])), fp.load(in.d[5]));
        out.d[0] = fp.store_double(last);
        out.d[1] = fp.store_double(fp.add(last, fp.load(in.d[6])));
        out.relation[0] = fp.compare(middle, fp.load(in.d[7]));
    }
};

int failures = 0;

// The inverse of a placement times a point, three axes side by side where the processor can: always the model's result.
void positions(Kind kind, int cases)
{
    int decided = 0;
    for (int i = 0; i < cases; ++i)
    {
        const Input first = input(kind), second = input(kind);
        double rows[3][3], origin[3], point[3];
        for (int k = 0; k < 9; ++k) rows[k / 3][k % 3] = k < 8 ? first.d[k] : second.d[7];
        for (int k = 0; k < 3; ++k)
        {
            origin[k] = second.d[k];
            point[k] = i % 3 == 0 ? second.d[k + 3] : i % 3 == 1 ? origin[k] * (1 + ldexp(first.d[k] > 0 ? 1.0 : -1.0, -static_cast<int>(next() % 56))) :
                origin[k] + second.d[k + 3];
        }
        if (i % 5 == 4) // a row that nearly cancels the two others
            for (int k = 0; k < 3; ++k) rows[0][k] = -(rows[2][k] * (point[2] - origin[2]) + rows[1][k] * (point[1] - origin[1])) / (point[0] - origin[0]);
        bool finite = true;
        for (int k = 0; k < 3; ++k) finite = finite && fabs(rows[0][k]) < HUGE_VAL;
        if (!finite) continue;
        double model[3];
        IVP_X87_Arithmetic fp;
        const IVP_U_Float80 x = fp.subtract(fp.load(point[0]), fp.load(origin[0])), y = fp.subtract(fp.load(point[1]), fp.load(origin[1])),
            z = fp.subtract(fp.load(point[2]), fp.load(origin[2]));
        for (int k = 0; k < 3; ++k)
            model[k] = fp.store_double(fp.add(fp.add(fp.multiply(fp.load(rows[2][k]), z), fp.multiply(fp.load(rows[1][k]), y)),
                fp.multiply(fp.load(rows[0][k]), x)));
        const IVP_X87_Vector<double> result = ivp_x87_inverse_position<double>("test", rows[0], rows[1], rows[2], origin, point);
        bool same = !memcmp(result.k, model, sizeof(model));
#if IVP_X87_CERTIFICATES && (defined(_M_X64) || defined(__x86_64__))
        double lanes[3];
        const double *const row[3] = {rows[0], rows[1], rows[2]};
        if (ivp_x87_processor_fuses && ivp_x87_inverse_position_lanes(row, origin, point, lanes))
        {
            ++decided;
            same = same && !memcmp(lanes, model, sizeof(model));
        }
#endif
        if (!same && failures++ < 5) printf("FAILED position, %s, case %d\n", kind_names[kind], i);
    }
    printf(" %s %.2f%%", kind_names[kind], 100.0 * decided / cases);
}

#if IVP_X87_POINT_LANES
// The forms with one lane an axis against the model, the sums in every order that the engine has: what they decide is the
// model's result, zeros' signs included, and on ordinary numbers they decide nearly always.
struct Places
{
    double rows[3][4], point[4], origin[4];
    float floats[4];
    const double *row[3];
};
template <int First, int Second, int Third, class V>
IVP_U_Float80 model_dot(IVP_X87_Arithmetic &fp, const V *point, double a, double b, double c)
{
    const double m[3] = {a, b, c};
    return fp.add(fp.add(fp.multiply(fp.load(m[First]), fp.load(point[First])), fp.multiply(fp.load(m[Second]), fp.load(point[Second]))),
        fp.multiply(fp.load(m[Third]), fp.load(point[Third])));
}
template <class V>
IVP_U_Float80 model_dot(IVP_X87_Arithmetic &fp, int order, const V *point, double a, double b, double c)
{
    return order == 0 ? model_dot<0, 1, 2>(fp, point, a, b, c) : order == 1 ? model_dot<2, 1, 0>(fp, point, a, b, c) : model_dot<0, 2, 1>(fp, point, a, b, c);
}
template <class T>
bool agree(bool decided, const T *lanes, const T *model, int count, int *all)
{
    *all += decided;
    return !decided || !memcmp(lanes, model, sizeof(T) * count);
}
void points(Kind kind, int cases)
{
    enum { DIRECTION, FLOAT_DIRECTION, POSITION, PRODUCT, CROSS, ROTATION, FORMS };
    static const char *const names[FORMS] = {"direction", "float direction", "position", "product", "cross", "rotation"};
    int decided[FORMS] = {};
    if (!ivp_x87_processor_fuses) return;
    for (int i = 0; i < cases; ++i)
    {
        const Input in = input(kind), more = input(kind);
        Places at;
        for (int k = 0; k < 9; ++k) at.rows[k / 3][k % 3] = i % 4 == 0 ? (k % 4 == 0) * (next() & 1 ? 1.0 : -1.0) : k < 8 ? in.d[k] : more.d[7];
        for (int k = 0; k < 3; ++k)
        {
            at.rows[k][3] = std::numeric_limits<double>::quiet_NaN(); // the fourth numbers are nobody's
            at.row[k] = at.rows[k];
            at.point[k] = i % 7 == 6 ? 0.0 : more.d[k];
            at.origin[k] = more.d[k + 3];
            at.floats[k] = more.f[k];
        }
        at.point[3] = at.origin[3] = std::numeric_limits<double>::quiet_NaN();
        at.floats[3] = std::numeric_limits<float>::quiet_NaN();
        if (i % 5 == 4) at.rows[0][0] = -(at.rows[1][0] * at.point[1] + at.rows[2][0] * at.point[2]) / at.point[0]; // cancels
        IVP_X87_Arithmetic fp;
        bool same[FORMS] = {true, true, true, true, true, true};
        double out[3][3], model[3][3];
        float narrow[3], model_narrow[3];
        const bool inverse = (i & 1) != 0;
        for (int order = 0; order < 3; ++order)
        {
            for (int k = 0; k < 3; ++k)
            {
                const double a = inverse ? at.rows[0][k] : at.rows[k][0], b = inverse ? at.rows[1][k] : at.rows[k][1], c = inverse ? at.rows[2][k] : at.rows[k][2];
                model[0][k] = fp.store_double(model_dot(fp, order, at.point, a, b, c));
                const IVP_U_Float80 sum = model_dot(fp, order, at.floats, a, b, c);
                model_narrow[k] = fp.store_float(order == 1 ? fp.round_double(sum) : sum);
            }
            int ignored = 0;
            same[DIRECTION] = same[DIRECTION] && agree(ivp_x87_direction_lanes(at.row, inverse, at.point, out[0]), out[0], model[0], 3, order ? &ignored : &decided[DIRECTION]);
            same[FLOAT_DIRECTION] = same[FLOAT_DIRECTION] && agree(ivp_x87_direction_lanes(at.row, inverse, at.floats, narrow), narrow, model_narrow, 3,
                order ? &ignored : &decided[FLOAT_DIRECTION]);
        }
        for (int k = 0; k < 3; ++k)
        {
            const auto product = [&](int col) { return fp.multiply(fp.load(at.rows[k][col]), fp.load(at.point[col])); };
            const auto spill = [&](const IVP_U_Float80 &value, bool now) { return now ? fp.round_double(value) : value; };
            IVP_U_Float80 sum = spill(product(0), k < 2);
            sum = fp.add(product(2), spill(fp.add(product(1), sum), k < 2));
            model[0][k] = fp.store_double(fp.add(spill(sum, k == 0 && inverse), fp.load(at.origin[k])));
        }
        same[POSITION] = agree(ivp_x87_position_lanes(at.row, at.origin, at.point, inverse, out[0]), out[0], model[0], 3, &decided[POSITION]);
        {
            double factors[3][3];
            for (int k = 0; k < 9; ++k) factors[k / 3][k % 3] = i % 4 == 0 ? at.rows[k % 3][k / 3] : k < 8 ? more.d[k] : in.d[0];
            const unsigned rows = ivp_x87_matrix_product_lanes(factors, at.row, inverse, out);
            decided[PRODUCT] += rows == 7;
            for (int r = 0; r < 3; ++r)
                for (int c = 0; c < 3; ++c)
                {
                    model[r][c] = fp.store_double(inverse ? model_dot(fp, i % 3, factors[r], at.rows[c][0], at.rows[c][1], at.rows[c][2])
                        : model_dot(fp, i % 3, factors[r], at.rows[0][c], at.rows[1][c], at.rows[2][c]));
                    if ((rows >> r & 1) && memcmp(&model[r][c], &out[r][c], 8)) same[PRODUCT] = false;
                }
        }
        {
            const double *const a = at.point, *const b = at.rows[i % 3];
            const auto part = [&](int m, int n) { return fp.subtract(fp.multiply(fp.load(a[m]), fp.load(b[n])), fp.multiply(fp.load(a[n]), fp.load(b[m]))); };
            const double cross[3] = {fp.store_double(part(1, 2)), fp.store_double(part(2, 0)), fp.store_double(part(0, 1))};
            same[CROSS] = agree(ivp_x87_cross_product_lanes(a, b, out[0]), out[0], cross, 3, &decided[CROSS]);
        }
        {
            double q[4] = {in.d[0], in.d[1], in.d[2], in.d[3]};
            if (i % 2) for (int k = 0; k < 4; ++k) q[k] *= i % 4 == 1 ? 0.0625 : (next() & 1) * 0.0625;
            const auto number = [&](int k) { return fp.load(q[k]); };
            const auto twice = [&](int k) { return fp.add(number(k), number(k)); };
            const auto stored = [&](int m, int n) { return fp.round_double(fp.multiply(twice(m), number(n))); };
            const IVP_U_Float80 one = fp.load(1.0), xx = stored(0, 0), xy = stored(1, 0), xz = stored(2, 0), yy = stored(1, 1), yz = stored(2, 1),
                zz = stored(2, 2), wx = stored(0, 3), wy = stored(1, 3), wz = fp.multiply(twice(2), number(3));
            const double matrix[3][3] = {
                {fp.store_double(fp.subtract(one, fp.add(zz, yy))), fp.store_double(fp.subtract(xy, wz)), fp.store_double(fp.add(wy, xz))},
                {fp.store_double(fp.add(wz, xy)), fp.store_double(fp.subtract(one, fp.add(zz, xx))), fp.store_double(fp.subtract(yz, wx))},
                {fp.store_double(fp.subtract(xz, wy)), fp.store_double(fp.add(wx, yz)), fp.store_double(fp.subtract(one, fp.add(yy, xx)))}};
            same[ROTATION] = agree(ivp_x87_quat_matrix_lanes(q, out), out[0], matrix[0], 9, &decided[ROTATION]);
        }
        for (int form = 0; form < FORMS; ++form)
            if (!same[form] && failures++ < 9) printf("FAILED %s, lanes, %s, case %d\n", names[form], kind_names[kind], i);
    }
    printf("%-10s", kind_names[kind]);
    for (int form = 0; form < FORMS; ++form)
    {
        printf(" %s %.2f%%", names[form], 100.0 * decided[form] / cases);
        if (kind == ORDINARY && decided[form] < cases * 0.6)
        {
            ++failures;
            printf(" (too few)");
        }
    }
    printf("\n");
}
// The same for the forms that follow one function of the engine each, whose sequences are repeated here.
void functions(Kind kind, int cases)
{
    enum { MULTIPLE, FLOAT_MULTIPLE, NORMAL, SPANS, AREAS, SPEED, COSINE, BETWEEN, FORMS };
    static const char *const names[FORMS] = {"multiple", "float multiple", "normal", "s", "qr", "speed", "cosine", "between"};
    int decided[FORMS] = {}, close = 0;
    if (!ivp_x87_processor_fuses) return;
    for (int i = 0; i < cases; ++i)
    {
        const Input in = input(kind), more = input(kind), extra = input(kind);
        IVP_X87_Arithmetic fp;
        typedef IVP_U_Float80 N;
        bool same[FORMS] = {true, true, true, true, true, true, true, true};
        double out[4], model[4];
        float narrow[4], model_narrow[4];
        const auto times = [&](const N &a, const N &b) { return fp.multiply(a, b); };
        const auto plus = [&](const N &a, const N &b) { return fp.add(a, b); };
        const auto minus = [&](const N &a, const N &b) { return fp.subtract(a, b); };
        {
            const double since = i % 2 ? 0.0 : in.d[0], time = i % 2 ? in.d[1] : since + in.d[1] * 0.015625;
            const N factor = minus(fp.load(time), fp.load(since));
            for (int k = 0; k < 3; ++k) model[k] = fp.store_double(plus(times(fp.load(more.d[k]), factor), fp.load(in.d[k + 2])));
            same[MULTIPLE] = agree(ivp_x87_multiple_lanes(more.d, time, since, in.d + 2, out), out, model, 3, &decided[MULTIPLE]);
            int ignored = 0;
            for (int k = 0; k < 3; ++k) model[k] = fp.store_double(plus(times(fp.load(more.f[k]), factor), fp.load(in.d[k + 2])));
            same[MULTIPLE] = same[MULTIPLE] && agree(ivp_x87_multiple_lanes(more.f, time, since, in.d + 2, out), out, model, 3, &ignored);
            for (int k = 0; k < 3; ++k)
            {
                const N sum = plus(times(fp.load(more.f[k]), factor), fp.load(in.f[k]));
                model_narrow[k] = fp.store_float(k == 2 ? fp.round_double(sum) : sum);
            }
            same[FLOAT_MULTIPLE] = agree(ivp_x87_multiple_lanes(more.f, time, since, in.f, narrow), narrow, model_narrow, 3, &decided[FLOAT_MULTIPLE]);
        }
        // three corners, in every third case on a coarse grid, and a point: above the plane, or a corner
        float p[3][3];
        double at[3];
        for (int k = 0; k < 3; ++k)
        {
            p[0][k] = in.f[k], p[1][k] = more.f[k], p[2][k] = extra.f[k];
            if (i % 3 == 0) for (auto &corner : p) corner[k] = static_cast<float>(static_cast<int>(next() % 65) - 32) * 0.25f;
            at[k] = i % 5 == 0 ? p[i % 3][k] : i % 5 == 1 ? 0.5 * (static_cast<double>(p[0][k]) + p[1][k]) : in.d[k];
        }
        const auto corner = [&](int n, int k) { return fp.load(p[n][k]); };
        {
            N a[3], b[3];
            for (int k = 0; k < 3; ++k) a[k] = fp.round_double(minus(corner(2, k), corner(0, k))), b[k] = minus(corner(1, k), corner(0, k));
            for (int k = 0; k < 3; ++k)
            {
                const int m = (k + 1) % 3, n = (k + 2) % 3;
                model[k] = fp.store_double(minus(times(b[m], a[n]), times(a[m], b[n])));
            }
            same[NORMAL] = agree(ivp_x87_triangle_normal_lanes(p[0], p[1], p[2], out), out, model, 3, &decided[NORMAL]);
        }
        {
            N terms[3], more_terms[3];
            for (int k = 0; k < 3; ++k)
            {
                const N edge = minus(corner(1, k), corner(0, k));
                terms[k] = times(edge, minus(corner(0, k), fp.load(at[k])));
                more_terms[k] = times(edge, fp.round_double(minus(corner(1, k), fp.load(at[k]))));
            }
            model_narrow[0] = fp.store_float(fp.negate(plus(plus(terms[2], terms[1]), terms[0])));
            model_narrow[1] = fp.store_float(plus(plus(more_terms[2], more_terms[1]), more_terms[0]));
            same[SPANS] = agree(ivp_x87_s_values_lanes(p[0], p[1], at, narrow), narrow, model_narrow, 2, &decided[SPANS]);
        }
        {
            N Q[3], R[3], P[3];
            for (int k = 0; k < 3; ++k)
                Q[k] = minus(corner(0, k), corner(1, k)), R[k] = minus(corner(2, k), corner(1, k)), P[k] = fp.round_double(minus(fp.load(at[k]), corner(1, k)));
            const auto dot = [&](const N *a, const N *b, int m, int n, int o) { return fp.round_double(plus(plus(times(a[m], b[m]), times(a[n], b[n])), times(a[o], b[o]))); };
            const N QQ = dot(Q, Q, 2, 0, 1), RR = dot(R, R, 2, 1, 0), QR = dot(R, Q, 2, 1, 0), sq = dot(P, Q, 2, 1, 0), sr = dot(P, R, 2, 1, 0),
                scale = fp.round_double(minus(times(RR, QQ), times(QR, QR))), q = minus(times(sq, RR), times(sr, QR)), r = minus(times(sr, QQ), times(sq, QR));
            model_narrow[0] = fp.store_float(scale), model_narrow[1] = fp.store_float(r), model_narrow[2] = fp.store_float(minus(minus(scale, q), r)), model_narrow[3] = fp.store_float(q);
            same[AREAS] = agree(ivp_x87_qr_values_lanes(p[0], p[1], p[2], at, narrow), narrow, model_narrow, 4, &decided[AREAS]);
        }
        {
            double rows[3][3];
            for (int k = 0; k < 9; ++k) rows[k / 3][k % 3] = i % 4 == 0 ? (k % 4 == 0) * (next() & 1 ? 1.0 : -1.0) : k < 8 ? in.d[k] : more.d[7];
            const double *const row[3] = {rows[0], rows[1], rows[2]};
            const auto cross = [&](int m, int n) { return minus(times(corner(0, m), corner(1, n)), times(corner(1, m), corner(0, n))); };
            const N x = cross(1, 2), y = cross(2, 0), z = fp.round_float(cross(0, 1));
            for (int k = 0; k < 3; ++k)
            {
                const N world = plus(plus(times(z, fp.load(rows[k][2])), times(y, fp.load(rows[k][1]))), times(x, fp.load(rows[k][0])));
                model_narrow[k] = fp.store_float(k < 2 ? plus(fp.round_float(world), corner(2, k)) : fp.round_double(plus(world, corner(2, k))));
            }
            same[SPEED] = agree(ivp_x87_surface_speed_lanes(row, p[0], p[1], p[2], narrow), narrow, model_narrow, 3, &decided[SPEED]);
        }
        {
            // a unit quaternion and one near it, or its negative
            double a[4], b[4], length = 0, second = 0;
            const double reach = i % 3 == 0 ? 1.0 : i % 3 == 1 ? 0.03 : 0.0005;
            for (int k = 0; k < 4; ++k) a[k] = static_cast<double>(static_cast<int64_t>(next())) / 9223372036854775808.0 + (k == i % 4), length += a[k] * a[k];
            for (int k = 0; k < 4; ++k) a[k] /= sqrt(length), b[k] = a[k] + reach * static_cast<double>(static_cast<int64_t>(next())) / 9223372036854775808.0, second += b[k] * b[k];
            for (int k = 0; k < 4; ++k) b[k] /= i & 1 ? -sqrt(second) : sqrt(second);
            if (i % 11 == 0) for (int k = 0; k < 4; ++k) a[k] = k == 3, b[k] = i % 2 ? -a[k] : a[k];
            if (kind == POWERS) for (int k = 0; k < 4; ++k) a[k] = in.d[k], b[k] = more.d[k];
            const double t = i % 7 == 0 ? 0.0 : static_cast<double>(next() >> 11) / 9007199254740992.0, limit = 1.0 - 0.001f;
            const auto term = [&](int k) { return times(fp.load(a[k]), fp.load(b[k])); };
            N cosine = plus(plus(plus(term(2), term(1)), term(3)), term(0));
            const float model_sign = fp.compare(cosine, fp.load(0.0)) == IVP_X87_Arithmetic::GREATER ? 1.0f : -1.0f;
            if (model_sign < 0) cosine = fp.negate(cosine);
            const double model_value = fp.store_double(cosine);
            const IVP_X87_Arithmetic::Relation relation = fp.compare(cosine, fp.load(limit));
            const int32_t model_below = relation == IVP_X87_Arithmetic::LESS || relation == IVP_X87_Arithmetic::UNORDERED;
            double value; float sign; int32_t below;
            if (ivp_x87_quat_cosine_lanes(a, b, limit, &value, &sign, &below))
            {
                ++decided[COSINE];
                same[COSINE] = !memcmp(&value, &model_value, 8) && sign == model_sign && below == model_below;
            }
            if (!model_below || kind == POWERS)
            {
                ++close;
                N wide[4];
                double linear[4];
                for (int k = 0; k < 4; ++k)
                {
                    wide[k] = plus(times(minus(times(fp.load(model_sign), fp.load(b[k])), fp.load(a[k])), fp.load(t)), fp.load(a[k]));
                    linear[k] = fp.store_double(wide[k]);
                }
                const auto square = [&](int k) { return times(fp.load(linear[k]), fp.load(linear[k])); };
                const N half = times(plus(plus(plus(square(0), square(1)), square(2)), times(wide[3], wide[3])), fp.load(0.5));
                N factor = minus(fp.load(1.5), half);
                for (int k = 0; k < 2; ++k) factor = plus(factor, minus(fp.load(0.5), times(times(factor, factor), half)));
                for (int k = 0; k < 4; ++k) model[k] = fp.store_double(times(factor, fp.load(linear[k])));
                same[BETWEEN] = agree(ivp_x87_quat_between_lanes(a, b, t, model_sign, out), out, model, 4, &decided[BETWEEN]);
            }
        }
        for (int form = 0; form < FORMS; ++form)
            if (!same[form] && failures++ < 9) printf("FAILED %s, lanes, %s, case %d\n", names[form], kind_names[kind], i);
    }
    printf("%-10s", kind_names[kind]);
    for (int form = 0; form < FORMS; ++form)
    {
        const int all = form == BETWEEN ? close : cases;
        printf(" %s %.2f%%", names[form], 100.0 * decided[form] / (all ? all : 1));
        if (kind == ORDINARY && decided[form] < all * (form == AREAS ? 0.3 : 0.6)) // many a point here is a corner, whose areas are 0
        {
            ++failures;
            printf(" (too few)");
        }
    }
    printf("\n");
}
#endif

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

template <class Sequence>
void run(int cases, double least = 95)
{
    run_as<IVP_X87_Certified, Sequence>("", cases, least);
#if IVP_X87_FUSED_BY_PROCESSOR
    if (ivp_x87_processor_fuses) run_as<IVP_X87_Certified_Fused, Sequence>(" fused", cases / 2, least);
    if (ivp_x87_processor_fuses)
#endif
    run_as<IVP_X87_Careful, Sequence>(" careful", cases / 2, 99.9);
}

// IVP_X87_Quick decides no store as a double: here both store floats in their place.
template <class Fp>
struct Floats_Only : Fp
{
    template <class V>
    double store_double(const V &value) { return static_cast<double>(Fp::store_float(value)); }
};
struct Distances // what the engine's walk along the edges does with a distance's square
{
    static const char *name() { return "inverse distances"; }
    template <class Fp>
    void operator()(Fp &fp, const Input &in, Output &out) const
    {
        for (int i = 0; i < 4; ++i)
        {
            const auto x = fp.load(in.f[i]), y = fp.load(in.f[i + 4]);
            const float square = fp.store_float(fp.add(fp.multiply(x, x), fp.multiply(y, y)));
            const auto scaled = fp.multiply(IVP_Fast_Math::isqrt_extended(fp, static_cast<double>(square), 2), fp.load(in.d[i]));
            out.f[i] = fp.store_float(scaled);
            out.d[i] = static_cast<double>(static_cast<int>(fp.compare(scaled, fp.load(in.d[i + 4]))));
        }
    }
};
struct Exponentials
{
    static const char *name() { return "exponentials"; }
    template <class Fp>
    void operator()(Fp &fp, const Input &in, Output &out) const
    {
        for (int i = 0; i < 4; ++i)
        {
            // from the inputs' digits, a third each: within 1, 45 and 128
            uint64_t bits;
            memcpy(&bits, &in.d[i], sizeof(bits));
            const double part = static_cast<double>(static_cast<int64_t>(bits << 12)) / 9223372036854775808.0,
                size = bits % 3 == 0 ? 1.0 : bits % 3 == 1 ? 45.0 : 127.9;
            const auto power = ivp_x87_exponential(fp, fp.multiply(fp.load(part), fp.load(size)));
            out.f[i] = fp.store_float(power);
            out.f[i + 4] = fp.store_float(fp.multiply(power, fp.load(in.f[i])));
        }
    }
};
template <class Sequence>
struct In_Floats
{
    static const char *name() { return Sequence::name(); }
    void operator()(IVP_X87_Quick &fp, const Input &in, Output &out) const
    {
        Floats_Only<IVP_X87_Quick> floats;
        Sequence()(floats, in, out);
        if (!floats.decided()) fp.store_double(fp.load(std::numeric_limits<double>::quiet_NaN()));
    }
    void operator()(IVP_X87_Arithmetic &, const Input &in, Output &out) const
    {
        Floats_Only<IVP_X87_Arithmetic> floats;
        Sequence()(floats, in, out);
    }
};
template <class Sequence>
void run_quick(int cases, double least = 95) { run_as<IVP_X87_Quick, In_Floats<Sequence> >(" quick", cases, least); }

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

const IVP_X87_Pair &as_pair(const IVP_X87_Pair &value) { return value; }
// a value of the quick arithmetic for Distance
IVP_X87_Pair as_pair(const IVP_X87_Near &value)
{
    const IVP_X87_Pair pair = {value.hi, 0, value.error};
    return pair;
}

// Random chains of operations, the model beside them: every value on the way has to keep its bound. A bound of the quick
// arithmetic is far below a float's unit, so a wrong one would hardly ever show in what is stored.
template <class Fast, class AsPair>
void chain_errors(const char *name, int cases, const AsPair &to_pair)
{
    static const char *const operations[] = {"sum", "difference", "product", "quotient", "root", "inverse root", "exponential", "double"};
    Distance distances[8];
    int counts[8] = {0};
    for (int i = 0; i < 8; ++i) distances[i].worst = 0, distances[i].inside = -1;
    for (int i = 0; i < cases; ++i)
    {
        const Input in = input(static_cast<Kind>(i % KINDS));
        IVP_X87_Certified look;
        IVP_X87_Arithmetic model;
        Fast fp;
        auto a = to_pair(fp, fp.load(in.d[0]));
        IVP_U_Float80 value = model.load(in.d[0]);
        for (int step = 1; step < 7; ++step)
        {
            const int operation = next() % 8;
            const double by = next() % 2 ? in.d[step] : static_cast<double>(in.f[step]);
            const auto b = fp.load(by);
            const IVP_U_Float80 beside = model.load(by);
            if (operation == 0) a = to_pair(fp, fp.add(a, b)), value = model.add(value, beside);
            else if (operation == 1) a = to_pair(fp, fp.subtract(b, a)), value = model.subtract(beside, value);
            else if (operation == 2) a = to_pair(fp, fp.multiply(a, b)), value = model.multiply(value, beside);
            else if (operation == 3) a = to_pair(fp, fp.divide(b, a)), value = model.divide(beside, value);
            else if (operation == 4) a = to_pair(fp, fp.square_root(fp.multiply(a, a))), value = model.square_root(model.multiply(value, value));
            else if (operation == 5)
            {
                const double square = fabs(by);
                a = to_pair(fp, fp.multiply(a, IVP_Fast_Math::isqrt_extended(fp, square, 2)));
                value = model.multiply(value, IVP_Fast_Math::isqrt_extended(model, square, 2));
            }
            else if (operation == 6)
            {
                const IVP_X87_Pair small = as_pair(a);
                if (!(fabs(small.hi) < 100)) continue;
                a = to_pair(fp, ivp_x87_exponential(fp, a)), value = model.exponential(value);
            }
            else a = to_pair(fp, fp.round_double(a)), value = model.round_double(value);
            IVP_X87_Pair now = as_pair(a);
            if (!fp.decided()) break;
            if (now.error == 0) now.error = 1e-300; // the model's number itself
            const double before = distances[operation].worst;
            distances[operation].worst = 0;
            distances[operation].look(look, now, value);
            // the last sums and stores allow for a 2^-20 of the bounds
            distances[operation].worst = fmax(before, distances[operation].worst / (1 + 1.0 / 1048576));
            ++counts[operation];
        }
    }
    std::printf("%-24s", name);
    for (int i = 0; i < 8; ++i)
    {
        std::printf(" %s %.3f", operations[i], distances[i].worst);
        if (!(distances[i].worst <= 1) || counts[i] < cases / 100) ++failures, std::printf(" (FAILED, %d)", counts[i]);
    }
    std::printf("\n");
}

void function_errors(int cases)
{
    Distance sine = {0, -1}, tangent = {0, -1}, power = {0, -1}, quick_power = {0, -1}, inverse = {0, -1}, quick_inverse = {0, -1};
    for (int i = 0; i < cases; ++i)
    {
        IVP_X87_Arithmetic model;
        double angle = ldexp(random_double(53, 0), -3 - static_cast<int>(next() % 4 ? next() % 3 : next() % 80));
        if (i % 16 == 0) angle = 0.2499999998 * (1 - ldexp(1.0, -static_cast<int>(next() % 50) - 1));
        {
            IVP_X87_Certified fp;
            sine.look(fp, fp.sine(angle), model.sine(model.load(angle)));
        }
        {
            const double exponent = 127.9 * random_double(53, 0) / (i % 2 ? 2 : 128);
            IVP_X87_Certified fp;
            power.look(fp, ivp_x87_exponential(fp, fp.load(exponent)), model.exponential(model.load(exponent)));
            IVP_X87_Quick quick;
            quick_power.look(fp, as_pair(ivp_x87_exponential(quick, quick.load(exponent))), model.exponential(model.load(exponent)));
        }
        {
            // the integer seed of the iteration is worst at 8/3 of a power of four, and leaves 2^-46.8 after two steps
            const double square = ldexp(i % 4 ? fabs(random_double(53, 1)) : 8.0 / 3 * (1 + ldexp(random_double(53, 0), -8)), 2 * (static_cast<int>(next() % 41) - 20));
            const int steps = 2 + static_cast<int>(next() % 2);
            IVP_X87_Certified fp;
            inverse.look(fp, IVP_Fast_Math::isqrt_extended(fp, fp.load(square), steps), IVP_Fast_Math::isqrt_extended(model, square, steps));
            IVP_X87_Quick quick;
            quick_inverse.look(fp, as_pair(IVP_Fast_Math::isqrt_extended(quick, square, steps)), IVP_Fast_Math::isqrt_extended(model, square, steps));
        }
        const double x = random_double(53, 2);
        double ratio = ldexp(random_double(53, 0), static_cast<int>(next() % 8 ? next() % 9 : next() % 90) - 6);
        if (i % 4 == 0) ratio = (static_cast<double>(next() % 33) + 0.5 * (next() % 2)) / 32 * (1 + ldexp(1.0, -2 - static_cast<int>(next() % 51)));
        if (ratio == 0) continue;
        const double y = next() % 2 ? x * ratio : x / ratio;
        IVP_X87_Certified fp;
        tangent.look(fp, fp.arctangent(y, x), model.arctangent(model.load(y), model.load(x)));
    }
    const Distance all[] = {sine, tangent, power, quick_power, inverse, quick_inverse};
    static const char *const names[] = {"sine", "arctangent", "exponential", "exponential, quick", "inverse root", "inverse root, quick"};
    for (int i = 0; i < 6; ++i)
    {
        std::printf("%-24s largest distance %.3f of the bound, %.3f without the closing rounding\n", names[i], all[i].worst, all[i].inside);
        if (!(all[i].worst < 1) || !(all[i].worst > 0.1)) ++failures;
    }
}
} // namespace

int main(int argc, char **argv)
{
    const int cases = argc > 1 ? std::atoi(argv[1]) : 400000;
    if (argc > 2) state = std::strtoull(argv[2], 0, 0);
    run<Sums>(cases);
    run<Dots>(cases);
    run<Dot_Order>(cases);
    run<Float_Sums>(cases);
    run<Pairs>(cases);
    run<Exact_Ties>(cases);
    for (int kind = 0; kind < KINDS; ++kind)
        for (int i = 0; i < cases / 8; ++i)
        {
            Input in = input(static_cast<Kind>(kind));
            if (i & 1) // an elimination: from[k] * factor cancels to[k] = in.d[k + 2]
                for (int k = 0; k < 8; k += 1 + next() % 3) in.d[(k + 2) % 8] = -in.d[1] * in.d[k];
            for (int way = 0; way < 6; ++way)
                if (!Rows::same(in, (way & 1) != 0, i % 9, way >> 1))
                {
                    if (failures++ < 5) printf("FAILED rows, %s, way %d, size %d\n", kind_names[kind], way, i % 9);
                }
        }
    printf("%-24s", "position, lanes");
    for (int kind = 0; kind < KINDS; ++kind) positions(static_cast<Kind>(kind), cases);
    printf("\n");
#if IVP_X87_POINT_LANES
    for (int kind = 0; kind < KINDS; ++kind) points(static_cast<Kind>(kind), cases / 2);
    for (int kind = 0; kind < KINDS; ++kind) functions(static_cast<Kind>(kind), cases / 2);
#endif
    run<Distances>(cases);
    run_quick<Distances>(cases);
    run<Exponentials>(cases);
    run_as<IVP_X87_Quick, Exponentials>(" quick", cases, 95);
    run_quick<Sums>(cases);
    run_quick<Dots>(cases);
    run_quick<Dot_Order>(cases);
    run_quick<Float_Sums>(cases);
    run_quick<Pairs>(cases);
    run_quick<Cubes>(cases);
    run_quick<Zero_Signs>(cases, 0);
    run_quick<Float_Difference>(cases, 0);
    run_quick<Float_Edges>(cases, 0);
    run_quick<Quotient>(cases);
    run_quick<Root>(cases);
    run_quick<Rounded_Between>(cases);
    run<Before_Cancelling>(cases);
    run<Float_Edges>(cases, 75); // sums of a few bits more than 53 end at ties
    run<Cubes>(cases);
    run<Zero_Signs>(cases, 85); // thirds that cancel are left to the model
    run<Float_Difference>(cases);
    run<Quat_Sums>(cases);
    run<Quat_Sum_Few>(cases);
    run<Quotient>(cases);
    run<Root>(cases);
    run<Inverse_Root<2> >(cases);
    run<Inverse_Root<3> >(cases);
    run<Rounded_Between>(cases);
    run<Angles>(cases);
    run<Arcs>(cases);
    function_errors(cases * 4);
    chain_errors<IVP_X87_Certified>("chains", cases * 4, [](IVP_X87_Certified &, const auto &value) { return IVP_X87_Certified::pair(value); });
    chain_errors<IVP_X87_Quick>("chains, quick", cases * 4, [](IVP_X87_Quick &, const IVP_X87_Near &value) { return value; });

    // Any other control goes to the model.
    const IVP_X87_Control narrow = {IVP_X87_Arithmetic::PRECISION_24, IVP_X87_Arithmetic::ROUND_NEAREST};
    IVP_X87_Control::set(narrow);
    const float third = ivp_x87_evaluate<float>("control", [](auto &fp, float &result) {
        result = fp.store_double(fp.divide(fp.load(1.0), fp.load(3.0))) == static_cast<double>(1.0f / 3.0f);
    });
    IVP_X87_Control::reset();
    if (third != 1) ++failures;

    std::printf("certified-arithmetic failures: %d\n", failures);
    return failures ? 1 : 0;
}
#endif

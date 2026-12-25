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
    run_as<IVP_X87_Careful, Sequence>(" careful", cases / 2, 99.99);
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

void angle_errors(int cases)
{
    Distance sine = {0, -1}, tangent = {0, -1};
    for (int i = 0; i < cases; ++i)
    {
        IVP_X87_Arithmetic model;
        double angle = ldexp(random_double(53, 0), -3 - static_cast<int>(next() % 4 ? next() % 3 : next() % 80));
        if (i % 16 == 0) angle = 0.2499999998 * (1 - ldexp(1.0, -static_cast<int>(next() % 50) - 1));
        {
            IVP_X87_Certified fp;
            sine.look(fp, fp.sine(angle), model.sine(model.load(angle)));
        }
        const double x = random_double(53, 2);
        double ratio = ldexp(random_double(53, 0), static_cast<int>(next() % 8 ? next() % 9 : next() % 90) - 6);
        if (i % 4 == 0) ratio = (static_cast<double>(next() % 33) + 0.5 * (next() % 2)) / 32 * (1 + ldexp(1.0, -2 - static_cast<int>(next() % 51)));
        if (ratio == 0) continue;
        const double y = next() % 2 ? x * ratio : x / ratio;
        IVP_X87_Certified fp;
        tangent.look(fp, fp.arctangent(y, x), model.arctangent(model.load(y), model.load(x)));
    }
    const Distance all[] = {sine, tangent};
    static const char *const names[] = {"sine", "arctangent"};
    for (int i = 0; i < 2; ++i)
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
#endif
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
    angle_errors(cases * 4);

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

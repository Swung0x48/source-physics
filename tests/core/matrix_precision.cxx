#if IVP_X87_CERTIFICATES && !defined(near)
#define near
#define IVP_TEST_NEAR
#endif
#include <ivp_physics.hxx>
#include <ivu_fpu.hxx>
#include <ivu_evaluation.hxx>
#if IVP_X87_CERTIFICATES && (defined(__x86_64__) || defined(_M_X64))
#include <ivu_x87_vectors.hxx>
#endif
#include <ivu_matrix_macros.hxx>
#include <ivu_region.hxx>
#include <float.h>
#include <stdio.h>

#ifdef IVP_TEST_NEAR
#ifndef near
#error The caller's near macro must survive IVP includes
#endif
#undef near
#undef IVP_TEST_NEAR
#endif

static unsigned reads;
static unsigned short control_word = 0x037f;

static unsigned short read_control_word()
{
    ++reads;
    return control_word;
}

static void write_control_word(unsigned short word)
{
    control_word = word;
}

#define CHECK(condition) do { if (!(condition)) { printf("Failed at line %d: %s\n", __LINE__, #condition); return 1; } } while (0)

#if IVP_ENABLE_X87_EMULATION
static IVP_U_Float80 extended_difference(IVP_X87_Arithmetic &context, double a, double b)
{
    IVP_Eval::Borrowed fp(context);
    return fp.store_extended(fp(1.0) - fp(a) * fp(b));
}
#endif

template <class Point>
static int check_point()
{
    Point p, q;
    p.set(1, 2, 3);
    q.set(4, 5, 6);
    CHECK(p.dot_product(&q) == 32);
    CHECK(p.quad_length() == 14);
    p.inline_calc_cross_product(&p, &q);
    CHECK(p.k[0] == -3 && p.k[1] == 6 && p.k[2] == -3);

    p.set_to_zero();
    CHECK(p.normize() == IVP_FAULT);
    CHECK(p.real_length_plus_normize() == 0);
    p.set(3, 4, 0);
    CHECK(p.real_length_plus_normize() == 5);
    p.set(3, 4, 0);
    CHECK(p.fast_normize() == IVP_OK);
    p.set(3, 4, 0);
    IVP_Eval eval;
    reads = 0;
    CHECK(eval.store_double(eval.dot_product(&p, &q)) == 32);
    CHECK(eval.store_double(eval.quad_length(&p)) == 25);
    CHECK(eval.store_double(eval.real_length(&p)) == 5);
    CHECK(reads == 0);
    reads = 0;
    CHECK(p.normize() == IVP_OK);
    CHECK(reads == IVP_ENABLE_X87_EMULATION);
    CHECK(IVP_Inline_Math::fabsd(p.quad_length() - 1.0) < 1e-6);

#if IVP_ENABLE_X87_EMULATION
    // A small tangential component breaks the halfway tie in friction easing.
    const float small = 1.0f / (1 << 28);
    p.set(small, 0, 0.5f);
    q.set(small, 0, 1);
    const IVP_Eval::Value delta = eval.dot_product(&p, &q);
    const IVP_Eval::Value initial = eval(0.5f + 0.5f * FLT_EPSILON);
    CHECK(eval.store_float(initial + delta) == 1.0f + FLT_EPSILON);
    CHECK(eval.store_float(initial + eval.spill_double(delta)) == 1.0f);

    // Z and Y must cancel before the unit X component is accumulated.
    const float large = 1.0e30f;
    p.set(1, -large, large);
    q.set(1, 1, 1);
    IVP_X87_Arithmetic fp(IVP_X87_Control::current());
    reads = 0;
    CHECK(fp.store_double(p.dot_product_extended(fp, &q)) == 1);
    const IVP_U_Float80 wide[3] = { fp.load(large), fp.load(1), fp.load(-large) };
    CHECK(fp.store_double(ivp_point_dot<2, 0, 1>(fp, wide, q.k)) == 1);
    CHECK(fp.store_double(ivp_point_dot<1, 2, 0>(fp, wide, q.k)) == 0);
    CHECK(fp.store_double(q.quad_length_extended(fp)) == 3);
    CHECK(reads == 0);
#endif
    return 0;
}

#if IVP_X87_CERTIFICATES
// Test intermediate bounds independently of the final float store. Split
// the model register before subtraction to keep the low eleven bits.
static bool contains(IVP_Float_Bounds::Value estimate, const IVP_X87_Value &exact)
{
    const uint64_t bits = exact.value.get_significand();
    const unsigned se = exact.value.get_sign_exponent();
    const int exponent = int(se & 0x7fff) - 16383 - 63;
    const double sign = se & 0x8000 ? -1 : 1;
    const double high = ldexp(sign * double(bits >> 32), exponent + 32);
    const double low = ldexp(sign * double(bits & 0xffffffffu), exponent);
    return fabs((high - estimate.center) + low) <= estimate.radius;
}

static int check_float_bounds()
{
    IVP_FPU_Precision_Scope extended(64);
    IVP_Eval model;
    unsigned state = 1;
    for (int i = 0; i < 20000; ++i)
    {
        double x[4];
        for (int j = 0; j < 4; ++j)
        {
            state = 1664525u * state + 1013904223u;
            x[j] = ldexp(double(state) - 2147483648.0, int(state % 120) - 92);
        }
        if (i % 4 == 0) x[2] = x[0];
        if (i % 8 == 0) x[3] = x[1];
        IVP_Float_Bounds trial;
        const IVP_Float_Bounds::Value a = trial(x[0]) * trial(x[1]) - trial(x[2]) * trial(x[3]);
        const IVP_X87_Value b = model(x[0]) * model(x[1]) - model(x[2]) * model(x[3]);
        CHECK(contains(a, b));
        const IVP_Float_Bounds::Value s = trial.spill_double(a) * trial(x[0]) + trial(x[3]);
        const IVP_X87_Value t = model.spill_double(b) * model(x[0]) + model(x[3]);
        CHECK(contains(s, t));
        const double axis[3] = {x[3], x[2], x[1]};
        const IVP_Float_Bounds::Value dot = trial.dot<2, 0, 1>(x, axis);
        const IVP_X87_Value expected = model.dot<2, 0, 1>(x, axis);
        CHECK(contains(dot, expected));
        const IVP_Float_Bounds::Value wide[] = {a, s, dot};
        const IVP_U_Float80 exact[] = {b.value, t.value, expected.value};
        CHECK(contains(trial.dot<1, 2, 0>(wide, axis), model.dot<1, 2, 0>(exact, axis)));
        if (i % 2 == 0)
        {
            const IVP_Float_Bounds::Value root = trial.square_root(s * s);
            const IVP_X87_Value reference = model.square_root(t * t);
            if (trial.decided()) CHECK(contains(root, reference));
        }
        const float stored = trial.store_float(s);
        if (trial.decided())
        {
            const float actual = model.store_float(t);
            CHECK(memcmp(&stored, &actual, sizeof(float)) == 0);
        }
    }
    return 0;
}
#endif

int main()
{
    IVP_Region region;
    IVP_Region_Scope scope(&region);
#if IVP_X87_CERTIFICATES
    CHECK(check_float_bounds() == 0);
#endif
    ivp_set_fpu_control_word_callbacks(read_control_word, write_control_word);
    {
        reads = 0;
        IVP_Eval eval;
        IVP_Eval::Value sum = eval(3.0);
        sum = sum + eval(2.0) * eval(-4.0);
        CHECK(sum < eval(0.0) && eval.absolute(sum) >= eval(5.0));
        CHECK(eval.store_double(sum / eval(2.0)) == -2.5);
        const IVP_Eval::Value wide = eval(16777216.0) + eval(1.0);
        CHECK(eval.store_float(wide) == 16777216.0f);
        CHECK(eval.return_float(sum) == -5.0f);
        CHECK(eval(0.0) > sum && !(sum > sum));
        CHECK(eval.store_double(eval.spill_float(wide)) == 16777216.0);
        CHECK(eval.truncate_int(eval(-2.875)) == -2);
        CHECK(eval.store_double(-sum) == 5.0);
#ifndef IVP_NO_DOUBLE
        CHECK(eval.store_double(wide) == 16777217.0);
#endif
        CHECK(reads == IVP_ENABLE_X87_EMULATION);
        CHECK(eval.store_double(eval.cosine(eval(0.0))) == 1.0);
        CHECK(eval.store_double(eval.square_root(eval(9.0))) == 3.0);
        CHECK(eval.store_double(eval.arctangent(eval(0.0), eval(1.0))) == 0.0);
        CHECK(eval.store_double(eval.exponential(eval.logarithm(eval(1.0)))) == 1.0);
#if IVP_ENABLE_X87_EMULATION
        CHECK(reads == 1);
        const IVP_Eval::Value below = eval(1.0) - eval(1.0 / 18014398509481984.0);
        CHECK(eval.truncate_int(below) == 0);
        CHECK(eval.truncate_int(eval.spill_double(below)) == 1);
        CHECK(eval.store_float(eval(16777219.0)) == 16777220.0f);
        IVP_X87_Arithmetic up(IVP_X87_Arithmetic::PRECISION_64, IVP_X87_Arithmetic::ROUND_UP);
        const IVP_U_Float80 fraction = up.load(1.25);
        CHECK(up.store_double(up.round_integer(fraction, IVP_X87_Arithmetic::ROUND_TO_ZERO)) == 1.0);
        CHECK(up.store_double(up.round_integer(fraction)) == 2.0);
        const double d = 1.0 / 134217728.0;
        sum = eval(1.0) - eval(1.0 + d) * eval(1.0 - d);
        CHECK(eval.store_double(sum) == d * d);
        CHECK(eval.store_double(eval(extended_difference(eval.context(), 1.0 + d, 1.0 - d))) == d * d);
        IVP_X87_Arithmetic narrow(IVP_X87_Arithmetic::PRECISION_53);
        CHECK(narrow.store_double(extended_difference(narrow, 1.0 + d, 1.0 - d)) == 0.0);
        CHECK(narrow.get_exception_flags() & IVP_X87_Arithmetic::EXCEPTION_INEXACT_RESULT);
        CHECK(reads == 1);
#endif
    }
    CHECK(check_point<IVP_U_Float_Point>() == 0);
#if IVP_ENABLE_X87_EMULATION
    {
        IVP_FPU_Precision_Scope extended(64);
        IVP_U_Float_Point p;
        p.set(1, 1.0f / (1u << 27), 1.0f / (1u << 27));
        // Win32 can return a wider value in ST(0). Test the two
        // binary64 stores, including the tie, after the caller spills.
        volatile double stored = p.quad_length();
        CHECK(stored == 1);
        p.k[2] = 1.0f / (1u << 26);
        stored = p.quad_length();
        CHECK(stored == 1.0 + 1.0 / (1u << 26) / (1u << 26));
        // Another halfway case, two units above one.
        p.set(1, 3.0f / (1u << 27), 1.0f / (1u << 27));
        stored = p.quad_length();
        CHECK(stored == 1.0 + 2.0 / (1u << 26) / (1u << 26));
    }
#endif
#if IVP_ENABLE_X87_EMULATION
    {
        // The products differ by one, below a float ULP at this magnitude.
        IVP_U_Float_Point left, right;
        left.set(4099, 4098, 4099);
        right.set(4098, 4097, 4098);
        reads = 0;
        left.inline_calc_cross_product(&left, &right);
        CHECK(reads == 1);
        CHECK(left.k[0] == 1 && left.k[1] == 0 && left.k[2] == -1);
    }
#endif
#if IVP_X87_CERTIFICATES
    {
#if defined(__x86_64__) || defined(_M_X64)
        if (IVP_X87_Control::has_lanes() && ivp_x87_can_certify(IVP_X87_Control::current()))
        {
            const double small = 1.0 / (1u << 27) / (1u << 28);
            const double row[3] = {1, 0, small};
            const double *rows[3] = {row, row, row};
            const double origin[3] = {-1, -1, -1};
            const float position[3] = {1, 0, 1};
            double result[3];
            CHECK(ivp_x87_position_lanes<false>(rows, origin, position, result));
            CHECK(result[0] == small);
            CHECK(ivp_x87_position_lanes<true>(rows, origin, position, result));
            CHECK(result[0] == 0);
        }
#endif
        IVP_Certified_Eval projection;
        IVP_U_Float_Point normal, speed;
        normal.set(1, 1, 1);
        speed.set(1.0f / (1u << 27) / (1u << 28), 1, -1);
        const IVP_Certified_Eval::Value value = projection.dot_product(&normal, &speed);
        CHECK(value >= projection(speed.k[0]));
        CHECK(!(projection(0.0) >= value));
        CHECK(projection.store_double(value) == speed.k[0]);
        CHECK(projection.decided());
        const IVP_Certified_Eval::Value negative = projection(-1.25);
        CHECK(projection.return_double(projection.absolute(negative) * negative) == -1.5625);
        CHECK(!(projection.absolute(negative) * negative >= projection(0.0)));
        CHECK(projection.decided());
        const double step = 1.0 / 134217728;
        const IVP_Certified_Eval::Value product = projection.product(1 + step, 1 - step);
        const double residual = projection.store_double(product - projection(1.0));
        CHECK(!projection.decided() || residual == -step * step);
        IVP_Rounded_Eval refined;
        CHECK(refined.store_double(refined.product(1 + step, 1 - step) - refined(1.0)) == -step * step);
        CHECK(refined.decided());
        IVP_Float_Bounds simple;
        const IVP_Float_Bounds::Value projected = simple.dot_product(&normal, &speed);
        CHECK(!simple.greater(projected, simple(speed.k[0])));
        CHECK(!simple.decided());
        IVP_Float_Bounds lengths;
        CHECK(lengths.store_float(lengths.square_root(lengths(0.0))) == 0);
        CHECK(lengths.store_float(lengths.square_root(lengths(9.0) + lengths(16.0))) == 5);
        CHECK(lengths.decided());
        CHECK(lengths.square_root(lengths(1.0) - lengths(1.0)).center == 0);
        CHECK(lengths.decided());
        lengths.square_root((lengths(0.5) + lengths(0.5)) - lengths(1.0));
        CHECK(!lengths.decided());
        IVP_Float_Bounds slots;
        CHECK(slots.truncate_int(slots(1.75)) == 1 && slots.decided());
        slots.truncate_int(slots(1.25) + slots(0.75));
        CHECK(!slots.decided());
        IVP_Float_Bounds endpoint;
        const IVP_Float_Bounds::Value close = {2.0, 1e-20};
        endpoint.truncate_int(close);
        CHECK(!endpoint.decided());
        IVP_Float_Bounds large;
        large.truncate_int(large(1e20));
        CHECK(!large.decided());
        IVP_Float_Bounds damping;
        CHECK(damping.below(damping(0.125), 0.25));
        CHECK(!damping.below(damping(0.125) + damping(0.125), 0.25));
        CHECK(!damping.decided());
        IVP_Float_Bounds bounds;
        const double half = 1.0 / (1u << 24);
        const double inputs[] = {-0.0, 0.0, -1.0, 1.0 + half, 1.0 + 3 * half, 1e-38, 1e38};
        for (unsigned k = 0; k < sizeof(inputs) / sizeof(*inputs); ++k)
        {
            IVP_Float_Bounds trial;
            const float stored = trial.store_float(trial(inputs[k]));
            float expected;
            CHECK(trial.decided() == x87_cert_to_float(inputs[k], 0, &expected));
            if (trial.decided()) CHECK(!memcmp(&stored, &expected, sizeof(stored)));
        }
        CHECK(bounds.store_float(bounds(1.0) + bounds(half * 0.5)) == 1.0f);
        CHECK(bounds.decided());
        bounds.store_float(bounds(1.0) + bounds(half));
        CHECK(!bounds.decided());
        IVP_Float_Bounds cancellation;
        const IVP_Float_Bounds::Value wide = cancellation.spill_double(cancellation(1.0) + cancellation(half * half));
        cancellation.store_float(wide - cancellation(1.0));
        CHECK(!cancellation.decided());
        // The double spill can land on a float midpoint even when
        // the extended value differs from it.
        IVP_Float_Bounds spill;
        const IVP_Float_Bounds::Value midpoint = spill(1.0 + half) - spill(half * half * half);
        spill.store_float(spill.spill_double(midpoint));
        CHECK(!spill.decided());
    }
#endif
#if IVP_ENABLE_X87_EMULATION && !defined(IVP_NO_DOUBLE)
    {
        IVP_FPU_Precision_Scope precise(64);
        IVP_U_Hesse plane;
        plane.set(3, 4, 0);
        plane.hesse_val = 10;
        plane.normize();
        CHECK(plane.k[0] == 0.6 && plane.k[1] == 0.8 && plane.hesse_val == 2);
    }
#endif
    CHECK(check_point<IVP_U_Point>() == 0);
#if IVP_ENABLE_X87_EMULATION
    {
        IVP_FPU_Precision_Scope extended(64);
        IVP_U_Point point, end;
        point.set(3, 4, 0);
        CHECK(point.real_length() == 5);
        end.set(-3, -4, -0.0);
        point.set_interpolate(&point, &end, 0.5);
        CHECK(point.k[0] == 0 && point.k[1] == 0 && point.k[2] == 0);
        IVP_U_Matrix3 row, column;
        row.init3();
        column.init3();
        row.set_elem(0, 0, 1.0);
        row.set_elem(0, 1, 1.0 / (1u << 27) / (1u << 28));
        row.set_elem(0, 2, -1.0);
        column.set_elem(1, 0, 1.0);
        column.set_elem(2, 0, 1.0);
        row.mmult3(&column, &column);
        CHECK(column.get_elem(0, 0) == row.get_elem(0, 1));
        IVP_U_Matrix3 a, b;
        a.init3();
        b.init3();
        a.set_elem(0, 2, 3);
        b.set_elem(2, 1, -2);
        a.mmult3(&b, &a);
        CHECK(a.get_elem(0, 1) == -6);
        CHECK(a.get_elem(2, 1) == -2);
        IVP_U_Matrix3 output;
        a.mimult3(&b, &output);
        CHECK(output.get_elem(2, 1) == -2);
    }
#endif
    {
        IVP_U_Point out;
        IVP_U_Float_Point by;
        out.set(1, 2, -3);
        by.set(3, 4, 5);
        out.add_multiple(&by, 0.5);
        CHECK(out.k[0] == 2.5 && out.k[1] == 4 && out.k[2] == -0.5);
        out.add_multiple(&out, -1);
        CHECK(out.k[0] == 0 && out.k[1] == 0 && out.k[2] == 0);
    }
    {
        IVP_U_Matrix m;
        m.init();
        m.set_elem(0, 1, 2);
        m.vv.set(1, 2, 3);
        IVP_U_Point p;
        p.set(2, 3, 4);
        reads = 0;
        m.vmult4(&p, &p);
        CHECK(reads == IVP_ENABLE_X87_EMULATION);
        CHECK(p.k[0] == 9 && p.k[1] == 5 && p.k[2] == 7);
        m.vimult4(&p, &p);
        CHECK(p.k[0] == 8 && p.k[1] == 19 && p.k[2] == 4);
        IVP_U_Float_Point f;
        f.set(2, 3, 4);
        m.vmult3(&f, &f);
        CHECK(f.k[0] == 8 && f.k[1] == 3 && f.k[2] == 4);
        m.vimult3(&f, &f);
        CHECK(f.k[0] == 8 && f.k[1] == 19 && f.k[2] == 4);
        // Exercise both directions, including
        // in-place writes and a component outside the certificate range.
        for (int i = 1; i <= 128; ++i)
        {
            const double a = i == 128 ? 1e100 : i * (1.0 / 257);
            p.set(a, -a, a);
            m.vmult3(&p, &p);
            CHECK(p.k[0] == -a && p.k[1] == -a && p.k[2] == a);
            m.vimult3(&p, &p);
            CHECK(p.k[0] == -a && p.k[2] == a);
        }
    }
    {
        IVP_U_Matrix3 matrix;
        matrix.init3();
        matrix.set_elem(0, 1, 2);
        const IVP_FLOAT a[3] = { 1, 2, 3 }, b[3] = { 4, 5, 6 };
        IVP_Eval eval;
        IVP_Eval::Vector cross;
        reads = 0;
        eval.cross(a, b, cross);
        CHECK(eval.store_double(eval(cross[0])) == -3);
        CHECK(eval.store_double(eval(cross[1])) == 6);
        CHECK(eval.store_double(eval(cross[2])) == -3);
        CHECK(eval.store_double(eval.dot<2, 0, 1>(cross, a)) == 0);
        CHECK(eval.store_double(eval.square<1, 0, 2>(cross)) == 54);
        CHECK(eval.store_double(eval.project<false, 0, 2, 1>(&matrix, cross, 0)) == 9);
        CHECK(eval.store_double(eval.project<true, 2, 1, 0>(&matrix, b, 1)) == 13);
        const IVP_DOUBLE large = 1.0e30;
        const IVP_DOUBLE terms[3] = {large, 1, -large}, ones[3] = {1, 1, 1};
        CHECK(eval.store_double(eval.dot<2, 0, 1>(terms, ones)) == 1);
        CHECK(eval.store_double(eval.dot<1, 2, 0>(terms, ones)) == 0);
#if IVP_X87_CERTIFICATES
        for (int j = 1; j <= 1024; ++j)
        {
            const double n = j * (1.0 / 16);
            IVP_Rounded_Eval retry;
            const double stored = ivp_stored_inverse_root(retry, retry(n));
            CHECK(!retry.decided() || stored == ivp_stored_inverse_root(eval, eval(n)));
        }
#endif
        for (int steps = 0; steps <= 3; ++steps)
        {
            const IVP_Eval::Value x = eval(1.0) + eval(0.125);
            cross[0] = eval.store_extended(eval.isqrt(x, steps));
#if IVP_ENABLE_X87_EMULATION
            IVP_X87_Arithmetic reference;
            const IVP_U_Float80 expected = IVP_Fast_Math::isqrt_extended(reference, 1.125, steps);
            CHECK(reference.compare(cross[0], expected) == IVP_X87_Arithmetic::EQUAL);
#else
            CHECK(cross[0] == IVP_Fast_Math::isqrt(1.125, steps));
#endif
        }
        CHECK(reads == 0);
    }
#if IVP_ENABLE_X87_EMULATION
    {
        IVP_X87_Arithmetic fp(IVP_X87_Control::current());
        IVP_U_Matrix3 matrix;
        matrix.init3();
        matrix.set_elem(0, 1, 2);
        const IVP_FLOAT point[3] = { 3, 4, 5 };
        CHECK(fp.store_double(ivp_matrix_projection<false, 0, 2, 1>(fp, &matrix, point, 0)) == 11);
        CHECK(fp.store_double(ivp_matrix_projection<true, 2, 1, 0>(fp, &matrix, point, 1)) == 10);
    }
#endif
#if !IVP_ENABLE_X87_EMULATION && !defined(IVP_NO_DOUBLE) && defined(FLT_EVAL_METHOD) && FLT_EVAL_METHOD == 0
    // A fused multiply-subtract would retain the low bits of the first product.
    volatile double delta = 1.0 / 134217728.0;
    IVP_U_Point p, q, cross;
    p.set(0, 1.0 + delta, 1);
    q.set(0, 1, 1.0 - delta);
    cross.inline_calc_cross_product(&p, &q);
    CHECK(cross.k[0] == 0.0);
#endif
#if IVP_ENABLE_X87_EMULATION && !defined(IVP_NO_DOUBLE)
    {
        // Both products round to the same binary64 value before subtraction.
        IVP_U_Point left, right;
        left.set(134217731.0, 134217730.0, 134217731.0);
        right.set(134217730.0, 134217729.0, 134217730.0);
        reads = 0;
        left.calc_cross_product(&left, &right);
        CHECK(reads == 1);
        CHECK(left.k[0] == 1 && left.k[1] == 0 && left.k[2] == -1);
    }
    {
        // Extended sum lands on the binary64 midpoint and double-rounds to even.
        const IVP_DOUBLE dt = 105.10215153452009 - 105.10060634464025;
        IVP_U_Point base, out, ddelta;
        IVP_U_Float_Point fdelta;
        base.set(394.46997350047332, 17.183529227102863, -37.985797882108891);
        fdelta.set(0.48264431953430176f, -0.30915454030036926f, -0.027904031798243523f);
        ddelta.set(&fdelta);
        reads = 0;
        out.add_multiple(&base, &fdelta, dt);
        CHECK(reads == 1);
        CHECK(out.k[2] == -37.985840999136428);
        out.set(&base);
        reads = 0;
        out.add_multiple(&fdelta, dt);
        CHECK(reads == 1);
        CHECK(out.k[2] == -37.985840999136428);
        out.set(&base);
        reads = 0;
        out.add_multiple(&out, &ddelta, dt);
        CHECK(reads == 1);
        CHECK(out.k[2] == -37.985840999136428);
        out.set(&base);
        reads = 0;
        out.add_multiple(&ddelta, dt);
        CHECK(reads == 1);
        CHECK(out.k[2] == -37.985840999136428);
        IVP_FPU_Precision_Scope scope(53);
        out.add_multiple(&base, &fdelta, dt);
        CHECK(out.k[2] == -37.985840999136435);
    }
    {
        // Binary64 product cancels onto the float midpoint; extended stays below it.
        const IVP_DOUBLE impulse = -0.14365405028701284;
        IVP_U_Float_Point base, delta, out;
        base.set(-0.047642745077610016f, 0.25f, -0.5f);
        delta.set(-0.33164915442466736f, 1.0f, -2.0f);
        reads = 0;
        out.add_multiple(&base, &delta, impulse);
        CHECK(reads == 1);
        CHECK(out.k[0] == -7.702435911305372e-10f);
        out.set(&base);
        reads = 0;
        out.add_multiple(&delta, impulse);
        CHECK(reads == 1);
        CHECK(out.k[0] == -7.702435911305372e-10f);
        out.set(&base);
        reads = 0;
        out.add_multiple(&out, &delta, impulse);
        CHECK(reads == 1);
        CHECK(out.k[0] == -7.702435911305372e-10f);
        IVP_U_Float_Point cancel;
        cancel.set(1.0f, -2.0f, 1e38f);
#if IVP_POINT_MULTIPLE_LANES
        if (IVP_X87_Control::has_lanes())
        {
            const float original[] = {1.0f, -2.0f, 1e38f};
            CHECK(!ivp_try_point_multiple(cancel.k, 1e150, cancel.k, cancel.k));
            CHECK(!memcmp(original, cancel.k, sizeof(original)));
        }
#endif
        cancel.add_multiple(&cancel, -1.0);
        for (int i = 0; i < 3; ++i) CHECK(cancel.k[i] == 0.0f);
        IVP_FPU_Precision_Scope scope(53);
        out.add_multiple(&base, &delta, impulse);
        CHECK(out.k[0] == -7.70243535619386e-10f);
    }
    {
        IVP_U_Float_Point left, right;
        IVP_U_Point difference;
        left.set(-0.0f, 1.0f, 1.0f);
        right.set(0.0f, 1.0f, 1.0f / (1u << 27) / (1u << 28));
        difference.subtract(&left, &right);
        CHECK(difference.k[0] == 0 && difference.k[1] == 0 && difference.k[2] == 1);
        right.k[2] = 0;
        difference.subtract(&left, &right);
        const double negative_zero = -0.0;
        CHECK(memcmp(&difference.k[0], &negative_zero, sizeof(double)) == 0);
#if IVP_X87_CERTIFICATES
        reads = 0;
        const IVP_X87_Control control = IVP_X87_Control::current();
        IVP_U_Point reverse;
        ivp_subtract_points(difference.k, left.k, right.k, control);
        ivp_subtract_points(reverse.k, right.k, left.k, control);
        CHECK(reads == 1 && reverse.k[2] == -difference.k[2]);
#endif
        IVP_X87_Arithmetic arithmetic(IVP_X87_Control::current());
        for (int gap = 0; gap <= 149; ++gap)
        {
            const float tail = float(ldexp(1.0 + 1.0 / (1u << 21), -gap));
            left.set(1, -1, 0);
            right.set(tail, -tail, tail);
            IVP_U_Point actual;
            actual.subtract(&left, &right);
            for (int i = 0; i < 3; ++i)
            {
                const IVP_U_Float80 d = arithmetic.subtract(arithmetic.load(left.k[i]), arithmetic.load(right.k[i]));
                CHECK(actual.k[i] == arithmetic.store_double(d));
            }
        }
        left.set(16777216.0f, -16777216.0f, 1.0f);
        right.set(-1.0f, 1.0f, 0.25f);
        reads = 0;
        difference.subtract(&left, &right);
        CHECK(reads == 1);
        CHECK(difference.k[0] == 16777217.0 && difference.k[1] == -16777217.0);
        CHECK(difference.k[2] == 0.75);
        IVP_FPU_Precision_Scope scope(24);
        difference.subtract(&left, &right);
        CHECK(difference.k[0] == 16777216.0 && difference.k[1] == -16777216.0);
    }
    {
        IVP_FPU_Precision_Scope extended(64);
        IVP_U_Quat unit;
        unit.x = unit.y = unit.z = unit.w = 0.5;
        unit.fast_normize_quat();
        CHECK(unit.x == 0.5 && unit.y == 0.5 && unit.z == 0.5 && unit.w == 0.5);
        unit.x = unit.y = unit.z = 0;
        unit.w = 1 + 2 * P_DOUBLE_RES;
        unit.fast_normize_quat();
        CHECK(fabs(unit.w - 1) <= P_DOUBLE_RES);
    }
    {
        IVP_FPU_Precision_Scope scope(24);
        IVP_U_Quat q;
        q.w = 0.9995005f;
        q.fast_normize_quat();
        CHECK(IVP_Inline_Math::fabsd(q.w - 1.0) < 1e-6);
        q.w = 0.9995002f;
        q.fast_normize_quat();
        CHECK(IVP_Inline_Math::fabsd(q.w - 1.0) < 1e-6);
    }
#endif
    IVP_U_Matrix a, b, inverse;
    a.init();
    a.set_elem(0, 0, 2);
    a.set_elem(0, 1, 1);
    a.set_elem(2, 2, 4);
    a.vv.set(5, 3, 8);
    reads = 0;
    CHECK(inverse.real_invert(&a) == IVP_OK);
    CHECK(reads == IVP_ENABLE_X87_EMULATION);
    CHECK(inverse.vv.k[0] == -1 && inverse.vv.k[1] == -3 && inverse.vv.k[2] == -2);

    b.init();
    b.set_elem(0, 1, 2);
    b.vv.set(1, 2, 1);
    reads = 0;
    a.mi2mult4(&b, &a);
    CHECK(reads == IVP_ENABLE_X87_EMULATION);
    CHECK(a.get_elem(0, 0) == 4 && a.get_elem(1, 0) == 2);
    CHECK(a.vv.k[0] == -1 && a.vv.k[1] == -1 && a.vv.k[2] == 4);

    {
        IVP_U_Matrix m1, m2, prod, invprod;
        m1.init();
        m1.set_elem(0, 1, 2);
        m1.vv.set(3, 4, 5);
        m2.init();
        m2.set_elem(1, 2, 3);
        m2.vv.set(1, 2, 3);
        reads = 0;
        m1.mmult4(&m2, &prod);
        CHECK(reads == IVP_ENABLE_X87_EMULATION);
        CHECK(prod.get_elem(0, 2) == 6 && prod.vv.k[0] == 8 && prod.vv.k[1] == 6 && prod.vv.k[2] == 8);
        IVP_U_Matrix aliased = m1;
        aliased.mmult4(&m2, &aliased);
        CHECK(aliased.get_elem(0, 2) == 6 && aliased.vv.k[0] == 8 && aliased.vv.k[1] == 6 && aliased.vv.k[2] == 8);

        reads = 0;
        m1.mimult4(&m2, &invprod);
        CHECK(reads == IVP_ENABLE_X87_EMULATION);
        CHECK(invprod.get_elem(1, 2) == 3 && invprod.vv.k[0] == -2 && invprod.vv.k[1] == -6 && invprod.vv.k[2] == -2);
        aliased = m1;
        aliased.mimult4(&m2, &aliased);
        CHECK(aliased.get_elem(1, 2) == 3 && aliased.vv.k[0] == -2 && aliased.vv.k[1] == -6 && aliased.vv.k[2] == -2);

        IVP_U_Matrix3 r3;
        reads = 0;
        m1.mimult3(&m2, &r3);
        CHECK(reads == IVP_ENABLE_X87_EMULATION);
        CHECK(r3.get_elem(1, 0) == 2 && r3.get_elem(1, 2) == 3);

        IVP_U_Point pt, out;
        pt.set(4, 6, 8);
        reads = 0;
        m1.vimult4(&pt, &out);
        CHECK(reads == IVP_ENABLE_X87_EMULATION);
        CHECK(out.k[0] == 1 && out.k[1] == 4 && out.k[2] == 3);
        m1.vimult4(&pt, &pt);
        CHECK(pt.k[0] == 1 && pt.k[1] == 4 && pt.k[2] == 3);
    }

    {
        IVP_U_Quat a, b;
        a.x = a.y = a.z = 0;
        a.w = 1;
        b = a;
        // Around the switch to spherical interpolation, both directions
        // must follow the short arc even with an aliased destination.
        for (int i = 1; i <= 100; ++i)
        {
            const double angle = i * 0.002;
            b.x = sin(angle);
            b.w = cos(angle);
            b.set_interpolate_smoothly(&a, &b, 0.5);
            CHECK(fabs(b.x - sin(angle * 0.5)) < 1e-6);
            CHECK(fabs(b.w - cos(angle * 0.5)) < 1e-6);
        }
        for (int i = 0; i < 64; ++i)
        {
            b.w = (i & 1) ? -1 : 1;
            b.x = i / 4096.0;
            IVP_U_Quat out = a;
            out.set_interpolate_smoothly(&out, &b, 0.5);
            CHECK(out.w > 0.999 && out.y == 0 && out.z == 0);
            CHECK((i & 1) ? out.x < 0 : out.x >= 0);
            IVP_U_Matrix3 m;
            out.set_matrix(&m);
            CHECK(m.get_elem(0, 0) == 1);
        }
    }
    IVP_U_Quat rotation;
    a.init();
    reads = 0;
    rotation.set_quaternion(&a);
    CHECK(reads == IVP_ENABLE_X87_EMULATION);
    CHECK(rotation.w == 1.0 && rotation.x == 0.0 && rotation.y == 0.0 && rotation.z == 0.0);
    a.set_elem(0, 0, -1);
    a.set_elem(1, 1, -1);
    reads = 0;
    rotation.set_quaternion(&a);
    CHECK(reads == IVP_ENABLE_X87_EMULATION);
    CHECK(rotation.w == 0.0 && rotation.z == 1.0);

    IVP_U_Float_Point inertia;
    inertia.set(130.03935241699219f, 130.036865234375f, 0.82603561878204346f);
    reads = 0;
    const IVP_DOUBLE quad_inertia = inertia.quad_length();
    CHECK(reads == IVP_ENABLE_X87_EMULATION);
    CHECK(quad_inertia > 33820.501 && quad_inertia < 33820.502);
    reads = 0;
    const IVP_FLOAT clamped_inertia = (IVP_FLOAT)(inertia.real_length() * 0.03f);
    CHECK(reads == IVP_ENABLE_X87_EMULATION);
    CHECK(clamped_inertia == 5.5171051025390625f);

    IVP_U_Float_Point angles;
    angles.set(0, 0, 1);
    {
        IVP_U_Float_Point zero;
        zero.set(0, 0, 0);
        rotation.set_very_fast_multiple(&zero, -1.0);
        CHECK(rotation.x == 0 && rotation.y == 0 && rotation.z == 0 && rotation.w == 1);
    }
#if IVP_ENABLE_X87_EMULATION
    {
        IVP_U_Quat axis;
        axis.x = axis.w = 0.5;
        axis.y = -0.5;
        axis.z = 0.5;
        axis.set_invert_mult(&axis, &axis);
        CHECK(axis.x == 0 && axis.y == 0 && axis.z == 0 && axis.w == 1);
        axis.x = 3; axis.w = 4;
        axis.normize_quat();
        CHECK(axis.x == 0.6 && axis.w == 0.8);
        axis.x = axis.w = 0;
        axis.normize_quat();
        CHECK(axis.x == 0 && axis.w == 0);
    }
#endif
    rotation.set_very_fast_multiple(&angles, 1.0);
    CHECK(rotation.z == 0.5 - 0.125 * (1.0f / 6.0f));

    b.set_elem(2, 2, 0);
    reads = 0;
    CHECK(b.real_invert() == IVP_FAULT);
    CHECK(reads == IVP_ENABLE_X87_EMULATION);

#if IVP_ENABLE_X87_EMULATION && !defined(IVP_NO_DOUBLE)
    // The upper-right inverse element is (1 + d) * (1 - d) - 1.
    const double d = 1.0 / 134217728.0;
    a.init();
    a.set_elem(0, 1, 1.0 + d);
    a.set_elem(0, 2, 1.0);
    a.set_elem(1, 2, 1.0 - d);
    CHECK(inverse.real_invert(&a) == IVP_OK);
    CHECK(inverse.get_elem(0, 2) == -d * d);

    // The small angle is eligible for the polynomial. Large angles
    // must fall back and still follow the clipped branch.
    angles.set(0.125f, -0.25f, 0.375f);
    rotation.set_fast_multiple_with_clip(&angles, 1.0);
    CHECK(rotation.x > 0 && rotation.y < 0 && rotation.z > 0 && rotation.w > 0.9);
    angles.set(-0.0f, 0.0f, 0.125f);
    rotation.set_fast_multiple_with_clip(&angles, 0.5);
    CHECK(rotation.x == 0 && rotation.y == 0 && rotation.z > 0 && rotation.w > 0.99);
    angles.set(1e-36f, -1e-36f, 0.0f);
    rotation.set_fast_multiple_with_clip(&angles, 0.5);
    CHECK(rotation.x == double(angles.k[0]) * 0.25 && rotation.y == -rotation.x);
    CHECK(rotation.z == 0 && rotation.w == 1);
    angles.set(2.0f, 2.0f, 2.0f);
    rotation.set_fast_multiple_with_clip(&angles, 1.0);
    CHECK(rotation.w >= 0 && rotation.w < 0.01);

    // A third of a turn around the body diagonal permutes the axes.
    rotation.x = rotation.y = rotation.z = rotation.w = 0.5;
    rotation.set_matrix(&b);
    for (int row = 0; row < 3; ++row)
        for (int col = 0; col < 3; ++col)
            CHECK(b.get_elem(row, col) == (row == (col + 1) % 3 ? 1.0 : 0.0));

    // WZ retains the low bits of 2 * (1 + d) * (1 - d) until XY - WZ.
    rotation.x = rotation.y = 1.0;
    rotation.z = 1.0 + d;
    rotation.w = 1.0 - d;
    reads = 0;
    rotation.set_matrix(&b);
    CHECK(reads == 1);
    CHECK(b.get_elem(0, 1) == 2.0 * d * d);

    // mmult4, mimult4, mimult3, vimult4 and init_normized3 keep extended bits across cancellation.
    {
        IVP_U_Matrix m1, m2, prod;
        m1.init();
        m1.set_elem(0, 0, 1.0 + d);
        m1.set_elem(0, 1, -1.0);
        m1.set_elem(0, 2, 0.0);
        m2.init();
        m2.set_elem(0, 0, 1.0 - d);
        m2.set_elem(1, 0, 1.0);
        m2.set_elem(2, 0, 0.0);
        reads = 0;
        m1.mmult4(&m2, &prod);
        CHECK(reads == 1);
        CHECK(prod.get_elem(0, 0) == -d * d);

        IVP_U_Matrix t1;
        t1.set_transpose(&m1);
        reads = 0;
        t1.mimult4(&m2, &prod);
        CHECK(reads == 1);
        CHECK(prod.get_elem(0, 0) == -d * d);
        IVP_U_Matrix3 r3;
        reads = 0;
        t1.mimult3(&m2, &r3);
        CHECK(reads == 1);
        CHECK(r3.get_elem(0, 0) == -d * d);

        IVP_U_Point pin, pout;
        t1.vv.set(0.0, 0.0, 0.0);
        pin.set(1.0 - d, 1.0, 0.0);
        reads = 0;
        t1.vimult4(&pin, &pout);
        CHECK(reads == 1);
        CHECK(pout.k[0] == -d * d);

        IVP_U_Point axis;
        axis.set(-6.7528801409570461e-07, 0.9999999999994541, 7.9736947200799355e-07);
        IVP_U_Matrix3 basis_col, basis_row, basis_col53;
        basis_col.init_normized3_col(&axis, IVP_INDEX_Z);
        basis_row.init_normized3_row(&axis, IVP_INDEX_Z);
        CHECK(basis_col.get_elem(1, 0) == -8.632462674687279e-08);
        CHECK(basis_row.get_elem(0, 1) == -8.632462674687279e-08);
        {
            IVP_FPU_Precision_Scope scope(53);
            m1.mmult4(&m2, &prod);
            CHECK(prod.get_elem(0, 0) == 0.0);
            t1.mimult4(&m2, &prod);
            CHECK(prod.get_elem(0, 0) == 0.0);
            t1.mimult3(&m2, &r3);
            CHECK(r3.get_elem(0, 0) == 0.0);
            t1.vimult4(&pin, &pout);
            CHECK(pout.k[0] == 0.0);
            basis_col53.init_normized3_col(&axis, IVP_INDEX_Z);
            CHECK(basis_col53.get_elem(1, 0) != basis_col.get_elem(1, 0));
        }

        IVP_U_Quat q1, q2, q_ref, q_inline;
        IVP_U_Float_Quat qf;
        q1.x = 0.25; q1.y = -0.5; q1.z = 0.125; q1.w = 1.0 + d;
        qf.x = 0.125f; qf.y = 0.25f; qf.z = -0.5f; qf.w = 1.0f;
        q2.x = qf.x; q2.y = qf.y; q2.z = qf.z; q2.w = qf.w;
        q_ref.set_mult_quat(&q1, &q2);
        IVP_U_Quat in_place = q1;
        in_place.set_mult_quat(&in_place, &q2);
        CHECK(in_place.x == q_ref.x && in_place.y == q_ref.y &&
              in_place.z == q_ref.z && in_place.w == q_ref.w);
        for (int i = 1; i <= 512; ++i)
        {
            IVP_U_Quat v = q1;
            v.x = i / 513.0;
            v.y = i / -301.0;
            v.z = i / 907.0;
            v.w = i / -117.0;
            IVP_U_Quat identity;
            identity.x = identity.y = identity.z = 0;
            identity.w = 1;
            IVP_U_Quat r;
            r.set_mult_quat(&v, &q2);
            in_place.set_mult_quat(&r, &identity);
            CHECK(in_place.x == r.x && in_place.y == r.y && in_place.z == r.z && in_place.w == r.w);
        }
        reads = 0;
        q_inline.inline_set_mult_quat(&q1, &qf);
        CHECK(reads == 1);
        CHECK(q_inline.x == q_ref.x && q_inline.y == q_ref.y &&
              q_inline.z == q_ref.z && q_inline.w == q_ref.w);

        q1.x = 0.0; q1.y = 0.0; q1.z = 0.0; q1.w = 1.0 - d;
        qf.x = 0.0f; qf.y = 0.0f; qf.z = 0.0f; qf.w = 1.0f;
        reads = 0;
        const volatile IVP_DOUBLE diff64 = q1.inline_estimate_q_diff_to(&qf);
        CHECK(reads == 1);
        CHECK(diff64 == 4.0 * d - 2.0 * d * d);
        {
            IVP_FPU_Precision_Scope scope(53);
            const volatile IVP_DOUBLE diff53 = q1.inline_estimate_q_diff_to(&qf);
            CHECK(diff53 == 4.0 * d);
        }

        IVP_U_Quat q_inv;
        q1.x = 0.0; q1.y = 1.0 + d; q1.z = 0.0; q1.w = 1.0;
        q2.x = 0.0; q2.y = 1.0; q2.z = 0.0; q2.w = 1.0 - d;
        reads = 0;
        q_inv.set_invert_mult(&q1, &q2);
        CHECK(reads == 1);
        CHECK(q_inv.y == d * d);
        {
            IVP_FPU_Precision_Scope scope(53);
            q_inv.set_invert_mult(&q1, &q2);
            CHECK(q_inv.y == 0.0);
        }
    }
    {
        IVP_FPU_Precision_Scope scope(53);
        CHECK(inverse.real_invert(&a) == IVP_OK);
        CHECK(inverse.get_elem(0, 2) == 0.0);
        rotation.set_matrix(&b);
        CHECK(b.get_elem(0, 1) == 0.0);
    }
    CHECK(control_word == 0x037f);
#endif
    ivp_set_fpu_control_word_callbacks(0, 0);
    return 0;
}

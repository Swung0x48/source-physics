// Copyright (C) Ipion Software GmbH 1999-2000. All rights reserved.

#ifndef WIN32
    #pragma implementation "ivu_linear.hxx"
    #pragma implementation "ivu_linear_software.hxx"
    #pragma implementation "ivu_linear_double.hxx"
    #pragma implementation "ivu_linear_ps2.hxx"
    #pragma implementation "ivu_linear_macros.hxx"
    #pragma implementation "ivu_matrix_macros.hxx"
#endif

/**** INCLUDES *****/
#include <ivu_types.hxx>
#include <ivu_string.hxx>
#include <ivu_matrix_macros.hxx>

#if defined(PSXII) || defined(GEKKO)
    #include <string.h>
#elif defined(LINUX) || defined(WIN32) || defined(SGI) || (defined(__MWERKS__) && defined(__POWERPC__)) || defined(GEKKO)
    #include <memory.h>
    #include <string.h>
#endif

#include <ivu_float.hxx>
#if IVP_ENABLE_X87_EMULATION
#include <ivu_x87.hxx>
#include <ivu_x87_certified.hxx>
#include <type_traits>
#endif

#if IVP_ENABLE_X87_EMULATION
static void ivp_point_scale(IVP_X87_Arithmetic &fp, IVP_U_Float_Point *point, const IVP_U_Float80 &factor)
{
    for (int axis = 0; axis < 3; ++axis)
        point->k[axis] = fp.store_float(fp.multiply(factor, fp.load(point->k[axis])));
}

#if !defined(IVP_NO_DOUBLE)
static void ivp_point_scale(IVP_X87_Arithmetic &fp, IVP_U_Point *point, const IVP_U_Float80 &factor)
{
    for (int axis = 0; axis < 3; ++axis)
        point->k[axis] = fp.store_double(fp.multiply(factor, fp.load(point->k[axis])));
}
#endif

template <class Point>
static IVP_RETURN_TYPE ivp_point_normize(IVP_X87_Arithmetic &fp, Point *point,
    int refinement_steps, IVP_U_Float80 *length = 0)
{
    const IVP_U_Float80 square = point->quad_length_extended(fp);
    const IVP_X87_Arithmetic::Relation relation = fp.compare(square, fp.load(P_DOUBLE_EPS));
    if (relation == IVP_X87_Arithmetic::LESS || relation == IVP_X87_Arithmetic::UNORDERED)
        return IVP_FAULT;
    const IVP_U_Float80 factor = IVP_Fast_Math::isqrt_extended(fp, square, refinement_steps);
    ivp_point_scale(fp, point, factor);
    if (length) *length = fp.multiply(factor, square);
    return IVP_OK;
}

// The same as a sequence of its own; the length is stored (0 for a point that is too short and stays as it is).
template <class T>
struct IVP_Point_Normized
{
    T k[4]; // the last unused: no padding
    double length;
    int64_t done;
};

template <class T, class Point>
static IVP_X87_FORCEINLINE IVP_RETURN_TYPE ivp_point_normize(const char *place, Point *point, int refinement_steps, double *length = 0)
{
    const IVP_Point_Normized<T> normized = ivp_x87_evaluate<IVP_Point_Normized<T> >(place, [&](auto &fp, IVP_Point_Normized<T> &result) {
        const auto x = fp.load(point->k[0]), y = fp.load(point->k[1]), z = fp.load(point->k[2]);
        const auto square = fp.add(fp.add(fp.multiply(x, x), fp.multiply(y, y)), fp.multiply(z, z));
        const IVP_X87_Arithmetic::Relation relation = fp.compare(square, fp.load(P_DOUBLE_EPS));
        if (relation == IVP_X87_Arithmetic::LESS || relation == IVP_X87_Arithmetic::UNORDERED) return;
        const auto factor = IVP_Fast_Math::isqrt_extended(fp, square, refinement_steps);
        ivp_x87_store(fp, fp.multiply(factor, x), &result.k[0]);
        ivp_x87_store(fp, fp.multiply(factor, y), &result.k[1]);
        ivp_x87_store(fp, fp.multiply(factor, z), &result.k[2]);
        if (length) result.length = fp.store_double(fp.multiply(factor, square));
        result.done = 1;
    });
    if (length) *length = normized.length;
    if (!normized.done) return IVP_FAULT;
    for (int axis = 0; axis < 3; ++axis) point->k[axis] = normized.k[axis];
    return IVP_OK;
}
#endif

IVP_DOUBLE get_float()
{
    return p_atof(p_str_tok(NULL, IVP_WHITESPACE));
}

IVP_DOUBLE IVP_Inline_Math::isqrt_float(IVP_FLOAT quad)
{
    return IVP_Fast_Math::isqrt(quad, 2);
}

IVP_DOUBLE IVP_Inline_Math::isqrt_double(IVP_DOUBLE quad)
{
    return IVP_Fast_Math::isqrt(quad, 3);
}

#if IVP_ENABLE_X87_EMULATION
// 0x0DB80 returns the inverse root in ST0, unrounded
IVP_U_Float80 IVP_Inline_Math::isqrt_double_extended(IVP_X87_Arithmetic &fp, IVP_DOUBLE quad)
{
    return IVP_Fast_Math::isqrt_extended(fp, quad, 3);
}
#endif

#if !defined(IVP_NO_DOUBLE)
void IVP_U_Point::set_interpolate(const IVP_U_Point *p0, const IVP_U_Point *p1, IVP_DOUBLE s)
{
#if IVP_ENABLE_X87_EMULATION
    const IVP_X87_Vector<double> result = ivp_x87_evaluate<IVP_X87_Vector<double> >("interpolated point", [&](auto &fp, IVP_X87_Vector<double> &out) {
        const auto second = fp.load(s);
        const auto first = fp.subtract(fp.load(1.0), second);
        for (int axis = 0; axis < 2; ++axis)
            out.k[axis] = fp.store_double(fp.add(fp.multiply(first, fp.load(p0->k[axis])), fp.multiply(second, fp.load(p1->k[axis]))));
        out.k[2] = fp.store_double(fp.add(fp.round_double(fp.multiply(second, fp.load(p1->k[2]))),
            fp.round_double(fp.multiply(first, fp.load(p0->k[2])))));
    });
    for (int axis = 0; axis < 3; ++axis)
        k[axis] = result.k[axis];
#else
    IVP_DOUBLE is = 1.0f - s;
    IVP_DOUBLE a = p0->k[0] * is;
    IVP_DOUBLE a2 = p1->k[0] * s;
    IVP_DOUBLE b = p0->k[1] * is;
    IVP_DOUBLE b2 = p1->k[1] * s;
    a += a2;
    // RVA 0xDC40 spills both Z products to double before their final sum.
    const volatile IVP_DOUBLE c = p0->k[2] * is;
    const volatile IVP_DOUBLE c2 = p1->k[2] * s;
    b += b2;

    k[0] = a;
    k[1] = b;
    k[2] = c + c2;
#endif
}

void IVP_U_Point::set_interpolate(const IVP_U_Float_Point *p0, const IVP_U_Float_Point *p1, IVP_DOUBLE s)
{
    IVP_DOUBLE is = 1.0f - s;
    IVP_DOUBLE a = p0->k[0] * is;
    IVP_DOUBLE a2 = p1->k[0] * s;
    IVP_DOUBLE b = p0->k[1] * is;
    IVP_DOUBLE b2 = p1->k[1] * s;
    a += a2;
    IVP_DOUBLE c = p0->k[2] * is;
    IVP_DOUBLE c2 = p1->k[2] * s;
    b += b2;

    k[0] = a;
    k[1] = b;
    k[2] = c + c2;
}
#endif

void IVP_U_Float_Point::set_interpolate(const IVP_U_Float_Point *p0, const IVP_U_Float_Point *p1, IVP_DOUBLE s)
{
    IVP_DOUBLE is = 1.0f - s;
    IVP_DOUBLE a = p0->k[0] * is;
    IVP_DOUBLE a2 = p1->k[0] * s;
    IVP_DOUBLE b = p0->k[1] * is;
    IVP_DOUBLE b2 = p1->k[1] * s;
    a += a2;
    IVP_DOUBLE c = p0->k[2] * is;
    IVP_DOUBLE c2 = p1->k[2] * s;
    b += b2;

    k[0] = (IVP_FLOAT)a;
    k[1] = (IVP_FLOAT)b;
    k[2] = (IVP_FLOAT)(c + c2);
}

#if IVP_ENABLE_X87_EMULATION
IVP_U_Float80 IVP_U_Float_Point::quad_length_extended(IVP_X87_Arithmetic &fp) const
{
    const IVP_U_Float80 x = fp.load(k[0]), y = fp.load(k[1]), z = fp.load(k[2]);
    return fp.add(fp.add(fp.multiply(x, x), fp.multiply(y, y)), fp.multiply(z, z));
}

IVP_U_Float80 IVP_U_Float_Point::real_length_extended(IVP_X87_Arithmetic &fp) const
{
    return fp.square_root(quad_length_extended(fp));
}

IVP_U_Float80 IVP_U_Float_Point::dot_product_extended(IVP_X87_Arithmetic &fp, const IVP_U_Float_Point *point) const
{
    return fp.add(fp.add(fp.multiply(fp.load(k[2]), fp.load(point->k[2])),
        fp.multiply(fp.load(k[1]), fp.load(point->k[1]))), fp.multiply(fp.load(k[0]), fp.load(point->k[0])));
}

#if !defined(IVP_NO_DOUBLE)
IVP_U_Float80 IVP_U_Point::dot_product_extended(IVP_X87_Arithmetic &fp, const IVP_U_Point *point) const
{
    return fp.add(fp.add(fp.multiply(fp.load(k[2]), fp.load(point->k[2])),
        fp.multiply(fp.load(k[1]), fp.load(point->k[1]))), fp.multiply(fp.load(k[0]), fp.load(point->k[0])));
}
#endif
#endif

IVP_DOUBLE IVP_U_Float_Point::real_length() const
{
#if IVP_ENABLE_X87_EMULATION
    // Retail RVA 0xE480: (x*x + y*y) + z*z and the root stay in ST; the
    // result is returned there unrounded.
    return ivp_x87_evaluate_returned("length", [&](auto &fp) {
        const auto x = fp.load(k[0]), y = fp.load(k[1]), z = fp.load(k[2]);
        return fp.square_root(ivp_x87_dot3(fp, x, x, y, y, z, z));
    });
#else
    return IVP_Inline_Math::sqrtd(this->quad_length());
#endif
}

#if !defined(IVP_NO_DOUBLE)
#if IVP_ENABLE_X87_EMULATION
IVP_U_Float80 IVP_U_Point::quad_length_extended(IVP_X87_Arithmetic &fp) const
{
    const IVP_U_Float80 x = fp.load(k[0]), y = fp.load(k[1]), z = fp.load(k[2]);
    return fp.add(fp.add(fp.multiply(x, x), fp.multiply(y, y)), fp.multiply(z, z));
}

IVP_U_Float80 IVP_U_Point::real_length_extended(IVP_X87_Arithmetic &fp) const
{
    return fp.square_root(quad_length_extended(fp));
}
#endif

IVP_DOUBLE IVP_U_Point::real_length() const
{
#if IVP_ENABLE_X87_EMULATION
    return ivp_x87_evaluate_returned("length", [&](auto &fp) {
        const auto x = fp.load(k[0]), y = fp.load(k[1]), z = fp.load(k[2]);
        return fp.square_root(ivp_x87_dot3(fp, x, x, y, y, z, z));
    });
#else
    return IVP_Inline_Math::sqrtd(this->quad_length());
#endif
}

IVP_RETURN_TYPE IVP_U_Point::fast_normize()
{
#if IVP_ENABLE_X87_EMULATION
    return ivp_point_normize<double>("point normize 2", this, 2);
#else
    IVP_DOUBLE length = this->quad_length();
    if (length < P_DOUBLE_EPS)
        return IVP_FAULT;
    IVP_DOUBLE f = IVP_Fast_Math::isqrt(length, 2);
    this->mult(f);
    return IVP_OK;
#endif
}

#if IVP_ENABLE_X87_EMULATION
// 0x0DE30 returns the former length in ST0, unrounded (0 below P_DOUBLE_EPS)
IVP_U_Float80 IVP_U_Point::real_length_plus_normize_extended(IVP_X87_Arithmetic &fp)
{
    IVP_U_Float80 length;
    ivp_point_normize(fp, this, 3, &length);
    return length;
}
#endif

IVP_DOUBLE IVP_U_Point::real_length_plus_normize()
{
#if IVP_ENABLE_X87_EMULATION
#if IVP_X87_CERTIFICATES
    double length;
    ivp_point_normize<double>("point length + normize", this, 3, &length);
    return length;
#else
    IVP_X87_Arithmetic fp(IVP_X87_Control::current());
    IVP_U_Float80 length;
    ivp_point_normize(fp, this, 3, &length);
    return fp.return_double(length);
#endif
#else
    IVP_DOUBLE qlength = this->quad_length();
    if (qlength < P_DOUBLE_EPS)
    {
        // k[0] = 1.0; k[1] = 0; k[2] = 0;
        return 0.0;
    }
    IVP_DOUBLE f = IVP_Fast_Math::isqrt(qlength, 3);
    this->mult(f);
    return f * qlength;  // qlength * f;
#endif
}
#endif

#if IVP_ENABLE_X87_EMULATION
// 0x0DF30, as the double version
IVP_U_Float80 IVP_U_Float_Point::real_length_plus_normize_extended(IVP_X87_Arithmetic &fp)
{
    IVP_U_Float80 length;
    ivp_point_normize(fp, this, 3, &length);
    return length;
}
#endif

IVP_DOUBLE IVP_U_Float_Point::real_length_plus_normize()
{
#if IVP_ENABLE_X87_EMULATION
#if IVP_X87_CERTIFICATES
    double length;
    ivp_point_normize<float>("float point length + normize", this, 3, &length);
    return length;
#else
    IVP_X87_Arithmetic fp(IVP_X87_Control::current());
    IVP_U_Float80 length;
    ivp_point_normize(fp, this, 3, &length);
    return fp.return_double(length);
#endif
#else
    IVP_DOUBLE qlength = this->quad_length();
    if (qlength < P_DOUBLE_EPS)
    {
        // k[0] = 1.0; k[1] = 0; k[2] = 0;
        return 0.0f;
    }
    IVP_DOUBLE f = IVP_Fast_Math::isqrt(qlength, 3);
    this->mult(f);
    return f * qlength;  // qlength * f;
#endif
}

IVP_RETURN_TYPE IVP_U_Float_Point::fast_normize()
{
#if IVP_ENABLE_X87_EMULATION
    return ivp_point_normize<float>("float point normize 2", this, 2);
#else
    IVP_DOUBLE length = this->quad_length();
    if (length < P_DOUBLE_EPS)
        return IVP_FAULT;
    IVP_DOUBLE f = IVP_Fast_Math::isqrt(length, 2);
    this->mult(f);
    return IVP_OK;
#endif
}

IVP_RETURN_TYPE IVP_U_Float_Point::normize()
{
#if IVP_ENABLE_X87_EMULATION
    return ivp_point_normize<float>("float point normize 2", this, 2);
#else
    IVP_DOUBLE length = this->quad_length();
    if (length < P_DOUBLE_EPS)
        return IVP_FAULT;
    IVP_DOUBLE f = IVP_Fast_Math::isqrt(length, 2);
    this->mult(f);
    return IVP_OK;
#endif
}

#if !defined(IVP_NO_DOUBLE)
IVP_RETURN_TYPE IVP_U_Point::normize()
{
#if IVP_ENABLE_X87_EMULATION
    return ivp_point_normize<double>("point normize 3", this, 3);
#else
    IVP_DOUBLE length = this->quad_length();
    if (length < P_DOUBLE_EPS)
        return IVP_FAULT;
    IVP_DOUBLE f = IVP_Fast_Math::isqrt(length, 3);
    this->mult(f);
    return IVP_OK;
#endif
}
#endif

void IVP_U_Float_Point::line_sqrt()
{
    k[0] = IVP_Inline_Math::ivp_sqrtf(k[0]);
    k[1] = IVP_Inline_Math::ivp_sqrtf(k[1]);
    k[2] = IVP_Inline_Math::ivp_sqrtf(k[2]);
}

void IVP_U_Point::set_orthogonal_part(const IVP_U_Point *vector, const IVP_U_Point *normal_v)
{
    IVP_DOUBLE part_direction = normal_v->dot_product(vector);
    this->add_multiple(vector, normal_v, -part_direction);
}

void IVP_U_Point::set_orthogonal_part(const IVP_U_Point *vector, const IVP_U_Float_Point *normal_v)
{
    IVP_DOUBLE part_direction = vector->dot_product(normal_v);
    this->add_multiple(vector, normal_v, -part_direction);
}

void IVP_U_Float_Point::set_orthogonal_part(const IVP_U_Float_Point *vector, const IVP_U_Float_Point *normal_v)
{
    IVP_DOUBLE part_direction = vector->dot_product(normal_v);
    this->add_multiple(vector, normal_v, -part_direction);
}

#if !defined(IVP_NO_DOUBLE)
void IVP_U_Point::calc_cross_product(const IVP_U_Point *v1, const IVP_U_Point *v2)
{
#if IVP_ENABLE_X87_EMULATION
    // Retail RVA 0xE280: the double products and differences in ST, each
    // component rounded once at its double store (all read before any write).
    const IVP_X87_Vector<double> result = ivp_x87_evaluate_lanes<IVP_X87_Vector<double> >("cross product",
        IVP_X87_LANES_CALL(ivp_x87_cross_product_lanes(v1->k, v2->k, out.k)), [&](auto &fp, IVP_X87_Vector<double> &out) {
        const auto a0 = fp.load(v1->k[0]), a1 = fp.load(v1->k[1]), a2 = fp.load(v1->k[2]);
        const auto b0 = fp.load(v2->k[0]), b1 = fp.load(v2->k[1]), b2 = fp.load(v2->k[2]);
        out.k[0] = fp.store_double(fp.subtract(fp.multiply(a1, b2), fp.multiply(a2, b1)));
        out.k[1] = fp.store_double(fp.subtract(fp.multiply(b0, a2), fp.multiply(a0, b2)));
        out.k[2] = fp.store_double(fp.subtract(fp.multiply(a0, b1), fp.multiply(a1, b0)));
    });
    for (int axis = 0; axis < 3; ++axis)
        k[axis] = result.k[axis];
#else
    inline_calc_cross_product(v1, v2);
#endif
}
#endif

void IVP_U_Float_Point::calc_cross_product(const IVP_U_Float_Point *v1, const IVP_U_Float_Point *v2)
{
    inline_calc_cross_product(v1, v2);
}

void IVP_U_Point::solve_quadratic_equation_fast(const IVP_U_Point *p)
{  // points stores quadratic equ. k[2] + x*k[1] * x^2 * k[0]
    if (IVP_Inline_Math::fabsd(p->k[0]) < P_DOUBLE_EPS)
    {  // linear equation
        k[0] = 0;
        if (IVP_Inline_Math::fabsd(p->k[1]) < P_DOUBLE_EPS)
        {
            k[0] = -1.0f;  // no result
            return;
        }
        k[1] = k[2] = -p->k[2] / p->k[1];
        return;
    }
    IVP_DOUBLE b2 = p->k[1] * p->k[1];
    IVP_DOUBLE ac4 = p->k[0] * p->k[2] * 4.0f;
    k[0] = b2 - ac4;
    if (k[0] > 0)
    {
        IVP_DOUBLE i2a = .5f / p->k[0];
        IVP_DOUBLE sr = IVP_Fast_Math::sqrt(k[0]);
        IVP_DOUBLE l1 = (-p->k[1] - sr) * i2a;
        IVP_DOUBLE l2 = (-p->k[1] + sr) * i2a;
        k[1] = l1;
        k[2] = l2;
    }
}

void IVP_U_Point::solve_quadratic_equation_accurate(const IVP_U_Point *p)
{  // points stores quadratic equ. k[2] + x*k[1] * x^2 * k[0]
#if IVP_ENABLE_X87_EMULATION
    // 0x0E300: the discriminant is compared from the register but its root is taken from the stored k[0];
    // l2 = (sr - p1) / 2a uses the register root, l1 = (-p1 - sr) / 2a the root stored as a double.
    IVP_X87_Arithmetic fp(IVP_X87_Control::current());
    const IVP_U_Float80 eps = fp.load(P_DOUBLE_EPS);
    const IVP_U_Float80 a = fp.load(p->k[0]), b = fp.load(p->k[1]), c = fp.load(p->k[2]);
    IVP_X87_Arithmetic::Relation relation = fp.compare(fp.absolute(a), eps);
    if (relation == IVP_X87_Arithmetic::LESS || relation == IVP_X87_Arithmetic::UNORDERED)
    {  // linear equation
        k[0] = 0;
        relation = fp.compare(fp.absolute(b), eps);
        if (relation == IVP_X87_Arithmetic::LESS || relation == IVP_X87_Arithmetic::UNORDERED)
        {
            k[0] = -1.0f;  // no result
            return;
        }
        k[2] = fp.store_double(fp.negate(fp.divide(c, b)));
        k[1] = k[2];
        return;
    }
    const IVP_U_Float80 discriminant = fp.subtract(fp.multiply(b, b), fp.multiply(fp.multiply(c, a), fp.load(4.0)));
    k[0] = fp.store_double(discriminant);
    relation = fp.compare(discriminant, fp.load(0.0));
    if (relation == IVP_X87_Arithmetic::LESS || relation == IVP_X87_Arithmetic::UNORDERED)
        return;
    const IVP_U_Float80 i2a = fp.divide(fp.load(0.5), a);
    const IVP_U_Float80 sr = fp.square_root(fp.load(k[0]));
    const IVP_DOUBLE sr_stored = fp.store_double(sr);
    const IVP_U_Float80 l2 = fp.multiply(fp.subtract(sr, b), i2a);
    const IVP_U_Float80 l1 = fp.multiply(fp.subtract(fp.negate(b), fp.load(sr_stored)), i2a);
    k[1] = fp.store_double(l1);
    k[2] = fp.store_double(l2);
#else
    if (IVP_Inline_Math::fabsd(p->k[0]) < P_DOUBLE_EPS)
    {  // linear equation
        k[0] = 0;
        if (IVP_Inline_Math::fabsd(p->k[1]) < P_DOUBLE_EPS)
        {
            k[0] = -1.0f;  // no result
            return;
        }
        k[1] = k[2] = -p->k[2] / p->k[1];
        return;
    }
    IVP_DOUBLE b2 = p->k[1] * p->k[1];
    IVP_DOUBLE ac4 = p->k[0] * p->k[2] * 4.0f;
    k[0] = b2 - ac4;
    if (k[0] >= 0)
    {
        IVP_DOUBLE i2a = .5f / p->k[0];
        IVP_DOUBLE sr = IVP_Inline_Math::sqrtd(k[0]);
        IVP_DOUBLE l1 = (-p->k[1] - sr) * i2a;
        IVP_DOUBLE l2 = (-p->k[1] + sr) * i2a;
        k[1] = l1;
        k[2] = l2;
    }
#endif
}

IVP_BOOL IVP_U_Point::is_parallel(const IVP_U_Point *v_in, IVP_DOUBLE eps) const
{
    IVP_U_Point v1, v2, c;
    v1.set(this);
    v2.set(v_in);
    c.calc_cross_product(&v1, &v2);
    return ((IVP_BOOL)(c.quad_length() <= eps * eps * v1.quad_length() * v2.quad_length()));
}

#if !defined(IVP_NO_DOUBLE)
IVP_DOUBLE IVP_U_Point::fast_real_length() const
{
    IVP_DOUBLE ql = this->quad_length();
    return IVP_Fast_Math::sqrt(ql);
}
#endif

IVP_DOUBLE IVP_U_Float_Point::fast_real_length() const
{
    IVP_DOUBLE ql = this->quad_length();
    return IVP_Fast_Math::sqrt(ql);
}

void IVP_U_Point::print(const char *comment)
{
    if (comment)
    {
        printf("%s Point %f %f %f\n", comment, k[0], k[1], k[2]);
    }
    else
    {
        printf("Point %f %f %f\n", k[0], k[1], k[2]);
    }
}

void IVP_U_Float_Point::print(const char *comment) const
{
    if (comment)
    {
        printf("%s Point %f %f %f\n", comment, k[0], k[1], k[2]);
    }
    else
    {
        printf("Point %f %f %f\n", k[0], k[1], k[2]);
    }
}

void IVP_U_Point::line_min(const IVP_U_Point *p)
{
    int i;
    for (i = 2; i >= 0; i--)
    {
        if (p->k[i] < k[i])
            k[i] = p->k[i];
    }
}

void IVP_U_Point::line_max(const IVP_U_Point *p)
{
    int i;
    for (i = 2; i >= 0; i--)
    {
        if (p->k[i] > k[i])
            k[i] = p->k[i];
    }
}

IVP_RETURN_TYPE IVP_U_Point::set_crossing(IVP_U_Hesse *h0, IVP_U_Hesse *h1, IVP_U_Hesse *h2)
{
    IVP_RETURN_TYPE rval;

    IVP_U_Matrix lin_equ_matrix;
    lin_equ_matrix.init_rows4(h0, h1, h2, 0);

    rval = lin_equ_matrix.real_invert();

    IVP_U_Point right_side;
    right_side.set(-h0->hesse_val, -h1->hesse_val, -h2->hesse_val);

    lin_equ_matrix.vmult3(&right_side, this);

    return (rval);
}

// rotate the point around origin
void IVP_U_Point::rotate(IVP_COORDINATE_INDEX axis, IVP_FLOAT angle)
{
    int hp[5] = {0, 1, 2, 0, 1};
    int *p = &hp[axis];
    IVP_DOUBLE c = IVP_Inline_Math::cosd(angle);
    IVP_DOUBLE s = IVP_Inline_Math::sind(angle);
    IVP_DOUBLE x_new = c * k[p[1]] - s * k[p[2]];
    k[p[2]] = s * k[p[1]] + c * k[p[2]];
    k[p[1]] = x_new;
}

// rotate the point around origin
void IVP_U_Float_Point::rotate(IVP_COORDINATE_INDEX axis, IVP_FLOAT angle)
{
    int hp[5] = {0, 1, 2, 0, 1};
    int *p = &hp[axis];
    IVP_DOUBLE c = IVP_Inline_Math::ivp_cosf(angle);
    IVP_DOUBLE s = IVP_Inline_Math::ivp_sinf(angle);
    IVP_DOUBLE x_new = c * k[p[1]] - s * k[p[2]];
    k[p[2]] = s * k[p[1]] + c * k[p[2]];
    k[p[1]] = x_new;
}

/****************************** Matrix Operations ******************************/

IVP_RETURN_TYPE IVP_U_Matrix3::get_angles(IVP_FLOAT *alpha, IVP_FLOAT *beta, IVP_FLOAT *gamma)
{
    // returns angles in alpha, beta and gamma
    // return value of 0 means error (while normizing)

    // third column of 'this' is my looking direction

    IVP_U_Matrix3 mat;
    mat = *this;

    if (!mat.orthonormize())
    {
        printf("No valid matrix in get_angles!\n");
        return IVP_FAULT;  // could not be normized
    }

    IVP_U_Point v;
    IVP_U_Matrix em, rot, mat_no_g, mat_no_g_no_b;
    em.init();

    // calc gamma
    v.set(mat.get_elem(0, 2), 0.0f, mat.get_elem(2, 2));
    if (!v.normize())
    {
        *gamma = 0.0f;
    }
    else
    {
        *gamma = IVP_Inline_Math::atan2d(v.k[0], v.k[2]);
    }
    em.rotate(IVP_INDEX_Y, *gamma, &rot);
    rot.mimult3(&mat, &mat_no_g);  // no gamma

    // calc beta
    v.set(0.0f, mat_no_g.get_elem(1, 2), mat_no_g.get_elem(2, 2));
    if (!v.normize())
    {
        *beta = 0.0f;
    }
    else
    {
        *beta = -IVP_Inline_Math::atan2d(v.k[1], v.k[2]);
    }
    em.rotate(IVP_INDEX_X, *beta, &rot);
    rot.mimult3(&mat_no_g, &mat_no_g_no_b);  // no gamma no beta

    // calc alpha
    v.set(mat_no_g_no_b.get_elem(0, 0), mat_no_g_no_b.get_elem(1, 0), 0.0f);  // OS ?? or:  1 and 4
    if (!v.normize())
    {
        *alpha = 0.0f;
        printf("very strange: no alpha vec in get_angles!\n");
    }
    else
    {
        *alpha = (IVP_FLOAT)IVP_Inline_Math::atan2d(v.k[1], v.k[0]);  // or vice versa...
    }
    em.rotate(IVP_INDEX_Z, *alpha, &rot);

    // rot.mimult4(&mat_no_g_no_b, &mat_equals_em);
    // mat_equals_em should be the ident matrix now!

    return IVP_OK;
}

void IVP_U_Matrix3::orthogonize()
{
    /* 3x3 orthogonize */
    IVP_U_Point vz, vy, v2, v3;

    vz.set(get_elem(0, 2), get_elem(1, 2), get_elem(2, 2));  // z-vector shall remain (= v1)
    vy.set(get_elem(0, 1), get_elem(1, 1), get_elem(2, 1));  // y-vector

    v2.calc_cross_product(&vy, &vz);
    v3.calc_cross_product(&vz, &v2);

    // vz, v2, v3 are in a right system
    this->init_columns3(&v2, &v3, &vz);
    return;
}

IVP_RETURN_TYPE IVP_U_Matrix3::normize()
{
    /* only 3x3, sets shift to zero */
    if (!rows[0].normize())
        return IVP_FAULT;
    if (!rows[1].normize())
        return IVP_FAULT;
    if (!rows[2].normize())
        return IVP_FAULT;
    return IVP_OK;
}

IVP_RETURN_TYPE IVP_U_Matrix3::orthonormize()
{
    this->orthogonize();
    return this->normize();
}

/** Calculate one eigenvector for a given eigen value
  returns the degree of freedom of the eigenvector,
  the function assumes that there is at least one eigenvector !!!!
  */

int IVP_U_Matrix3::calc_eigen_vector(IVP_DOUBLE eigen_value, IVP_U_Point *eigen_vector_out)
{
    IVP_U_Matrix3 matrix = *this;
    IVP_DOUBLE m[3][3];  // row, column
    int col_index[3];    // the original index of a local col
    int row_index[3];    // the original index of a local row
    // search highest element in first column
    col_index[0] = 0;
    col_index[1] = 1;
    col_index[2] = 2;
    row_index[0] = 0;
    row_index[1] = 1;
    row_index[2] = 2;

    matrix.rows[0].k[0] -= eigen_value;
    matrix.rows[1].k[1] -= eigen_value;
    matrix.rows[2].k[2] -= eigen_value;

    // find maximum value in all values
    {
        IVP_DOUBLE max = -1.0f;  // real maximum is always positiv
        int max_row = 0;
        int max_col = 0;

        for (int row = 0; row < 3; row++)
        {
            IVP_U_Point *current_row = &matrix.rows[row];
            for (int col = 0; col < 3; col++)
            {
                IVP_DOUBLE v = current_row->k[col];
                v *= v;
                if (v > max)
                {
                    max = v;
                    max_col = col;
                    max_row = row;
                }
            }
        }
        row_index[0] = max_row;  // exchange columns to shift pivot element into m[0][0]
        row_index[max_row] = 0;

        col_index[0] = max_col;
        col_index[max_col] = 0;

        if (max < (P_DOUBLE_RES * P_DOUBLE_RES))
        {  // 3 degree of freedom !!
            eigen_vector_out->set(0, 0, 1);
            return 3;
        }
    }

    {  // copy reordered matrix into m[][] with row and column permutation
        for (int i = 0; i < 3; i++)
        {
            IVP_U_Point *source = &matrix.rows[row_index[i]];
            for (int j = 0; j < 3; j++)
            {
                m[i][j] = source->k[col_index[j]];
            }
        }
    }

    // get rid of first column values;
    {
        for (int r = 1; r <= 2; r++)
        {
            IVP_DOUBLE f = m[r][0] / m[0][0];
            m[r][1] -= f * m[0][1];
            m[r][2] -= f * m[0][2];
        }
    }
    // get index of pivot element in 1 or 2rd row->flip rows
    {
        IVP_DOUBLE max = -1.0f;  // real maximum is always positiv
        int max_row = 0, max_col = 0;

        for (int row = 1; row < 3; row++)
        {
            IVP_DOUBLE *pm = &m[row][0];  // skip first row and column
            for (int col = 1; col < 3; col++)
            {
                IVP_DOUBLE v = pm[col];
                v *= v;
                if (v > max)
                {
                    max = v;
                    max_col = col;
                    max_row = row;
                }
            }
        }
        if (max_row != 1)
        {  // switch rows  1 and 2
            IVP_DOUBLE f;
            f = m[1][1];
            m[1][1] = m[2][1];
            m[2][1] = f;
            f = m[1][2];
            m[1][2] = m[2][2];
            m[2][2] = f;
        }
        if (max_col != 1)
        {  // switch columns 1 and 2 and index pointer
            IVP_DOUBLE h;
            h = m[0][1];
            m[0][1] = m[0][2];
            m[0][2] = h;
            h = m[1][1];
            m[1][1] = m[1][2];
            m[1][2] = h;
            h = m[2][1];
            m[2][1] = m[2][2];
            m[2][2] = h;
            int i;
            i = col_index[2];
            col_index[2] = col_index[1];
            col_index[1] = i;
        }

        // check for 2 degrees of freedom !!
        if (max < (P_DOUBLE_RES * P_DOUBLE_RES))
        {
            eigen_vector_out->k[col_index[0]] = m[0][1] / m[0][0];
            eigen_vector_out->k[col_index[1]] = 1.0f;
            eigen_vector_out->k[col_index[2]] = 0.0f;
            return 2;
        }
    }

    IVP_DOUBLE f2 = m[1][2] / m[1][1];

    // get rid of second column values;
    {
        m[2][2] -= f2 * m[2][1];  // this value should be zero, as we know we have an eigenvalue
    }
    // now we got an upper diagonal matrix,
    // set eigen_vector_out.k[index[2]] = 1.0
    eigen_vector_out->k[col_index[2]] = 1.0f;
    eigen_vector_out->k[col_index[1]] = -f2;
    eigen_vector_out->k[col_index[0]] = (f2 * m[0][1] - m[0][2]) / m[0][0];
    return 1;
}

void IVP_U_Hesse::proj_on_plane(const IVP_U_Point *p, IVP_U_Point *result) const
{
    IVP_DOUBLE ql = quad_length();
    if (ql < P_DOUBLE_EPS) { result->set(p); return; }
    result->add_multiple(p, this, -get_dist(p) / ql);
}

void IVP_U_Hesse::calc_hesse_val(const IVP_U_Point *p0)
{
    this->hesse_val = -this->dot_product(p0);
}

void IVP_U_Hesse::mult_hesse(IVP_DOUBLE factor)
{
    mult(factor);
    hesse_val *= factor;
}

#if IVP_ENABLE_X87_EMULATION
static void ivp_store_coordinate(IVP_X87_Arithmetic &fp, IVP_DOUBLE *out, const IVP_U_Float80 &value)
{
    *out = fp.store_double(value);
}

// The 2002 DLL's calc_hesse (0x0E5C0, 0x0E680, 0x0E7F0): the edge tp1 - tp0 stays on the x87 stack, the edge
// tp2 - tp0 is stored as doubles; the normal's components are stored in the plane's own type, and the plane
// distance -((c2 * p2 + k1 * p1) + k0 * p0) takes the last component from the register, not from k[2].
template <class Hesse, class Point>
static void ivp_calc_hesse(Hesse *hesse, const Point *tp0, const Point *tp1, const Point *tp2)
{
    typedef typename std::decay<decltype(hesse->hesse_val)>::type T;
    struct Plane { T k[3], distance; };
    const Plane plane = ivp_x87_evaluate<Plane>("plane of three points", [&](auto &fp, Plane &out) {
        const auto x = fp.load(tp0->k[0]), y = fp.load(tp0->k[1]), z = fp.load(tp0->k[2]);
        const auto ax = fp.subtract(fp.load(tp1->k[0]), x), ay = fp.subtract(fp.load(tp1->k[1]), y), az = fp.subtract(fp.load(tp1->k[2]), z);
        const auto bx = fp.round_double(fp.subtract(fp.load(tp2->k[0]), x)), by = fp.round_double(fp.subtract(fp.load(tp2->k[1]), y)),
            bz = fp.round_double(fp.subtract(fp.load(tp2->k[2]), z));
        const auto c2 = fp.subtract(fp.multiply(bx, ay), fp.multiply(by, ax));
        ivp_x87_store(fp, fp.subtract(fp.multiply(by, az), fp.multiply(bz, ay)), &out.k[0]);
        ivp_x87_store(fp, fp.subtract(fp.multiply(bz, ax), fp.multiply(bx, az)), &out.k[1]);
        ivp_x87_store(fp, c2, &out.k[2]);
        ivp_x87_store(fp, fp.negate(fp.add(fp.add(fp.multiply(c2, z), fp.multiply(fp.load(out.k[1]), y)), fp.multiply(fp.load(out.k[0]), x))), &out.distance);
    });
    for (int axis = 0; axis < 3; ++axis)
        hesse->k[axis] = plane.k[axis];
    hesse->hesse_val = plane.distance;
}
#endif

void IVP_U_Hesse::calc_hesse(const IVP_U_Point *tp0, const IVP_U_Point *tp1, const IVP_U_Point *tp2)
{
#if IVP_ENABLE_X87_EMULATION
    ivp_calc_hesse(this, tp0, tp1, tp2);
#else
    IVP_DOUBLE a0, a1, a2, b0, b1, b2;

    // calculate (non-normized) normal
    IVP_DOUBLE fp0 = tp0->k[0];
    IVP_DOUBLE fp1 = tp0->k[1];
    IVP_DOUBLE fp2 = tp0->k[2];
    a0 = tp1->k[0] - fp0;
    a1 = tp1->k[1] - fp1;
    a2 = tp1->k[2] - fp2;
    b0 = tp2->k[0] - fp0;
    b1 = tp2->k[1] - fp1;
    b2 = tp2->k[2] - fp2;

    IVP_DOUBLE c0 = b1 * a2 - a1 * b2;
    IVP_DOUBLE c1 = b2 * a0 - a2 * b0;
    IVP_DOUBLE c2 = b0 * a1 - a0 * b1;

    // calculate hesse-area
    this->k[0] = c0;
    this->k[1] = c1;
    this->k[2] = c2;
    this->hesse_val = -(this->k[0] * fp0 + this->k[1] * fp1 + this->k[2] * fp2);
#endif
};

void IVP_U_Hesse::calc_hesse(const IVP_U_Float_Point *tp0,
                             const IVP_U_Float_Point *tp1,
                             const IVP_U_Float_Point *tp2)
{
#if IVP_ENABLE_X87_EMULATION
    ivp_calc_hesse(this, tp0, tp1, tp2);
#else
    IVP_DOUBLE a0, a1, a2, b0, b1, b2;

    // calculate (non-normized) normal
    IVP_DOUBLE fp0 = (IVP_DOUBLE)tp0->k[0];
    IVP_DOUBLE fp1 = (IVP_DOUBLE)tp0->k[1];
    IVP_DOUBLE fp2 = (IVP_DOUBLE)tp0->k[2];
    a0 = tp1->k[0] - fp0;
    a1 = tp1->k[1] - fp1;
    a2 = tp1->k[2] - fp2;
    b0 = tp2->k[0] - fp0;
    b1 = tp2->k[1] - fp1;
    b2 = tp2->k[2] - fp2;

    IVP_DOUBLE c0 = b1 * a2 - a1 * b2;
    IVP_DOUBLE c1 = b2 * a0 - a2 * b0;
    IVP_DOUBLE c2 = b0 * a1 - a0 * b1;

    // calculate hesse-area
    this->k[0] = c0;
    this->k[1] = c1;
    this->k[2] = c2;
    this->hesse_val = -(this->k[0] * fp0 + this->k[1] * fp1 + this->k[2] * fp2);
#endif
};

void IVP_U_Hesse::normize()
{
#if IVP_ENABLE_X87_EMULATION && !defined(IVP_NO_DOUBLE)
    struct Plane { double k[3], distance; };
    const Plane plane = ivp_x87_evaluate<Plane>("normized plane", [&](auto &fp, Plane &out) {
        const auto inverse_length = fp.divide(fp.load(1.0), fp.square_root(ivp_x87_point_square(fp, *this)));
        for (int i = 0; i < 3; ++i)
            out.k[i] = fp.store_double(fp.multiply(inverse_length, fp.load(k[i])));
        out.distance = fp.store_double(fp.multiply(inverse_length, fp.load(hesse_val)));
    });
    for (int i = 0; i < 3; ++i)
        k[i] = plane.k[i];
    hesse_val = plane.distance;
#else
    IVP_DOUBLE l = 1.0 / this->real_length();
    this->mult(l);
    hesse_val *= l;
#endif
}

void IVP_U_Float_Hesse::mult_hesse(IVP_DOUBLE factor)
{
    mult(factor);
    hesse_val *= factor;
}

void IVP_U_Float_Hesse::proj_on_plane(const IVP_U_Float_Point *p, IVP_U_Float_Point *result) const
{
    IVP_DOUBLE ql = quad_length();
    if (ql < P_DOUBLE_EPS) { result->set(p); return; }
    result->add_multiple(p, this, -get_dist(p) / ql);
}

void IVP_U_Float_Hesse::calc_hesse(const IVP_U_Float_Point *tp0, const IVP_U_Float_Point *tp1, const IVP_U_Float_Point *tp2)
{
#if IVP_ENABLE_X87_EMULATION
    ivp_calc_hesse(this, tp0, tp1, tp2);
#else
    IVP_DOUBLE a0, a1, a2, b0, b1, b2;

    // calculate (non-normized) normal
    IVP_DOUBLE fp0 = tp0->k[0];
    IVP_DOUBLE fp1 = tp0->k[1];
    IVP_DOUBLE fp2 = tp0->k[2];
    a0 = tp1->k[0] - fp0;
    a1 = tp1->k[1] - fp1;
    a2 = tp1->k[2] - fp2;
    b0 = tp2->k[0] - fp0;
    b1 = tp2->k[1] - fp1;
    b2 = tp2->k[2] - fp2;

    IVP_DOUBLE c0 = b1 * a2 - a1 * b2;
    IVP_DOUBLE c1 = b2 * a0 - a2 * b0;
    IVP_DOUBLE c2 = b0 * a1 - a0 * b1;

    // calc hesse-plane
    this->k[0] = (IVP_FLOAT)c0;
    this->k[1] = (IVP_FLOAT)c1;
    this->k[2] = (IVP_FLOAT)c2;
    this->hesse_val = (IVP_FLOAT) - (this->k[0] * fp0 + this->k[1] * fp1 + this->k[2] * fp2);
#endif
};

void IVP_U_Float_Hesse::calc_hesse_val(const IVP_U_Float_Point *p0)
{
    this->hesse_val = -this->dot_product(p0);
}

void IVP_U_Float_Hesse::normize()
{
    IVP_DOUBLE len = this->real_length();
    if (len < P_DOUBLE_EPS) { this->set_to_zero(); hesse_val = 0.0f; return; }
    IVP_DOUBLE l = 1.0f / len;
    this->mult(l);
    hesse_val *= l;
}

void IVP_U_Matrix::interpolate(const IVP_U_Matrix *m1, const IVP_U_Matrix *m2, IVP_DOUBLE i_factor)
{
    // i_factor aus [0,1] -> this = interpolation between m1 & m2
    for (int r = 0; r < 3; r++)
    {
        rows[r].set_interpolate(&m1->rows[r], &m2->rows[r], i_factor);
    }
    vv.set_interpolate(m1->get_position(), m2->get_position(), i_factor);
}

IVP_RETURN_TYPE IVP_U_Matrix::real_invert(IVP_DOUBLE epsilon)
{
#if IVP_ENABLE_X87_EMULATION && !defined(IVP_NO_DOUBLE)
    IVP_X87_Arithmetic fp(IVP_X87_Control::current());
    IVP_U_Float80 cofactors[3][3];
    for (int row = 0; row < 3; ++row)
    {
        const int a = (row + 1) % 3, b = (row + 2) % 3;
        for (int col = 0; col < 3; ++col)
        {
            const int y = (col + 1) % 3, z = (col + 2) % 3;
            cofactors[row][col] = fp.subtract(
                fp.multiply(fp.load(get_elem(a, y)), fp.load(get_elem(b, z))),
                fp.multiply(fp.load(get_elem(b, y)), fp.load(get_elem(a, z))));
            // The third cofactor's X component remains in a register.
            if (row != 2 || col != 0)
                cofactors[row][col] = fp.round_double(cofactors[row][col]);
        }
    }
    const IVP_U_Float80 determinant = fp.add(fp.add(
        fp.multiply(cofactors[0][2], fp.load(get_elem(0, 2))),
        fp.multiply(cofactors[0][1], fp.load(get_elem(0, 1)))),
        fp.multiply(cofactors[0][0], fp.load(get_elem(0, 0))));
    const IVP_X87_Arithmetic::Relation relation = fp.compare(fp.absolute(determinant), fp.load(epsilon));
    if (relation == IVP_X87_Arithmetic::LESS || relation == IVP_X87_Arithmetic::UNORDERED)
        return IVP_FAULT;
    const IVP_U_Float80 inverse_determinant = fp.divide(fp.load(1.0), determinant);
    for (int row = 0; row < 3; ++row)
        for (int col = 0; col < 3; ++col)
            set_elem(col, row, fp.store_double(fp.multiply(cofactors[row][col], inverse_determinant)));
    IVP_U_Point position;
    vmult3(&vv, &position);
    vv.set_negative(&position);
    return IVP_OK;
#else

    // real inversion using determinant algorithm

    IVP_U_Point r0;
    r0.inline_calc_cross_product(&rows[1], &rows[2]);
    IVP_U_Point r1;
    r1.inline_calc_cross_product(&rows[2], &rows[0]);
    IVP_U_Point r2;
    r2.inline_calc_cross_product(&rows[0], &rows[1]);

    IVP_DOUBLE D = rows[0].dot_product(&r0);  // main determinant

    if (IVP_Inline_Math::fabsd(D) < epsilon)
    {
        return IVP_FAULT;  // cannot invert, may happen
    }
    IVP_DOUBLE DI = 1.0f / D;
    r0.mult(DI);
    r1.mult(DI);
    r2.mult(DI);
    set_col(IVP_INDEX_X, &r0);
    set_col(IVP_INDEX_Y, &r1);
    set_col(IVP_INDEX_Z, &r2);

    IVP_U_Point p;
    this->vmult3(&this->vv, &p);
    vv.set_negative(&p);

    return IVP_OK;
#endif
}

IVP_DOUBLE IVP_U_Matrix3::get_determinante() const
{
    IVP_U_Point r0;
    r0.inline_calc_cross_product(&rows[1], &rows[2]);
    IVP_DOUBLE D = rows[0].dot_product(&r0);  // main determinant
    return D;
}

IVP_RETURN_TYPE IVP_U_Matrix3::real_invert(IVP_DOUBLE epsilon)
{
    // real inversion using determinant algorithm

    IVP_U_Point r0;
    r0.inline_calc_cross_product(&rows[1], &rows[2]);
    IVP_U_Point r1;
    r1.inline_calc_cross_product(&rows[2], &rows[0]);
    IVP_U_Point r2;
    r2.inline_calc_cross_product(&rows[0], &rows[1]);

    IVP_DOUBLE D = rows[0].dot_product(&r0);  // main determinant

    if (IVP_Inline_Math::fabsd(D) < epsilon)
    {
        return IVP_FAULT;  // cannot invert, may happen
    }
    IVP_DOUBLE DI = 1.0f / D;
    r0.mult(DI);
    r1.mult(DI);
    r2.mult(DI);
    set_col(IVP_INDEX_X, &r0);
    set_col(IVP_INDEX_Y, &r1);
    set_col(IVP_INDEX_Z, &r2);

    return IVP_OK;
}

void IVP_U_Matrix::init()
{
    P_MEM_CLEAR(this);
    set_elem(0, 0, 1.0f);
    set_elem(1, 1, 1.0f);
    set_elem(2, 2, 1.0f);
}

void IVP_U_Matrix3::init3()
{
    P_MEM_CLEAR(this);
    set_elem(0, 0, 1.0f);
    set_elem(1, 1, 1.0f);
    set_elem(2, 2, 1.0f);
}

IVP_RETURN_TYPE IVP_U_Matrix::real_invert(const IVP_U_Matrix *m, IVP_DOUBLE epsilon)
{
    // overloaded
    this->set_matrix(m);
    return this->real_invert(epsilon);
}

void IVP_U_Matrix::rotate(IVP_COORDINATE_INDEX axis, IVP_FLOAT angle, IVP_U_Matrix *m_out)
{
    static const int pm[5] = {1, 2, 0, 1, 2};
    const int *p = &pm[axis];

    IVP_DOUBLE SA = IVP_Inline_Math::sind(angle);
    IVP_DOUBLE CA = IVP_Inline_Math::cosd(angle);
    IVP_U_Matrix m_rot;
    P_MEM_CLEAR(&m_rot);
    m_rot.set_elem(p[2], p[2], 1);
    m_rot.set_elem(p[0], p[0], CA);
    m_rot.set_elem(p[1], p[1], CA);
    m_rot.set_elem(p[0], p[1], -SA);
    m_rot.set_elem(p[1], p[0], SA);
    m_rot.mmult4(this, m_out);
}

void IVP_U_Matrix::rotate_invers(IVP_COORDINATE_INDEX axis, IVP_FLOAT angle, IVP_U_Matrix *m_out)
{
    static const int pm[5] = {1, 2, 0, 1, 2};
    const int *p = &pm[axis];

    IVP_DOUBLE SA = IVP_Inline_Math::sind(angle);
    IVP_DOUBLE CA = IVP_Inline_Math::cosd(angle);
    IVP_U_Matrix m_rot;
    P_MEM_CLEAR(&m_rot);
    m_rot.set_elem(p[2], p[2], 1);
    m_rot.set_elem(p[0], p[0], CA);
    m_rot.set_elem(p[0], p[1], SA);
    m_rot.set_elem(p[1], p[0], -SA);
    m_rot.set_elem(p[1], p[1], CA);
    this->mi2mult4(&m_rot, m_out);
}

void IVP_U_Matrix3::init_rotated3(IVP_COORDINATE_INDEX axis, IVP_FLOAT angle)
{
    static const int pm[5] = {1, 2, 0, 1, 2};
    const int *p = &pm[axis];

    IVP_DOUBLE SA = IVP_Inline_Math::sind(angle);
    IVP_DOUBLE CA = IVP_Inline_Math::cosd(angle);
    P_MEM_CLEAR(this);
    this->set_elem(p[2], p[2], 1.0f);
    this->set_elem(p[0], p[0], CA);
    this->set_elem(p[1], p[1], CA);
    this->set_elem(p[0], p[1], -SA);
    this->set_elem(p[1], p[0], SA);
}

void IVP_U_Matrix::init_rows4(const IVP_U_Point *v0, const IVP_U_Point *v1, const IVP_U_Point *v2, const IVP_U_Point *shift)
{
    // initialize transponed from v0v1v2, vx is stored in rows
    rows[0].set(v0);
    rows[1].set(v1);
    rows[2].set(v2);

    if (shift)
    {
        vv.set(shift);
    }
    else
    {
        vv.set_to_zero();
    }
}

// init orthornomized matrix given a Bs-axis in As coords
// result is a matrix m_Bs_f_As
void IVP_U_Matrix3::init_normized3_col(const IVP_U_Point *vp, IVP_COORDINATE_INDEX coordinate)
{
    IVP_U_Point v0 = *vp;
    v0.normize();
#if IVP_ENABLE_X87_EMULATION && !defined(IVP_NO_DOUBLE)
    // RVA 0x0EB60: the differences are fsub/fstp qword; the cross product components
    // a*b - c*d are computed in ST and stored once
    IVP_X87_Arithmetic fp(IVP_X87_Control::current());
    IVP_U_Point v2(v0.k[1], fp.store_double(fp.subtract(fp.load(v0.k[2]), fp.load(v0.k[0]))), -v0.k[1]);
    if (v2.normize() == IVP_FAULT)
    {
        v2.set(v0.k[2], -v0.k[2], fp.store_double(fp.subtract(fp.load(v0.k[1]), fp.load(v0.k[0]))));
        v2.normize();
    }
    IVP_U_Point v1;
    for (int axis = 0; axis < 3; ++axis)
    {
        const int y = (axis + 1) % 3, z = (axis + 2) % 3;
        v1.k[axis] = fp.store_double(fp.subtract(fp.multiply(fp.load(v2.k[y]), fp.load(v0.k[z])),
            fp.multiply(fp.load(v2.k[z]), fp.load(v0.k[y]))));
    }
#else
    IVP_U_Point v2(v0.k[1], v0.k[2] - v0.k[0], -v0.k[1]);  // orthogonal vector
    if (v2.normize() == IVP_FAULT)
    {
        v2.set(v0.k[2], -v0.k[2], v0.k[1] - v0.k[0]);
        v2.normize();
    }
    IVP_U_Point v1;
    v1.inline_calc_cross_product(&v2, &v0);
#endif

    unsigned int p[5] = {0, 1, 2, 0, 1};
    unsigned int i0 = coordinate;
    unsigned int i1 = i0 + 1;
    unsigned int i2 = i1 + 1;

    set_col(IVP_COORDINATE_INDEX(p[i0]), &v0);
    set_col(IVP_COORDINATE_INDEX(p[i1]), &v1);
    set_col(IVP_COORDINATE_INDEX(p[i2]), &v2);
}

// init orthornomized matrix given an As-axis in Bs coords
// result is a matrix m_Bs_f_As
void IVP_U_Matrix3::init_normized3_row(const IVP_U_Point *vp, IVP_COORDINATE_INDEX coordinate)
{
    IVP_U_Point v0 = *vp;
    v0.normize();
    IVP_U_Point v2(v0.k[1], v0.k[2] - v0.k[0], -v0.k[1]);  // orthogonal vector
    if (v2.normize() == IVP_FAULT)
    {
        v2.set(v0.k[2], -v0.k[2], v0.k[1] - v0.k[0]);
        v2.normize();
    }
    IVP_U_Point v1;
    v1.inline_calc_cross_product(&v2, &v0);

    unsigned int p[5] = {0, 1, 2, 0, 1};
    unsigned int i0 = coordinate;
    unsigned int i1 = i0 + 1;
    unsigned int i2 = i1 + 1;

    rows[p[i0]].set(&v0);
    rows[p[i1]].set(&v1);
    rows[p[i2]].set(&v2);
}

// init orthornomized matrix given a Bs-axis and a Cs-axis in As coords
// result is a matrix m_Bs_f_As
void IVP_U_Matrix3::init_normized3_col(const IVP_U_Point *vb, IVP_COORDINATE_INDEX index_b, const IVP_U_Point *vc)
{
    IVP_U_Point v0 = *vb;
    v0.normize();
    IVP_U_Point v2;
    v2.inline_calc_cross_product_and_normize(&v0, vc);
    IVP_U_Point v1;
    v1.inline_calc_cross_product(&v2, &v0);

    unsigned int p[5] = {0, 1, 2, 0, 1};
    unsigned int i0 = index_b;
    unsigned int i1 = i0 + 1;
    unsigned int i2 = i1 + 1;

    set_col(IVP_COORDINATE_INDEX(p[i0]), &v0);
    set_col(IVP_COORDINATE_INDEX(p[i1]), &v1);
    set_col(IVP_COORDINATE_INDEX(p[i2]), &v2);
}

// init orthornomized matrix given an As-axis in Bs coords
// result is a matrix m_Bs_f_As
void IVP_U_Matrix3::init_normized3_row(const IVP_U_Point *vb, IVP_COORDINATE_INDEX index_b, const IVP_U_Point *vc)
{
    IVP_U_Point v0 = *vb;
    v0.normize();
    IVP_U_Point v2;
    v2.inline_calc_cross_product_and_normize(&v0, vc);
    IVP_U_Point v1;
    v1.inline_calc_cross_product(&v2, &v0);

    unsigned int p[5] = {0, 1, 2, 0, 1};
    unsigned int i0 = index_b;
    unsigned int i1 = i0 + 1;
    unsigned int i2 = i1 + 1;

    rows[p[i0]].set(&v0);
    rows[p[i1]].set(&v1);
    rows[p[i2]].set(&v2);
}

void IVP_U_Matrix3::init_rows3(const IVP_U_Point *v0, const IVP_U_Point *v1, const IVP_U_Point *v2)
{
    rows[0].set(v0);
    rows[1].set(v1);
    rows[2].set(v2);
}

void IVP_U_Matrix3::init_columns3(const IVP_U_Point *v0, const IVP_U_Point *v1, const IVP_U_Point *v2)
{
    set_elem(0, 0, v0->k[0]);
    set_elem(1, 0, v0->k[1]);
    set_elem(2, 0, v0->k[2]);
    set_elem(0, 1, v1->k[0]);
    set_elem(1, 1, v1->k[1]);
    set_elem(2, 1, v1->k[2]);
    set_elem(0, 2, v2->k[0]);
    set_elem(1, 2, v2->k[1]);
    set_elem(2, 2, v2->k[2]);
}

void IVP_U_Matrix::init_columns4(const IVP_U_Point *v0, const IVP_U_Point *v1, const IVP_U_Point *v2, const IVP_U_Point *shift)
{
    set_elem(0, 0, v0->k[0]);
    set_elem(1, 0, v0->k[1]);
    set_elem(2, 0, v0->k[2]);
    set_elem(0, 1, v1->k[0]);
    set_elem(1, 1, v1->k[1]);
    set_elem(2, 1, v1->k[2]);
    set_elem(0, 2, v2->k[0]);
    set_elem(1, 2, v2->k[1]);
    set_elem(2, 2, v2->k[2]);
    if (shift)
    {
        vv.set(shift);
    }
    else
    {
        vv.set_to_zero();
    }
}

void IVP_U_Matrix::init_rot_multiple(const IVP_U_Point *angles, IVP_DOUBLE factor)
{  // angles.k[0] = beta, [1] = gamma [2] = alpha,
    // mout = m_gamma * m_beta * m_alpha = m_k[1] * m_k[0] * m_k[2]
    IVP_DOUBLE x, y;
    if (angles->k[0])
    {
        x = IVP_Inline_Math::cosd(angles->k[0] * factor);
        y = IVP_Inline_Math::sind(angles->k[0] * factor);
    }
    else
    {
        x = 1.0f;
        y = 0.0f;
    }

    IVP_DOUBLE u, w;
    if (angles->k[1])
    {
        u = IVP_Inline_Math::cosd(angles->k[1] * factor);
        w = IVP_Inline_Math::sind(angles->k[1] * factor);
    }
    else
    {
        u = 1.0f;
        w = 0.0f;
    }

    IVP_DOUBLE c, s;
    if (angles->k[2])
    {
        c = IVP_Inline_Math::cosd(angles->k[2] * factor);
        s = IVP_Inline_Math::sind(angles->k[2] * factor);
    }
    else
    {
        c = 1.0f;
        s = 0.0f;
    }

    vv.set_to_zero();

    set_elem(0, 0, u * c + w * y * s);
    set_elem(0, 1, w * y * c - u * s);
    set_elem(0, 2, w * x);
    set_elem(1, 0, x * s);
    set_elem(1, 1, x * c);
    set_elem(1, 2, -y);
    set_elem(2, 0, y * u * s - w * c);
    set_elem(2, 1, u * y * c + w * s);
    set_elem(2, 2, u * x);
}

#if IVP_ENABLE_X87_EMULATION && !defined(IVP_NO_DOUBLE)
// A 3x3 product: out[r][c] is the sum of factors[r][k] * right(k, c) over k, right being transposed for Transposed, added
// in the order that `row(r)`, the sequence of a row, has; one double store each.
template <bool Transposed, class Row>
static IVP_X87_FORCEINLINE void ivp_matrix_product_rows(const IVP_DOUBLE factors[3][3], const IVP_U_Matrix3 *right, IVP_DOUBLE out[3][3], const Row &row)
{
    typedef IVP_X87_Vector<double> Three;
    (void)factors, (void)right;
#if IVP_X87_POINT_LANES
    if (ivp_x87_processor_fuses && IVP_X87_Control::is_extended_nearest())
    {
        const double *const rows[3] = {right->get_row(0), right->get_row(1), right->get_row(2)};
        const unsigned decided = ivp_x87_matrix_product_lanes(factors, rows, Transposed, out);
        for (int r = 0; r < 3; ++r)
        {
            const bool good = (decided >> r & 1) != 0;
            const Three seen = {{out[r][0], out[r][1], out[r][2]}};
            ivp_x87_certificate_seen<Three>("matrix product", row(r), seen, good);
            if (good) continue;
            const Three result = ivp_x87_evaluate_undecided<Three>("matrix product", row(r));
            for (int c = 0; c < 3; ++c) out[r][c] = result.k[c];
        }
        return;
    }
#endif
    for (int r = 0; r < 3; ++r)
    {
        const Three result = ivp_x87_evaluate<Three>("matrix product", row(r));
        for (int c = 0; c < 3; ++c) out[r][c] = result.k[c];
    }
}
// a - b, or a + b: one rounding per component
template <bool Add>
static void ivp_point_sum(IVP_U_Point *out, const IVP_U_Point *a, const IVP_U_Point *b)
{
    const IVP_X87_Vector<double> sum = ivp_x87_evaluate<IVP_X87_Vector<double> >("point sum", [&](auto &fp, IVP_X87_Vector<double> &result) {
        for (int k = 0; k < 3; ++k)
            result.k[k] = fp.store_double(Add ? fp.add(fp.load(a->k[k]), fp.load(b->k[k])) : fp.subtract(fp.load(a->k[k]), fp.load(b->k[k])));
    });
    for (int k = 0; k < 3; ++k)
        out->k[k] = sum.k[k];
}
#endif

void IVP_U_Matrix::mmult4(const IVP_U_Matrix *mb, IVP_U_Matrix *m_out) const
{
#if IVP_ENABLE_X87_EMULATION && !defined(IVP_NO_DOUBLE)
    // RVA 0x0EC90: vmult3 (0x0F6F0) of mb's shift first; out = this * mb row by row,
    // column 0 as (b00*a0 + b20*a2) + b10*a1, columns 1 and 2 as (b2c*a2 + b1c*a1) + b0c*a0;
    // the shift is v + this.vv, one rounding per component
    IVP_U_Point shift;
    this->vmult3(&mb->vv, &shift);
    IVP_DOUBLE out[3][3], factors[3][3];
    for (int r = 0; r < 3; ++r)
        for (int k = 0; k < 3; ++k)
            factors[r][k] = get_elem(r, k);
    ivp_matrix_product_rows<false>(factors, mb, out, [&](int r) {
        return [=](auto &fp, IVP_X87_Vector<double> &result) {
            const auto a0 = fp.load(get_elem(r, 0)), a1 = fp.load(get_elem(r, 1)), a2 = fp.load(get_elem(r, 2));
            const auto b = [&](int row, int col) { return fp.load(mb->get_elem(row, col)); };
            result.k[0] = fp.store_double(ivp_x87_dot3(fp, b(0, 0), a0, b(2, 0), a2, b(1, 0), a1));
            result.k[1] = fp.store_double(ivp_x87_dot3(fp, b(2, 1), a2, b(1, 1), a1, b(0, 1), a0));
            result.k[2] = fp.store_double(ivp_x87_dot3(fp, b(2, 2), a2, b(1, 2), a1, b(0, 2), a0));
        };
    });
    for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c)
            m_out->set_elem(r, c, out[r][c]);
    ivp_point_sum<true>(&m_out->vv, &shift, &vv);
#else
    inline_mmult4(mb, m_out);
#endif
}

void IVP_U_Matrix::mimult4(const IVP_U_Matrix *mb, IVP_U_Matrix *m_out) const
{
#if IVP_ENABLE_X87_EMULATION && !defined(IVP_NO_DOUBLE)
    // RVA 0x0EDE0: the shift difference is stored as doubles and goes through inline_vimult3
    // (0x0F760); out = this^T * mb with a = column r of this: column 0 as (b00*a0 + b20*a2) + b10*a1,
    // column 1 as (b11*a1 + b21*a2) + b01*a0, column 2 as (b02*a0 + b22*a2) + b12*a1
    IVP_U_Point difference;
    ivp_point_sum<false>(&difference, &mb->vv, &vv);
    this->vimult3(&difference, &m_out->vv);
    IVP_DOUBLE out[3][3], factors[3][3];
    for (int r = 0; r < 3; ++r)
        for (int k = 0; k < 3; ++k)
            factors[r][k] = get_elem(k, r);
    ivp_matrix_product_rows<false>(factors, mb, out, [&](int r) {
        return [=](auto &fp, IVP_X87_Vector<double> &result) {
            const auto a0 = fp.load(get_elem(0, r)), a1 = fp.load(get_elem(1, r)), a2 = fp.load(get_elem(2, r));
            const auto b = [&](int row, int col) { return fp.load(mb->get_elem(row, col)); };
            result.k[0] = fp.store_double(ivp_x87_dot3(fp, b(0, 0), a0, b(2, 0), a2, b(1, 0), a1));
            result.k[1] = fp.store_double(ivp_x87_dot3(fp, b(1, 1), a1, b(2, 1), a2, b(0, 1), a0));
            result.k[2] = fp.store_double(ivp_x87_dot3(fp, b(0, 2), a0, b(2, 2), a2, b(1, 2), a1));
        };
    });
    for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c)
            m_out->set_elem(r, c, out[r][c]);
#else
    inline_mimult4(mb, m_out);
#endif
}

#if IVP_ENABLE_X87_EMULATION
// Template parameters preserve each transform's accumulation order without
// selecting an arithmetic operation at runtime.
// (m[First] * p[First] + m[Second] * p[Second]) + m[Third] * p[Third]
template <int First, int Second, int Third>
static IVP_U_Float80 ivp_dot3(IVP_X87_Arithmetic &fp, const IVP_U_Float80 *m, const IVP_U_Float80 *p)
{
    const IVP_U_Float80 a = fp.multiply(m[First], p[First]);
    const IVP_U_Float80 b = fp.multiply(m[Second], p[Second]);
    const IVP_U_Float80 c = fp.multiply(m[Third], p[Third]);
    return fp.add(fp.add(a, b), c);
}

// Row `axis` of the matrix (its column for Inverse) times the point.
template <bool Inverse, int First, int Second, int Third, class Fp, class V>
static IVP_X87_FORCEINLINE auto ivp_matrix_projection(Fp &fp, const IVP_U_Matrix3 *matrix, const V *point, int axis)
{
    return ivp_x87_dot3(fp,
        fp.load(Inverse ? matrix->get_elem(First, axis) : matrix->get_elem(axis, First)), point[First],
        fp.load(Inverse ? matrix->get_elem(Second, axis) : matrix->get_elem(axis, Second)), point[Second],
        fp.load(Inverse ? matrix->get_elem(Third, axis) : matrix->get_elem(axis, Third)), point[Third]);
}

template <bool Transpose>
static void ivp_matrix_product(const IVP_U_Matrix3 *left,
    const IVP_U_Matrix3 *right, IVP_U_Matrix3 *output)
{
    // the output is written at the end, so it may be either input
    IVP_DOUBLE values[3][3], factors[3][3];
    for (int row = 0; row < 3; ++row)
        for (int col = 0; col < 3; ++col)
            factors[row][col] = left->get_elem(row, col);
    ivp_matrix_product_rows<Transpose>(factors, right, values, [&](int row) {
        return [=](auto &fp, IVP_X87_Vector<double> &result) {
            const decltype(fp.load(left->get_elem(0, 0))) point[3] = {fp.load(left->get_elem(row, 0)),
                fp.load(left->get_elem(row, 1)), fp.load(left->get_elem(row, 2))};
            result.k[0] = fp.store_double(ivp_matrix_projection<!Transpose, 1, 0, 2>(fp, right, point, 0));
            result.k[1] = fp.store_double(ivp_matrix_projection<!Transpose, 2, 1, 0>(fp, right, point, 1));
            result.k[2] = fp.store_double(ivp_matrix_projection<!Transpose, 2, 1, 0>(fp, right, point, 2));
        };
    });
    for (int row = 0; row < 3; ++row)
        for (int col = 0; col < 3; ++col)
            output->set_elem(row, col, values[row][col]);
}

template <class Point>
static void ivp_matrix_transform_position(const IVP_U_Matrix *matrix,
    const Point *input, IVP_U_Point *output)
{
    const double *const rows[3] = {matrix->get_row(0), matrix->get_row(1), matrix->get_row(2)};
    const double local[3] = {input->k[0], input->k[1], input->k[2]};
    const IVP_X87_Vector<double> result = ivp_x87_evaluate_lanes<IVP_X87_Vector<double> >("position",
        IVP_X87_LANES_CALL(ivp_x87_position_lanes(rows, matrix->vv.k, local, true, out.k)), [&](auto &fp, IVP_X87_Vector<double> &out) {
        const auto x = fp.load(input->k[0]), y = fp.load(input->k[1]), z = fp.load(input->k[2]);
        const auto product = [&](int row, int col, const auto &factor) { return fp.multiply(fp.load(matrix->get_elem(row, col)), factor); };
        // The product is added to the previously accumulated sum; the sums of row 0 and the first two of row 1 are doubles.
        const auto sum0 = fp.round_double(fp.add(product(0, 2, z),
            fp.round_double(fp.add(product(0, 1, y), fp.round_double(product(0, 0, x))))));
        const auto sum1 = fp.add(product(1, 2, z), fp.round_double(fp.add(product(1, 1, y), fp.round_double(product(1, 0, x)))));
        const auto sum2 = fp.add(product(2, 2, z), fp.add(product(2, 1, y), product(2, 0, x)));
        out.k[0] = fp.store_double(fp.add(sum0, fp.load(matrix->vv.k[0])));
        out.k[1] = fp.store_double(fp.add(sum1, fp.load(matrix->vv.k[1])));
        out.k[2] = fp.store_double(fp.add(sum2, fp.load(matrix->vv.k[2])));
    });
    for (int axis = 0; axis < 3; ++axis)
        output->k[axis] = result.k[axis];
}

template <bool Inverse>
static void ivp_matrix_transform_direction(const IVP_U_Matrix3 *matrix,
    const IVP_U_Float_Point *input, IVP_U_Float_Point *output)
{
    const double *const rows[3] = {matrix->get_row(0), matrix->get_row(1), matrix->get_row(2)};
    const IVP_X87_Vector<float> result = ivp_x87_evaluate_lanes<IVP_X87_Vector<float> >("direction",
        IVP_X87_LANES_CALL(ivp_x87_direction_lanes(rows, Inverse, input->k, out.k)), [&](auto &fp, IVP_X87_Vector<float> &out) {
        const decltype(fp.load(input->k[0])) point[3] = {fp.load(input->k[0]), fp.load(input->k[1]), fp.load(input->k[2])};
        out.k[0] = fp.store_float(ivp_matrix_projection<Inverse, 1, 2, 0>(fp, matrix, point, 0));
        out.k[1] = fp.store_float(ivp_matrix_projection<Inverse, 0, 1, 2>(fp, matrix, point, 1));
        out.k[2] = fp.store_float(ivp_x87_within_double(fp, ivp_matrix_projection<Inverse, 0, 1, 2>(fp, matrix, point, 2)));
    });
    for (int axis = 0; axis < 3; ++axis)
        output->k[axis] = result.k[axis];
}

#if !defined(IVP_NO_DOUBLE)
template <bool Inverse>
static void ivp_matrix_transform_direction(const IVP_U_Matrix3 *matrix, const IVP_U_Point *input, IVP_U_Point *output)
{
    const double *const rows[3] = {matrix->get_row(0), matrix->get_row(1), matrix->get_row(2)};
    const IVP_X87_Vector<double> result = ivp_x87_evaluate_lanes<IVP_X87_Vector<double> >("double direction",
        IVP_X87_LANES_CALL(ivp_x87_direction_lanes(rows, Inverse, input->k, out.k)), [&](auto &fp, IVP_X87_Vector<double> &out) {
        const decltype(fp.load(input->k[0])) point[3] = {fp.load(input->k[0]), fp.load(input->k[1]), fp.load(input->k[2])};
        out.k[0] = fp.store_double(ivp_matrix_projection<Inverse, 2, 1, 0>(fp, matrix, point, 0));
        out.k[1] = fp.store_double(ivp_matrix_projection<Inverse, 0, 2, 1>(fp, matrix, point, 1));
        out.k[2] = fp.store_double(ivp_matrix_projection<Inverse, 0, 2, 1>(fp, matrix, point, 2));
    });
    for (int axis = 0; axis < 3; ++axis)
        output->k[axis] = result.k[axis];
}
#endif

// The translated point stays on the x87 stack; each row sum is stored once.
template <class In, class Out>
static void ivp_matrix_inverse_position(const char *place, const IVP_U_Matrix *matrix, const In *input, Out *output)
{
    typedef typename std::remove_reference<decltype(output->k[0])>::type T;
    const IVP_X87_Vector<T> result = ivp_x87_inverse_position<T>(place, matrix->get_row(0), matrix->get_row(1), matrix->get_row(2), matrix->vv.k, input->k);
    for (int axis = 0; axis < 3; ++axis)
        output->k[axis] = result.k[axis];
}
#endif

void IVP_U_Matrix3::mmult3(const IVP_U_Matrix3 *mb, IVP_U_Matrix3 *m_out) const
{
#if IVP_ENABLE_X87_EMULATION
    ivp_matrix_product<false>(this, mb, m_out);
#else
    inline_mmult3(mb,m_out);
#endif
}

void IVP_U_Matrix3::mimult3(const IVP_U_Matrix3 *mb, IVP_U_Matrix3 *m_out) const
{
#if IVP_ENABLE_X87_EMULATION && !defined(IVP_NO_DOUBLE)
    // RVA 0x0EFE0: out = this^T * mb with a = column r of this: columns 0 and 2 as (b0c*a0 + b2c*a2) + b1c*a1,
    // column 1 as (b01*a0 + b11*a1) + b21*a2
    IVP_DOUBLE out[3][3], factors[3][3];
    for (int r = 0; r < 3; ++r)
        for (int k = 0; k < 3; ++k)
            factors[r][k] = get_elem(k, r);
    ivp_matrix_product_rows<false>(factors, mb, out, [&](int r) {
        return [=](auto &fp, IVP_X87_Vector<double> &result) {
            const auto a0 = fp.load(get_elem(0, r)), a1 = fp.load(get_elem(1, r)), a2 = fp.load(get_elem(2, r));
            const auto b = [&](int row, int col) { return fp.load(mb->get_elem(row, col)); };
            result.k[0] = fp.store_double(ivp_x87_dot3(fp, b(0, 0), a0, b(2, 0), a2, b(1, 0), a1));
            result.k[1] = fp.store_double(ivp_x87_dot3(fp, b(0, 1), a0, b(1, 1), a1, b(2, 1), a2));
            result.k[2] = fp.store_double(ivp_x87_dot3(fp, b(0, 2), a0, b(2, 2), a2, b(1, 2), a1));
        };
    });
    for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c)
            m_out->set_elem(r, c, out[r][c]);
#else
    inline_mimult3(mb, m_out);
#endif
}

void IVP_U_Matrix::mi2mult4(const IVP_U_Matrix *mb, IVP_U_Matrix *m_out) const
{
    /* m_out = this * mb^T */
    this->mi2mult3(mb, m_out);
    IVP_U_Point v_shift_korr;
    m_out->vmult3(&mb->vv, &v_shift_korr);
#if IVP_ENABLE_X87_EMULATION && !defined(IVP_NO_DOUBLE)
    // RVA 0x0F107: fld/fsub/fstp qword per component (rounded in ST first)
    ivp_point_sum<false>(&m_out->vv, &this->vv, &v_shift_korr);
#else
    m_out->vv.subtract(&this->vv, &v_shift_korr);
#endif
}

void IVP_U_Matrix3::mi2mult3(const IVP_U_Matrix3 *mb, IVP_U_Matrix3 *m_out) const
{
#if IVP_ENABLE_X87_EMULATION
    ivp_matrix_product<true>(this, mb, m_out);
#else
    IVP_U_Point row[3];
    for(int r=0;r<3;++r) mb->inline_vmult3(&rows[r],&row[r]);
    for(int r=0;r<3;++r) m_out->rows[r].set(&row[r]);
#endif
}

void IVP_U_Matrix::transpose()
{
    for (int i = 1; i < 3; i++)
    {
        for (int j = 0; j < i; j++)
        {
            IVP_DOUBLE v = get_elem(i, j);
            set_elem(i, j, get_elem(j, i));
            set_elem(j, i, v);
        }
    }
    IVP_U_Point v_shift_korr;
    this->vmult3(&this->vv, &v_shift_korr);
    vv.set_negative(&v_shift_korr);
};

void IVP_U_Matrix3::transpose3()
{
    for (int i = 1; i < 3; i++)
    {
        for (int j = 0; j < i; j++)
        {
            IVP_DOUBLE v = get_elem(i, j);
            set_elem(i, j, get_elem(j, i));
            set_elem(j, i, v);
        }
    }
};

void IVP_U_Matrix3::set_transpose3(const IVP_U_Matrix3 *in)
{
    set_elem(0, 0, in->get_elem(0, 0));
    set_elem(1, 1, in->get_elem(1, 1));
    set_elem(2, 2, in->get_elem(2, 2));
    for (int i = 1; i < 3; i++)
    {
        for (int j = 0; j < i; j++)
        {
            IVP_DOUBLE v = in->get_elem(i, j);
            set_elem(i, j, in->get_elem(j, i));
            set_elem(j, i, v);
        }
    }
};

void IVP_U_Matrix::set_transpose(const IVP_U_Matrix *in)
{
    set_elem(0, 0, in->get_elem(0, 0));
    set_elem(1, 1, in->get_elem(1, 1));
    set_elem(2, 2, in->get_elem(2, 2));
    for (int i = 1; i < 3; i++)
    {
        for (int j = 0; j < i; j++)
        {
            IVP_DOUBLE v = in->get_elem(i, j);
            set_elem(i, j, in->get_elem(j, i));
            set_elem(j, i, v);
        }
    }

    IVP_U_Point v_shift_korr;
    this->vmult3(&in->vv, &v_shift_korr);
    vv.set_negative(&v_shift_korr);
};

#if !defined(IVP_NO_DOUBLE)
void IVP_U_Matrix::vimult4(const IVP_U_Point *p_in, IVP_U_Float_Point *p_out) const
{
#if IVP_ENABLE_X87_EMULATION
    ivp_matrix_inverse_position("inverse position to floats", this, p_in, p_out);
#else
    inline_vimult4(p_in, p_out);
#endif
};
void IVP_U_Matrix::vimult4(const IVP_U_Point *p_in, IVP_U_Point *p_out) const
{
#if IVP_ENABLE_X87_EMULATION
    // 0x0F3E0: the translated point stays on the x87 stack; each row sum ends in a double
    ivp_matrix_inverse_position("inverse position to doubles", this, p_in, p_out);
#else
    inline_vimult4(p_in, p_out);
#endif
};
#endif

void IVP_U_Matrix::vimult4(const IVP_U_Float_Point *p_in, IVP_U_Float_Point *p_out) const
{
#if IVP_ENABLE_X87_EMULATION
    // 0x0F450: as the double versions, the row sums stored as floats
    ivp_matrix_inverse_position("inverse float position", this, p_in, p_out);
#else
    inline_vimult4(p_in, p_out);
#endif
};

void IVP_U_Matrix::vmult4(const IVP_U_Float_Point *p_in, IVP_U_Float_Point *p_out) const
{
#if IVP_ENABLE_X87_EMULATION
    // 0x0F4C0: column by column; the x and y row sums are doubles after every step (y also adds its translation
    // before the store), the z row sum stays on the x87 stack; x adds its translation last
    const IVP_X87_Vector<float> result = ivp_x87_evaluate<IVP_X87_Vector<float> >("float position", [&](auto &fp, IVP_X87_Vector<float> &out) {
        const auto x = fp.load(p_in->k[0]), y = fp.load(p_in->k[1]), z = fp.load(p_in->k[2]);
        IVP_DOUBLE a = fp.store_double(fp.multiply(fp.load(get_elem(0, 0)), x));
        IVP_DOUBLE b = fp.store_double(fp.multiply(fp.load(get_elem(1, 0)), x));
        a = fp.store_double(fp.add(fp.multiply(fp.load(get_elem(0, 1)), y), fp.load(a)));
        b = fp.store_double(fp.add(fp.multiply(fp.load(get_elem(1, 1)), y), fp.load(b)));
        a = fp.store_double(fp.add(fp.multiply(fp.load(get_elem(0, 2)), z), fp.load(a)));
        b = fp.store_double(fp.add(fp.add(fp.multiply(fp.load(get_elem(1, 2)), z), fp.load(b)), fp.load(vv.k[1])));
        const auto c = ivp_x87_dot3(fp, fp.load(get_elem(2, 0)), x, fp.load(get_elem(2, 1)), y, fp.load(get_elem(2, 2)), z);
        out.k[0] = fp.store_float(fp.add(fp.load(a), fp.load(vv.k[0])));
        out.k[1] = fp.store_float(fp.load(b));
        out.k[2] = fp.store_float(fp.add(c, fp.load(vv.k[2])));
    });
    for (int axis = 0; axis < 3; ++axis)
        p_out->k[axis] = result.k[axis];
#else
    inline_vmult4(p_in, p_out);
#endif
};

#if !defined(IVP_NO_DOUBLE)
void IVP_U_Matrix::vmult4(const IVP_U_Point *p_in, IVP_U_Point *p_out) const
{
#if IVP_ENABLE_X87_EMULATION
    ivp_matrix_transform_position(this, p_in, p_out);
#else
    inline_vmult4(p_in,p_out);
#endif
};

void IVP_U_Matrix::vmult4(const IVP_U_Float_Point *p_in, IVP_U_Point *p_out) const
{
#if IVP_ENABLE_X87_EMULATION
    ivp_matrix_transform_position(this, p_in, p_out);
#else
    inline_vmult4(p_in,p_out);
#endif
};
#endif

void IVP_U_Matrix3::vmult3(const IVP_U_Float_Point *p_in, IVP_U_Float_Point *p_out) const
{
#if IVP_ENABLE_X87_EMULATION
    ivp_matrix_transform_direction<false>(this, p_in, p_out);
#else
    inline_vmult3(p_in,p_out);
#endif
};

#if !defined(IVP_NO_DOUBLE)
void IVP_U_Matrix3::vmult3(const IVP_U_Point *p_in, IVP_U_Point *p_out) const
{
#if IVP_ENABLE_X87_EMULATION
    ivp_matrix_transform_direction<false>(this, p_in, p_out);
#else
    inline_vmult3(p_in,p_out);
#endif
};

void IVP_U_Matrix3::vimult3(const IVP_U_Point *p_in, IVP_U_Point *p_out) const
{
#if IVP_ENABLE_X87_EMULATION
    ivp_matrix_transform_direction<true>(this, p_in, p_out);
#else
    inline_vimult3(p_in,p_out);
#endif
};
#endif

void IVP_U_Matrix3::vimult3(const IVP_U_Float_Point *p_in, IVP_U_Float_Point *p_out) const
{
#if IVP_ENABLE_X87_EMULATION
    ivp_matrix_transform_direction<true>(this, p_in, p_out);
#else
    inline_vimult3(p_in,p_out);
#endif
};

void IVP_U_Matrix::shift_ws(const IVP_U_Point *v_in)
{
    this->vv.add(v_in);
};

// recursion possible , works in object coords space
void IVP_U_Matrix::shift_os(const IVP_U_Point *v_in)
{
    IVP_U_Point v_out;
    vmult3(v_in, &v_out);
    this->vv.add(&v_out);
};

IVP_ERROR_STRING IVP_U_Matrix::write_to_file(FILE *fp, const char *key)
{
    // mark beginning
    if (key)
    {
        fprintf(fp, "\t\t%s\n", key);
    }
    else
    {
        fprintf(fp, "\t\tMATRIX_START\n");
    }

    fprintf(fp, "\t\t\tMATRIX_ROT %g %g %g %g %g %g %g %g %g\n", this->get_elem(0, 0), this->get_elem(0, 1), this->get_elem(0, 2), this->get_elem(1, 0), this->get_elem(1, 1), this->get_elem(1, 2), this->get_elem(2, 0), this->get_elem(2, 1), this->get_elem(2, 2));

    fprintf(fp, "\t\t\tMATRIX_POS %g %g %g\n", this->vv.k[0], this->vv.k[1], this->vv.k[2]);

    // mark end
    fprintf(fp, "\t\tMATRIX_END\n");
    return IVP_NO_ERROR;
}

void IVP_U_Matrix::print(const char *headline)
{
    if (headline)
        printf("%s\n", headline);
    printf("mm\t%g %g %g\n\t%g %g %g\n\t%g %g %g\n",
           this->get_elem(0, 0),
           this->get_elem(0, 1),
           this->get_elem(0, 2),
           this->get_elem(1, 0),
           this->get_elem(1, 1),
           this->get_elem(1, 2),
           this->get_elem(2, 0),
           this->get_elem(2, 1),
           this->get_elem(2, 2));

    printf("vv\t%g %g %g\n",
           this->vv.k[0],
           this->vv.k[1],
           this->vv.k[2]);
}

IVP_ERROR_STRING IVP_U_Matrix::read_from_file(FILE *fp)
{
    char *cmd;
    while ((cmd = p_read_first_token(fp)))
    {

        if (strcasecmp("MATRIX_START", cmd) == 0)
        {
            continue;  // skip
        }

        if (strcasecmp("MATRIX_ROT", cmd) == 0)
        {
            int i;
            for (int r = 0; r < 3; r++)
            {
                for (i = 0; i < 3; i++)
                {
                    set_elem(r, i, get_float());
                }
            }
            continue;
        }

        if (strcasecmp("MATRIX_POS", cmd) == 0)
        {
            this->vv.k[0] = get_float();
            this->vv.k[1] = get_float();
            this->vv.k[2] = get_float();
            continue;
        }

        if (strcasecmp("MATRIX_END", cmd) == 0)
        {
            break;
        }
        printf("Load IVP_U_Matrix: Unknown Command\n'%s'!\n",
               cmd);
        CORE;
        return "ERROR in read Matrix";
    }
    return IVP_NO_ERROR;
}

IVP_DOUBLE IVP_U_Matrix3::quad_rot_distance_to(const IVP_U_Matrix3 *m2)
{

    IVP_DOUBLE sum = this->rows[0].quad_distance_to(&m2->rows[0]) + this->rows[1].quad_distance_to(&m2->rows[1]) + this->rows[2].quad_distance_to(&m2->rows[2]);
    return sum;
}

IVP_DOUBLE IVP_U_Matrix::quad_distance_to(const IVP_U_Matrix *m2)
{
    return quad_rot_distance_to(m2) + vv.quad_distance_to(&m2->vv);
}

void IVP_U_Point::calc_an_orthogonal(const IVP_U_Point *ip)
{
    // change sign of biggest coordinate
    this->set(ip);

    int max_pos = 0;
    IVP_DOUBLE max = 0.0f;
    int i;
    for (i = 2; i >= 0; i--)
    {
        IVP_DOUBLE h = IVP_Inline_Math::fabsd(k[i]);
        if (h > max)
        {
            max = h;
            max_pos = i;
        }
    }
    k[max_pos] *= -1;
    IVP_DOUBLE h;
    int other_pos = max_pos - 1;
    if (other_pos < 0)
        other_pos = 2;
    h = k[max_pos];
    k[max_pos] = k[other_pos];
    k[other_pos] = h;

    this->calc_cross_product(this, ip);  // geht auf sich selber
}

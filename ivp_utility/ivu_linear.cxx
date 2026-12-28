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
#include <ivu_evaluation.hxx>
#if IVP_X87_CERTIFICATES && (defined(__x86_64__) || defined(_M_X64)) && !defined(IVP_NO_DOUBLE)
#define IVP_VECTOR_LANES 1
#include <ivu_x87_cross.hxx>
#endif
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

#if !defined(IVP_NO_DOUBLE)
#if IVP_ENABLE_X87_EMULATION
struct IVP_Point_Interpolation
{
    const IVP_U_Point *a, *b;
    double weight;

    template <class Eval>
    void operator()(Eval &fp, double *out) const
    {
        const typename Eval::Value second = fp(weight), first = fp(1.0) - second;
        for (int j = 0; j < 2; ++j)
            out[j] = fp.store_double(first * fp(a->k[j]) + second * fp(b->k[j]));
        const typename Eval::Value x = fp.spill_double(first * fp(a->k[2]));
        const typename Eval::Value y = fp.spill_double(second * fp(b->k[2]));
        out[2] = fp.store_double(y + x);
    }
};
#endif

void IVP_U_Point::set_interpolate(const IVP_U_Point *p0, const IVP_U_Point *p1, IVP_DOUBLE s)
{
#if IVP_ENABLE_X87_EMULATION
    const IVP_Point_Interpolation blend = {p0, p1, s};
    double result[3];
    ivp_evaluate_stores<3>("point interpolation", blend, result);
    for (int axis = 0; axis < 3; ++axis) k[axis] = result[axis];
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
    return ivp_point_square<0, 1, 2>(fp, k);
}

IVP_U_Float80 IVP_U_Float_Point::real_length_extended(IVP_X87_Arithmetic &fp) const
{
    return fp.square_root(quad_length_extended(fp));
}

IVP_U_Float80 IVP_U_Float_Point::dot_product_extended(IVP_X87_Arithmetic &fp, const IVP_U_Float_Point *point) const
{
    return ivp_point_dot<2, 1, 0>(fp, k, point->k);
}

#if !defined(IVP_NO_DOUBLE)
IVP_U_Float80 IVP_U_Point::dot_product_extended(IVP_X87_Arithmetic &fp, const IVP_U_Point *point) const
{
    return ivp_point_dot<2, 1, 0>(fp, k, point->k);
}
#endif
#endif

#if IVP_ENABLE_X87_EMULATION
template <class T>
struct IVP_Point_Length
{
    const T *point;

    template <class Eval>
    void operator()(Eval &fp, double *out) const
    {
        *out = fp.return_double(fp.square_root(fp.template square<0, 1, 2>(point)));
    }
};

template <class T>
static double ivp_point_length(const T *point)
{
    const IVP_Point_Length<T> length = {point};
    double result;
    ivp_evaluate_stores<1>("point length", length, &result);
    return result;
}
#endif

IVP_DOUBLE IVP_U_Float_Point::real_length() const
{
#if IVP_ENABLE_X87_EMULATION
    return ivp_point_length(k);
#else
    return IVP_Inline_Math::sqrtd(this->quad_length());
#endif
}

#if IVP_X87_CERTIFICATES
template <class Arithmetic>
static float ivp_certified_component(Arithmetic &fp, typename Arithmetic::Register value, float)
{
    return fp.store_float(value);
}

template <class Arithmetic>
static double ivp_certified_component(Arithmetic &fp, typename Arithmetic::Register value, double)
{
    return fp.store_double(value);
}

template <class Arithmetic, class Point>
static bool ivp_normized_components(Point *point, int steps, Point &candidate, double *length)
{
    Arithmetic fp;
    typedef typename Arithmetic::Register Register;
    const double x = fp.load(point->k[0]), y = fp.load(point->k[1]), z = fp.load(point->k[2]);
    const Register square = fp.add(fp.add(fp.multiply(x, x), fp.multiply(y, y)), fp.multiply(z, z));
    if (!fp.decided() || fp.compare(square, fp.pair(P_DOUBLE_EPS)) != IVP_X87_Arithmetic::GREATER) return false;
    const Register factor = fp.inverse_root(square, steps);
    if (!fp.decided()) return false;
    for (int i = 0; i < 3; ++i)
        candidate.k[i] = ivp_certified_component(fp, fp.multiply(factor, point->k[i]), point->k[i]);
    if (length) *length = fp.store_double(fp.multiply(factor, square));
    return fp.decided();
}

template <class Point>
static bool ivp_try_normize(const IVP_X87_Control &control, Point *point, int steps, double *length)
{
    if (!ivp_x87_can_certify(control)) return false;
    Point candidate;
    double distance = 0;
    if (!ivp_normized_components<IVP_X87_Certified>(point, steps, candidate, length ? &distance : 0) &&
        !ivp_normized_components<IVP_Rounded>(point, steps, candidate, length ? &distance : 0)) return false;
#if IVP_X87_CERTIFICATES == 2
    IVP_X87_Arithmetic model(control);
    IVP_U_Float80 extended;
    Point reference;
    for (int i = 0; i < 3; ++i) reference.k[i] = point->k[i];
    if (ivp_point_normize(model, &reference, steps, length ? &extended : 0) != IVP_OK) abort();
    for (int i = 0; i < 3; ++i) ivp_x87_check_store("normize", candidate.k[i], reference.k[i]);
    if (length) ivp_x87_check_store("normize length", distance, model.return_double(extended));
#endif
    for (int i = 0; i < 3; ++i) point->k[i] = candidate.k[i];
    if (length) *length = distance;
    return true;
}
#endif

template <class Point>
static inline IVP_RETURN_TYPE ivp_point_normize(Point *point, int refinement_steps)
{
#if IVP_ENABLE_X87_EMULATION
    const IVP_X87_Control control = IVP_X87_Control::current();
#if IVP_X87_CERTIFICATES
    if (ivp_try_normize(control, point, refinement_steps, 0)) return IVP_OK;
#endif
    IVP_X87_Arithmetic fp(control);
    return ivp_point_normize(fp, point, refinement_steps);
#else
    const IVP_DOUBLE square = point->quad_length();
    if (square < P_DOUBLE_EPS)
        return IVP_FAULT;
    point->mult(IVP_Fast_Math::isqrt(square, refinement_steps));
    return IVP_OK;
#endif
}

#if !defined(IVP_NO_DOUBLE)
#if IVP_ENABLE_X87_EMULATION
IVP_U_Float80 IVP_U_Point::quad_length_extended(IVP_X87_Arithmetic &fp) const
{
    return ivp_point_square<0, 1, 2>(fp, k);
}

IVP_U_Float80 IVP_U_Point::real_length_extended(IVP_X87_Arithmetic &fp) const
{
    return fp.square_root(quad_length_extended(fp));
}
#endif

IVP_DOUBLE IVP_U_Point::real_length() const
{
#if IVP_ENABLE_X87_EMULATION
    return ivp_point_length(k);
#else
    return IVP_Inline_Math::sqrtd(this->quad_length());
#endif
}

IVP_RETURN_TYPE IVP_U_Point::fast_normize()
{
    return ivp_point_normize(this, 2);
}

IVP_DOUBLE IVP_U_Point::real_length_plus_normize()
{
#if IVP_ENABLE_X87_EMULATION
    const IVP_X87_Control control = IVP_X87_Control::current();
#if IVP_X87_CERTIFICATES
    double distance;
    if (ivp_try_normize(control, this, 3, &distance)) return distance;
#endif
    IVP_X87_Arithmetic fp(control);
    IVP_U_Float80 length;
    ivp_point_normize(fp, this, 3, &length);
    return fp.return_double(length);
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

IVP_DOUBLE IVP_U_Float_Point::real_length_plus_normize()
{
#if IVP_ENABLE_X87_EMULATION
    const IVP_X87_Control control = IVP_X87_Control::current();
#if IVP_X87_CERTIFICATES
    double distance;
    if (ivp_try_normize(control, this, 3, &distance)) return distance;
#endif
    IVP_X87_Arithmetic fp(control);
    IVP_U_Float80 length;
    ivp_point_normize(fp, this, 3, &length);
    return fp.return_double(length);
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
    return ivp_point_normize(this, 2);
}

IVP_RETURN_TYPE IVP_U_Float_Point::normize()
{
    return ivp_point_normize(this, 2);
}

#if !defined(IVP_NO_DOUBLE)
IVP_RETURN_TYPE IVP_U_Point::normize()
{
    return ivp_point_normize(this, 3);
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

#if IVP_ENABLE_X87_EMULATION
template <class Number>
struct IVP_Stored_Cross
{
    const Number *left;
    const Number *right;

    template <class Eval>
    static float store(Eval &fp, const typename Eval::Value &x, float *) { return fp.store_float(x); }
    template <class Eval>
    static double store(Eval &fp, const typename Eval::Value &x, double *) { return fp.store_double(x); }

    template <class Eval>
    void operator()(Eval &fp, Number *out) const
    {
        // Load before any component is written for in-place cross products.
        const typename Eval::Value ax = fp(left[0]), ay = fp(left[1]), az = fp(left[2]);
        const typename Eval::Value bx = fp(right[0]), by = fp(right[1]), bz = fp(right[2]);
        out[0] = store(fp, ay * bz - az * by, out);
        out[1] = store(fp, az * bx - ax * bz, out);
        out[2] = store(fp, ax * by - ay * bx, out);
    }
};
#endif

#if !defined(IVP_NO_DOUBLE)
void IVP_U_Point::calc_cross_product(const IVP_U_Point *v1, const IVP_U_Point *v2)
{
#if IVP_ENABLE_X87_EMULATION
    const IVP_Stored_Cross<IVP_DOUBLE> product = {v1->k, v2->k};
    const IVP_X87_Control control = IVP_X87_Control::current();
#if IVP_VECTOR_LANES
    double candidate[3];
    const bool lanes = ivp_x87_can_certify(control) && IVP_X87_Control::has_lanes();
    if (lanes && ivp_x87_cross_product_lanes(v1->k, v2->k, candidate))
    {
#if IVP_X87_CERTIFICATES == 2
        IVP_X87_Arithmetic model(control);
        IVP_Eval::Borrowed check(model);
        double expected[3];
        product(check, expected);
        for (int i = 0; i < 3; ++i)
            ivp_x87_check_store("cross lanes", candidate[i], expected[i]);
#endif
        for (int i = 0; i < 3; ++i) k[i] = candidate[i];
        return;
    }
    if (lanes)
    {
        ivp_evaluate_with<3, IVP_Rounded_Eval>("cross product", product, k, control);
        return;
    }
#endif
    ivp_evaluate_stores<3>("cross product", product, k, control);
#else
    inline_calc_cross_product(v1, v2);
#endif
}
#endif

void IVP_U_Float_Point::calc_cross_product(const IVP_U_Float_Point *v1, const IVP_U_Float_Point *v2)
{
#if IVP_ENABLE_X87_EMULATION
    const IVP_Stored_Cross<IVP_FLOAT> product = {v1->k, v2->k};
    ivp_evaluate_floats<3>("cross product", product, k);
#else
    inline_calc_cross_product(v1, v2);
#endif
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

void IVP_U_Hesse::calc_hesse(const IVP_U_Point *tp0, const IVP_U_Point *tp1, const IVP_U_Point *tp2)
{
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
};

void IVP_U_Hesse::calc_hesse(const IVP_U_Float_Point *tp0,
                             const IVP_U_Float_Point *tp1,
                             const IVP_U_Float_Point *tp2)
{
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
};

#if IVP_ENABLE_X87_EMULATION && !defined(IVP_NO_DOUBLE)
struct IVP_Plane_Normal
{
    const IVP_U_Hesse &plane;

    template <class Eval>
    void operator()(Eval &fp, double *out) const
    {
        const typename Eval::Value length = fp.square_root(fp.template square<0, 1, 2>(plane.k));
        const typename Eval::Value scale = fp(1.0) / length;
        for (int j = 0; j < 3; ++j) out[j] = fp.store_double(scale * fp(plane.k[j]));
        out[3] = fp.store_double(scale * fp(plane.hesse_val));
    }
};
#endif

void IVP_U_Hesse::normize()
{
#if IVP_ENABLE_X87_EMULATION && !defined(IVP_NO_DOUBLE)
    const IVP_Plane_Normal normal = {*this};
    double values[4];
    ivp_evaluate_stores<4>("plane normal", normal, values);
    for (int j = 0; j < 3; ++j) k[j] = values[j];
    hesse_val = values[3];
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

#if IVP_ENABLE_X87_EMULATION && !defined(IVP_NO_DOUBLE)
template <bool Inverse>
static void ivp_vmult3_extended(IVP_X87_Arithmetic &fp, const IVP_U_Matrix3 *matrix,
    const IVP_U_Point *p_in, IVP_U_Point *p_out);
#endif

IVP_RETURN_TYPE IVP_U_Matrix::real_invert(IVP_DOUBLE epsilon)
{
#if IVP_ENABLE_X87_EMULATION && !defined(IVP_NO_DOUBLE)
    IVP_X87_Arithmetic fp(IVP_X87_Control::current());
    IVP_U_Float80 elements[3][3], cofactors[3][3];
    for (int row = 0; row < 3; ++row)
        for (int col = 0; col < 3; ++col)
            elements[row][col] = fp.load(get_elem(row, col));

    for (int row = 0; row < 3; ++row)
    {
        const int a = (row + 1) % 3, b = (row + 2) % 3;
        for (int col = 0; col < 3; ++col)
        {
            const int y = (col + 1) % 3, z = (col + 2) % 3;
            const IVP_X87_Value ay(fp, elements[a][y]), bz(fp, elements[b][z]);
            const IVP_X87_Value by(fp, elements[b][y]), az(fp, elements[a][z]);
            cofactors[row][col] = ivp_cross_component(ay, az, by, bz).value;
            // The third cofactor's X component remains in a register.
            if (row != 2 || col != 0)
                cofactors[row][col] = fp.load(fp.store_double(cofactors[row][col]));
        }
    }
    const IVP_U_Float80 determinant = ivp_point_dot<2, 1, 0>(fp, cofactors[0], elements[0]);
    const IVP_X87_Arithmetic::Relation relation = fp.compare(fp.absolute(determinant), fp.load(epsilon));
    if (relation == IVP_X87_Arithmetic::LESS || relation == IVP_X87_Arithmetic::UNORDERED)
        return IVP_FAULT;
    const IVP_U_Float80 inverse_determinant = fp.divide(fp.load(1.0), determinant);
    for (int row = 0; row < 3; ++row)
        for (int col = 0; col < 3; ++col)
            set_elem(col, row, fp.store_double(fp.multiply(cofactors[row][col], inverse_determinant)));
    IVP_U_Point position;
    ivp_vmult3_extended<false>(fp, this, &vv, &position);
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
    IVP_U_Point v2(v0.k[1], v0.k[2] - v0.k[0], -v0.k[1]);  // orthogonal vector
    if (v2.normize() == IVP_FAULT)
    {
        v2.set(v0.k[2], -v0.k[2], v0.k[1] - v0.k[0]);
        v2.normize();
    }
    IVP_U_Point v1;
    v1.calc_cross_product(&v2, &v0);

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
    v1.calc_cross_product(&v2, &v0);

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
    v1.calc_cross_product(&v2, &v0);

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
    v1.calc_cross_product(&v2, &v0);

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

#if IVP_ENABLE_X87_EMULATION
#if IVP_VECTOR_LANES
// out[i] = the sum of factors[i][k] * rows[k]; a bit for every row of `out` that is decided
static IVP_X87_ROW_FN unsigned ivp_x87_matrix_product_lanes(const double factors[3][3], const double *const rows[3], bool transposed, double out[3][3])
{
    IVP_X87_Lanes column[3];
    if (transposed)
        lanes_columns(rows, column);
    else
        for (int i = 0; i < 3; ++i) column[i] = lanes_three(rows[i]);
    const IVP_X87_Lane_Mask loaded = lanes_and(lanes_and(lanes_loaded(column[0]), lanes_loaded(column[1])), lanes_loaded(column[2]));
    unsigned decided = 0;
    for (int i = 0; i < 3; ++i)
    {
        IVP_X87_Lanes low, error;
        const IVP_X87_Lanes factor[3] = {lanes_all(factors[i][0]), lanes_all(factors[i][1]), lanes_all(factors[i][2])};
        const IVP_X87_Lanes sum = lanes_dot(column, factor, &low, &error);
        decided |= static_cast<unsigned>(lanes_finish(out[i], sum, low, error, lanes_and(loaded, lanes_loaded(lanes_three(factors[i]))))) << i;
    }
    return decided;
}
#endif

template <bool Transpose, bool LeftTranspose>
static void ivp_matrix_product(IVP_X87_Arithmetic &fp, const IVP_X87_Control &control, const IVP_U_Matrix3 *left,
    const IVP_U_Matrix3 *right, IVP_U_Matrix3 *output)
{
    IVP_DOUBLE values[3][3];
#if IVP_VECTOR_LANES
    unsigned ready = 0;
    double candidate[3][3];
    const bool enabled = ivp_x87_can_certify(control) && IVP_X87_Control::has_lanes();
    if (enabled)
    {
        double factors[3][3], axes[3][3];
        const double *rows[3] = {axes[0], axes[1], axes[2]};
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
            {
                factors[i][j] = LeftTranspose ? left->get_elem(j, i) : left->get_elem(i, j);
                axes[i][j] = right->get_elem(i, j);
            }
        ready = ivp_x87_matrix_product_lanes(factors, rows, Transpose, candidate);
        // Resolve only the rows the lanes could not settle. Column zero
        // sums Y,X,Z and the other columns sum Z,Y,X.
        for (int r = 0; ready != 7 && r < 3; ++r)
        {
            if (ready & (1u << r)) continue;
            IVP_Rounded_Eval retry;
            candidate[r][0] = retry.store_double(retry.project<!Transpose, 1, 0, 2>(right, factors[r], 0));
            for (int c = 1; c < 3; ++c)
                candidate[r][c] = retry.store_double(retry.project<!Transpose, 2, 1, 0>(right, factors[r], c));
            if (retry.decided()) ready |= 1u << r;
        }
    }
#else
    (void)control;
#endif
    for (int row = 0; row < 3; ++row)
    {
#if IVP_VECTOR_LANES && IVP_X87_CERTIFICATES == 1
        if (ready & (1u << row))
        {
            for (int i = 0; i < 3; ++i) values[row][i] = candidate[row][i];
            continue;
        }
#endif
        const IVP_U_Float80 point[3] = {
            fp.load(LeftTranspose ? left->get_elem(0, row) : left->get_elem(row, 0)),
            fp.load(LeftTranspose ? left->get_elem(1, row) : left->get_elem(row, 1)),
            fp.load(LeftTranspose ? left->get_elem(2, row) : left->get_elem(row, 2)) };
        values[row][0] = fp.store_double(ivp_matrix_projection<!Transpose, 1, 0, 2>(fp, right, point, 0));
        values[row][1] = fp.store_double(ivp_matrix_projection<!Transpose, 2, 1, 0>(fp, right, point, 1));
        values[row][2] = fp.store_double(ivp_matrix_projection<!Transpose, 2, 1, 0>(fp, right, point, 2));
#if IVP_VECTOR_LANES && IVP_X87_CERTIFICATES == 2
        if (ready & (1u << row))
            for (int i = 0; i < 3; ++i)
                ivp_x87_check_store("matrix product", candidate[row][i], values[row][i]);
#endif
    }
    for (int row = 0; row < 3; ++row)
        for (int col = 0; col < 3; ++col)
            output->set_elem(row, col, values[row][col]);
}

#if IVP_X87_CERTIFICATES && !defined(IVP_NO_DOUBLE)
void ivp_subtract_stored_points(IVP_DOUBLE *out, const float *left, const float *right, IVP_X87_Control control)
{
    IVP_X87_Arithmetic fp(control);
    for (int i = 0; i < 3; ++i)
        out[i] = fp.store_double(fp.subtract(fp.load(left[i]), fp.load(right[i])));
}
#endif

#if IVP_POINT_MULTIPLE_LANES
template <class By, class Start, class Out>
static IVP_X87_LANES_OP bool lanes_multiple(const By *by, double scale, const Start *start, Out *out)
{
    const IVP_X87_Lanes from = lanes_three(by), to = lanes_three(start), factor = lanes_all(scale);
    IVP_X87_Lane_Mask decided = lanes_and(lanes_loaded(factor), lanes_and(lanes_loaded_as(by, from), lanes_loaded_as(start, to)));
    IVP_X87_Lanes lo, error, rest;
    const IVP_X87_Lanes product = lanes_multiply(from, factor, &lo, &error), sum = lanes_two_sum(product, to, &rest);
    lanes_sum_rest(sum, rest, lo, error);
    return lanes_finish(out, sum, lo, error, decided);
}
IVP_X87_ROW_FN bool ivp_try_point_multiple(const double *by, double scale, const double *start, double *out)
{
    return lanes_multiple(by, scale, start, out);
}
IVP_X87_ROW_FN bool ivp_try_point_multiple(const float *by, double scale, const double *start, double *out)
{
    return lanes_multiple(by, scale, start, out);
}
IVP_X87_ROW_FN bool ivp_try_point_multiple(const float *by, double scale, const float *start, float *out)
{
    // Only the float store is observed. Binary64 loses at most one
    // unit each on the product and the sum. Eight units cover both
    // evaluations and rounding the bound. Refine a canceled lane
    // before sending a whole point to the model.
    const IVP_X87_Lanes from = lanes_three(by), to = lanes_three(start), factor = lanes_all(scale);
    const IVP_X87_Lanes product = lanes_mul(from, factor), sum = lanes_add(product, to);
    const IVP_X87_Lanes size = lanes_add(lanes_abs(product), lanes_abs(to));
    const IVP_X87_Lanes error = lanes_mul(size, lanes_all(8.0 / 9007199254740992.0));
    if (lanes_finish(out, sum, lanes_all(0), error, lanes_loaded(factor))) return true;
    return lanes_multiple(by, scale, start, out);
}
#endif

// Stage all three components before writing any of them. Input, output
// and a row of the matrix may refer to the same storage.
template <class Transform, class Matrix, class Input, class Output>
static void ivp_transform(const Matrix *matrix, const IVP_U_Point *axis, const Input *in, Output *out)
{
    (void)axis;
    const IVP_X87_Control control = IVP_X87_Control::current();
#if IVP_X87_CERTIFICATES
    if (ivp_x87_can_certify(control))
    {
        IVP_Certified_Eval fast;
        Output candidate;
#if IVP_VECTOR_LANES
        const double *rows[3] = {axis[0].k, axis[1].k, axis[2].k};
        if (!IVP_X87_Control::has_lanes() || !Transform::lanes(rows, matrix, in, &candidate))
#endif
            Transform::apply(fast, matrix, in, &candidate);
        bool accepted = fast.decided();
        if (!accepted)
        {
            IVP_Rounded_Eval retry;
            Transform::apply(retry, matrix, in, &candidate);
            accepted = retry.decided();
        }
        if (accepted)
        {
#if IVP_X87_CERTIFICATES == 2
            IVP_X87_Arithmetic model(control);
            IVP_Eval::Borrowed check(model);
            Output reference;
            Transform::apply(check, matrix, in, &reference);
            for (int i = 0; i < 3; ++i)
                ivp_x87_check_store("matrix transform", candidate.k[i], reference.k[i]);
#endif
            for (int i = 0; i < 3; ++i) out->k[i] = candidate.k[i];
            return;
        }
    }
#endif
    IVP_X87_Arithmetic model(control);
    IVP_Eval::Borrowed fp(model);
    Transform::apply(fp, matrix, in, out);
}

template <bool Inverse>
struct IVP_Direction
{
#if IVP_VECTOR_LANES
    template <class Point>
    static bool lanes(const double *const rows[3], const IVP_U_Matrix3 *, const Point *in, Point *out)
    {
        return ivp_x87_direction_lanes(rows, Inverse, in->k, out->k);
    }
#endif
    template <class Eval>
    static void apply(Eval &fp, const IVP_U_Matrix3 *matrix, const IVP_U_Float_Point *in, IVP_U_Float_Point *out)
    {
        const typename Eval::Value y = fp.template project<Inverse, 0, 1, 2>(matrix, in->k, 1);
        const double z = fp.store_double(fp.template project<Inverse, 0, 1, 2>(matrix, in->k, 2));
        const typename Eval::Value x = fp.template project<Inverse, 1, 2, 0>(matrix, in->k, 0);
        out->k[0] = fp.store_float(x);
        out->k[1] = fp.store_float(y);
        out->k[2] = fp.store_float(fp(z));
    }
#ifndef IVP_NO_DOUBLE
    template <class Eval>
    static void apply(Eval &fp, const IVP_U_Matrix3 *matrix, const IVP_U_Point *in, IVP_U_Point *out)
    {
        const typename Eval::Value y = fp.template project<Inverse, 0, 2, 1>(matrix, in->k, 1);
        const double z = fp.store_double(fp.template project<Inverse, 0, 2, 1>(matrix, in->k, 2));
        const typename Eval::Value x = fp.template project<Inverse, 2, 1, 0>(matrix, in->k, 0);
        out->k[0] = fp.store_double(x);
        out->k[1] = fp.store_double(y);
        out->k[2] = z;
    }
#endif
};

struct IVP_Position
{
#if IVP_VECTOR_LANES
    template <class Input>
    static bool lanes(const double *const rows[3], const IVP_U_Matrix *matrix, const Input *in, IVP_U_Point *out)
    {
        return ivp_x87_position_lanes<true>(rows, matrix->vv.k, in->k, out->k);
    }
#endif
    template <class Eval, class Point>
    static void apply(Eval &fp, const IVP_U_Matrix *matrix, const Point *in, IVP_U_Point *out)
    {
        double values[3];
        for (int axis = 0; axis < 3; ++axis)
        {
            typename Eval::Value sum = fp(matrix->get_elem(axis, 0)) * fp(in->k[0]);
            if (axis != 2) sum = fp.spill_double(sum);
            for (int col = 1; col < 3; ++col)
            {
                sum = fp(matrix->get_elem(axis, col)) * fp(in->k[col]) + sum;
                if (axis == 0 || (axis == 1 && col == 1)) sum = fp.spill_double(sum);
            }
            values[axis] = fp.store_double(sum + fp(matrix->vv.k[axis]));
        }
        for (int i = 0; i < 3; ++i) out->k[i] = values[i];
    }
};

#ifndef IVP_NO_DOUBLE
struct IVP_Inverse_Position
{
#if IVP_VECTOR_LANES
    template <class Output>
    static bool lanes(const double *const rows[3], const IVP_U_Matrix *matrix, const IVP_U_Point *in, Output *out)
    {
        return ivp_x87_inverse_position_lanes(rows, matrix->vv.k, in->k, out->k);
    }
#endif
    template <class Eval>
    static float store(Eval &fp, const typename Eval::Value &x, IVP_U_Float_Point *) { return fp.store_float(x); }
    template <class Eval>
    static double store(Eval &fp, const typename Eval::Value &x, IVP_U_Point *) { return fp.store_double(x); }

    template <class Eval, class Point>
    static void apply(Eval &fp, const IVP_U_Matrix *matrix, const IVP_U_Point *in, Point *out)
    {
        typename Eval::Vector translated;
        for (int i = 0; i < 3; ++i)
            translated[i] = fp.store_extended(fp(in->k[i]) - fp(matrix->vv.k[i]));
        Point result;
        for (int axis = 0; axis < 3; ++axis)
            result.k[axis] = store(fp, fp.template project<true, 2, 1, 0>(matrix, translated, axis), out);
        for (int i = 0; i < 3; ++i) out->k[i] = result.k[i];
    }
};
#endif
#endif

void IVP_U_Matrix::mmult4(const IVP_U_Matrix *mb, IVP_U_Matrix *m_out) const
{
#if IVP_ENABLE_X87_EMULATION && !defined(IVP_NO_DOUBLE)
    const IVP_X87_Control control = IVP_X87_Control::current();
    IVP_X87_Arithmetic fp(control);
    IVP_U_Point v_shift_korr;
    ivp_vmult3_extended<false>(fp, this, &mb->vv, &v_shift_korr);
    ivp_matrix_product<false, false>(fp, control, this, mb, m_out);
    for (int axis = 0; axis < 3; ++axis)
        m_out->vv.k[axis] = fp.store_double(fp.add(fp.load(vv.k[axis]), fp.load(v_shift_korr.k[axis])));
#else
    inline_mmult4(mb, m_out);
#endif
}

void IVP_U_Matrix::mimult4(const IVP_U_Matrix *mb, IVP_U_Matrix *m_out) const
{
#if IVP_ENABLE_X87_EMULATION && !defined(IVP_NO_DOUBLE)
    const IVP_X87_Control control = IVP_X87_Control::current();
    IVP_X87_Arithmetic fp(control);
    IVP_U_Point v_shift_korr;
    for (int axis = 0; axis < 3; ++axis)
        v_shift_korr.k[axis] = fp.store_double(fp.subtract(fp.load(mb->vv.k[axis]), fp.load(vv.k[axis])));
    ivp_vmult3_extended<true>(fp, this, &v_shift_korr, &m_out->vv);
    ivp_matrix_product<false, true>(fp, control, this, mb, m_out);
#else
    inline_mimult4(mb, m_out);
#endif
}

void IVP_U_Matrix3::mmult3(const IVP_U_Matrix3 *mb, IVP_U_Matrix3 *m_out) const
{
#if IVP_ENABLE_X87_EMULATION
    const IVP_X87_Control control = IVP_X87_Control::current();
    IVP_X87_Arithmetic fp(control);
    ivp_matrix_product<false, false>(fp, control, this, mb, m_out);
#else
    inline_mmult3(mb,m_out);
#endif
}

void IVP_U_Matrix3::mimult3(const IVP_U_Matrix3 *mb, IVP_U_Matrix3 *m_out) const
{
#if IVP_ENABLE_X87_EMULATION
    const IVP_X87_Control control = IVP_X87_Control::current();
    IVP_X87_Arithmetic fp(control);
    ivp_matrix_product<false, true>(fp, control, this, mb, m_out);
#else
    inline_mimult3(mb, m_out);
#endif
}

void IVP_U_Matrix::mi2mult4(const IVP_U_Matrix *mb, IVP_U_Matrix *m_out) const
{
    /* m_out = this * mb^T */
#if IVP_ENABLE_X87_EMULATION && !defined(IVP_NO_DOUBLE)
    const IVP_X87_Control control = IVP_X87_Control::current();
    IVP_X87_Arithmetic fp(control);
    ivp_matrix_product<true, false>(fp, control, this, mb, m_out);
    IVP_U_Point v_shift_korr;
    ivp_vmult3_extended<false>(fp, m_out, &mb->vv, &v_shift_korr);
#else
    this->mi2mult3(mb, m_out);
    IVP_U_Point v_shift_korr;
    m_out->vmult3(&mb->vv, &v_shift_korr);
#endif
    m_out->vv.subtract(&this->vv, &v_shift_korr);
}

void IVP_U_Matrix3::mi2mult3(const IVP_U_Matrix3 *mb, IVP_U_Matrix3 *m_out) const
{
#if IVP_ENABLE_X87_EMULATION
    const IVP_X87_Control control = IVP_X87_Control::current();
    IVP_X87_Arithmetic fp(control);
    ivp_matrix_product<true, false>(fp, control, this, mb, m_out);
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
    ivp_transform<IVP_Inverse_Position>(this, rows, p_in, p_out);
#else
    inline_vimult4(p_in, p_out);
#endif
};
void IVP_U_Matrix::vimult4(const IVP_U_Point *p_in, IVP_U_Point *p_out) const
{
#if IVP_ENABLE_X87_EMULATION
    ivp_transform<IVP_Inverse_Position>(this, rows, p_in, p_out);
#else
    inline_vimult4(p_in, p_out);
#endif
};
#endif

void IVP_U_Matrix::vimult4(const IVP_U_Float_Point *p_in, IVP_U_Float_Point *p_out) const
{
    inline_vimult4(p_in, p_out);
};

void IVP_U_Matrix::vmult4(const IVP_U_Float_Point *p_in, IVP_U_Float_Point *p_out) const
{
    inline_vmult4(p_in, p_out);
};

#if !defined(IVP_NO_DOUBLE)
void IVP_U_Matrix::vmult4(const IVP_U_Point *p_in, IVP_U_Point *p_out) const
{
#if IVP_ENABLE_X87_EMULATION
    ivp_transform<IVP_Position>(this, rows, p_in, p_out);
#else
    inline_vmult4(p_in,p_out);
#endif
};

void IVP_U_Matrix::vmult4(const IVP_U_Float_Point *p_in, IVP_U_Point *p_out) const
{
#if IVP_ENABLE_X87_EMULATION
    ivp_transform<IVP_Position>(this, rows, p_in, p_out);
#else
    inline_vmult4(p_in,p_out);
#endif
};
#endif

void IVP_U_Matrix3::vmult3(const IVP_U_Float_Point *p_in, IVP_U_Float_Point *p_out) const
{
#if IVP_ENABLE_X87_EMULATION
    ivp_transform<IVP_Direction<false> >(this, rows, p_in, p_out);
#else
    inline_vmult3(p_in,p_out);
#endif
};

#if !defined(IVP_NO_DOUBLE)
#if IVP_ENABLE_X87_EMULATION
template <bool Inverse>
static void ivp_vmult3_extended(IVP_X87_Arithmetic &fp, const IVP_U_Matrix3 *matrix,
    const IVP_U_Point *p_in, IVP_U_Point *p_out)
{
    IVP_Eval::Borrowed eval(fp);
    IVP_Direction<Inverse>::apply(eval, matrix, p_in, p_out);
}
#endif

void IVP_U_Matrix3::vmult3(const IVP_U_Point *p_in, IVP_U_Point *p_out) const
{
#if IVP_ENABLE_X87_EMULATION
    ivp_transform<IVP_Direction<false> >(this, rows, p_in, p_out);
#else
    inline_vmult3(p_in,p_out);
#endif
};

void IVP_U_Matrix3::vimult3(const IVP_U_Point *p_in, IVP_U_Point *p_out) const
{
#if IVP_ENABLE_X87_EMULATION
    ivp_transform<IVP_Direction<true> >(this, rows, p_in, p_out);
#else
    inline_vimult3(p_in,p_out);
#endif
};
#endif

void IVP_U_Matrix3::vimult3(const IVP_U_Float_Point *p_in, IVP_U_Float_Point *p_out) const
{
#if IVP_ENABLE_X87_EMULATION
    ivp_transform<IVP_Direction<true> >(this, rows, p_in, p_out);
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

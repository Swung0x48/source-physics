// Copyright (C) Ipion Software GmbH 1999-2000. All rights reserved.

// IVP_EXPORT_PROTECTED

#ifndef IVP_U_LINEAR_PIII_INCLUDED
#define IVP_U_LINEAR_PIII_INCLUDED

#ifdef IVP_PIII

#include <ivu_linear.hxx>

inline void IVP_U_Float_Point::set_negative(const IVP_U_Float_Point *p_source)
{
    IVP_IF_PREFETCH_ENABLED(IVP_TRUE)
    {
        IVP_DOUBLE a = p_source->k[0];
        IVP_DOUBLE b = p_source->k[1];
        a = -a;
        IVP_DOUBLE c = p_source->k[2];
        b = -b;
        c = -c;
        k[0] = (IVP_FLOAT)a;
        k[1] = (IVP_FLOAT)b;
        k[2] = (IVP_FLOAT)c;
    }
    else
    {
        IVP_DOUBLE a = p_source->k[0];
        IVP_DOUBLE b = p_source->k[1];
        a = -a;
        IVP_DOUBLE c = p_source->k[2];
        b = -b;
        c = -c;
        k[0] = (IVP_FLOAT)a;
        k[1] = (IVP_FLOAT)b;
        k[2] = (IVP_FLOAT)c;
    }
}

inline void IVP_U_Float_Point::mult(IVP_DOUBLE factor)
{
    IVP_IF_PREFETCH_ENABLED(IVP_TRUE)
    {
        IVP_DOUBLE a, b, c;
        a = k[0] * factor;
        b = k[1] * factor;
        c = k[2] * factor;
        k[0] = (IVP_FLOAT)a;
        k[1] = (IVP_FLOAT)b;
        k[2] = (IVP_FLOAT)c;
    }
    else
    {
        IVP_DOUBLE a, b, c;
        a = k[0] * factor;
        b = k[1] * factor;
        c = k[2] * factor;
        k[0] = (IVP_FLOAT)a;
        k[1] = (IVP_FLOAT)b;
        k[2] = (IVP_FLOAT)c;
    }
}

inline void IVP_U_Float_Point::set_pairwise_mult(const IVP_U_Float_Point *v1, const IVP_U_Float_Point *v2)
{
    // pairwise multiple
    IVP_IF_PREFETCH_ENABLED(IVP_TRUE)
    {
        IVP_DOUBLE a, b, c;
        a = v1->k[0] * v2->k[0];
        b = v1->k[1] * v2->k[1];
        c = v1->k[2] * v2->k[2];

        k[0] = a;
        k[1] = b;
        k[2] = c;
    }
    else
    {
        IVP_DOUBLE a, b, c;
        a = v1->k[0] * v2->k[0];
        b = v1->k[1] * v2->k[1];
        c = v1->k[2] * v2->k[2];

        k[0] = a;
        k[1] = b;
        k[2] = c;
    }
}

inline void IVP_U_Float_Point::add(const IVP_U_Float_Point *v1, const IVP_U_Float_Point *v2)
{
    IVP_IF_PREFETCH_ENABLED(IVP_TRUE)
    {
        IVP_DOUBLE a = v1->k[0] + v2->k[0];
        IVP_DOUBLE b = v1->k[1] + v2->k[1];
        IVP_DOUBLE c = v1->k[2] + v2->k[2];
        k[0] = (IVP_FLOAT)a;
        k[1] = (IVP_FLOAT)b;
        k[2] = (IVP_FLOAT)c;
    }
    else
    {
        IVP_DOUBLE a = v1->k[0] + v2->k[0];
        IVP_DOUBLE b = v1->k[1] + v2->k[1];
        IVP_DOUBLE c = v1->k[2] + v2->k[2];
        k[0] = (IVP_FLOAT)a;
        k[1] = (IVP_FLOAT)b;
        k[2] = (IVP_FLOAT)c;
    }
}

inline void IVP_U_Float_Point::subtract(const IVP_U_Float_Point *v1, const IVP_U_Float_Point *v2)
{
    IVP_IF_PREFETCH_ENABLED(IVP_TRUE)
    {
        IVP_DOUBLE a, b, c;
        a = v1->k[0] - v2->k[0];
        b = v1->k[1] - v2->k[1];
        c = v1->k[2] - v2->k[2];

        k[0] = (IVP_FLOAT)a;
        k[1] = (IVP_FLOAT)b;
        k[2] = (IVP_FLOAT)c;
    }
    else
    {
        IVP_DOUBLE a, b, c;
        a = v1->k[0] - v2->k[0];
        b = v1->k[1] - v2->k[1];
        c = v1->k[2] - v2->k[2];

        k[0] = (IVP_FLOAT)a;
        k[1] = (IVP_FLOAT)b;
        k[2] = (IVP_FLOAT)c;
    }
}

inline IVP_DOUBLE IVP_U_Float_Point::quad_length() const
{
    IVP_IF_PREFETCH_ENABLED(IVP_TRUE)
    {
        return (k[0] * k[0] + k[1] * k[1] + k[2] * k[2]);
    }
    else
    {
        return (k[0] * k[0] + k[1] * k[1] + k[2] * k[2]);
    }
}

inline IVP_DOUBLE IVP_U_Float_Point::quad_distance_to(const IVP_U_Float_Point *p) const
{
    IVP_IF_PREFETCH_ENABLED(IVP_TRUE)
    {
        IVP_DOUBLE a = k[0] - p->k[0];
        IVP_DOUBLE b = k[1] - p->k[1];
        IVP_DOUBLE c = k[2] - p->k[2];
        a *= a;
        b *= b;
        c *= c;
        return a + b + c;
    }
    else
    {
        IVP_DOUBLE a = k[0] - p->k[0];
        IVP_DOUBLE b = k[1] - p->k[1];
        IVP_DOUBLE c = k[2] - p->k[2];
        a *= a;
        b *= b;
        c *= c;
        return a + b + c;
    }
}

inline void IVP_U_Float_Point::set_to_zero()
{
    IVP_IF_PREFETCH_ENABLED(IVP_TRUE)
    {
        k[0] = k[1] = k[2] = 0.0f;
    }
    else
    {
        k[0] = k[1] = k[2] = 0.0f;
    }
}

inline void IVP_U_Float_Point::set(const IVP_U_Float_Point *p_source)
{
    IVP_IF_PREFETCH_ENABLED(IVP_TRUE)
    {
        IVP_DOUBLE a = p_source->k[0];
        IVP_DOUBLE b = p_source->k[1];
        IVP_DOUBLE c = p_source->k[2];
        k[0] = (IVP_FLOAT)a;
        k[1] = (IVP_FLOAT)b;
        k[2] = (IVP_FLOAT)c;
    }
    else
    {
        IVP_DOUBLE a = p_source->k[0];
        IVP_DOUBLE b = p_source->k[1];
        IVP_DOUBLE c = p_source->k[2];
        k[0] = (IVP_FLOAT)a;
        k[1] = (IVP_FLOAT)b;
        k[2] = (IVP_FLOAT)c;
    }
}

inline void IVP_U_Float_Point::add_multiple(const IVP_U_Float_Point *v1, const IVP_U_Float_Point *v2, IVP_DOUBLE factor2)
{
#if IVP_ENABLE_X87_EMULATION
    // Retail keeps this out of line (RVA 0x10290): each v2*f + v1 in ST, x and
    // y stored straight as floats, z spilled as a double first.
    const IVP_X87_Vector<float> result = ivp_x87_evaluate_lanes<IVP_X87_Vector<float> >("float point plus multiple", IVP_X87_LANES_CALL(ivp_x87_multiple_lanes(v2->k, factor2, 0.0, v1->k, out.k)), [&](auto &fp, IVP_X87_Vector<float> &out) {
        const auto f = fp.load(factor2);
        out.k[0] = fp.store_float(fp.add(fp.multiply(fp.load(v2->k[0]), f), fp.load(v1->k[0])));
        out.k[1] = fp.store_float(fp.add(fp.multiply(fp.load(v2->k[1]), f), fp.load(v1->k[1])));
        out.k[2] = fp.store_float(fp.round_double(fp.add(fp.multiply(fp.load(v2->k[2]), f), fp.load(v1->k[2]))));
    });
    k[0] = result.k[0];
    k[1] = result.k[1];
    k[2] = result.k[2];
#else
    // vector addition
    IVP_IF_PREFETCH_ENABLED(IVP_TRUE)
    {
        IVP_DOUBLE a, b, c;

        a = v2->k[0] * factor2;
        b = v2->k[1] * factor2;
        a += v1->k[0];
        c = v2->k[2] * factor2;
        b += v1->k[1];
        c += v1->k[2];
        k[0] = a;
        k[1] = b;
        k[2] = c;
    }
    else
    {
        IVP_DOUBLE a, b, c;

        a = v2->k[0] * factor2;
        b = v2->k[1] * factor2;
        a += v1->k[0];
        c = v2->k[2] * factor2;
        b += v1->k[1];
        c += v1->k[2];
        k[0] = a;
        k[1] = b;
        k[2] = c;
    }
#endif
}

inline IVP_DOUBLE IVP_U_Float_Point::dot_product(const IVP_U_Float_Point *v2) const
{
    IVP_IF_PREFETCH_ENABLED(IVP_TRUE)
    {
        return IVP_DOUBLE(k[2]) * v2->k[2] + IVP_DOUBLE(k[1]) * v2->k[1] + IVP_DOUBLE(k[0]) * v2->k[0];
    }
    else
    {
        return IVP_DOUBLE(k[2]) * v2->k[2] + IVP_DOUBLE(k[1]) * v2->k[1] + IVP_DOUBLE(k[0]) * v2->k[0];
    }
}

inline void IVP_U_Float_Point::set_multiple(const IVP_U_Float_Point *v, IVP_DOUBLE f)
{
    IVP_IF_PREFETCH_ENABLED(IVP_TRUE)
    {
        IVP_DOUBLE a = v->k[0] * f;
        IVP_DOUBLE b = v->k[1] * f;
        IVP_DOUBLE c = v->k[2] * f;
        k[0] = (IVP_FLOAT)a;
        k[1] = (IVP_FLOAT)b;
        k[2] = (IVP_FLOAT)c;
    }
    else
    {
        IVP_DOUBLE a = v->k[0] * f;
        IVP_DOUBLE b = v->k[1] * f;
        IVP_DOUBLE c = v->k[2] * f;
        k[0] = (IVP_FLOAT)a;
        k[1] = (IVP_FLOAT)b;
        k[2] = (IVP_FLOAT)c;
    }
}

inline void IVP_U_Float_Point::inline_subtract_and_mult(const IVP_U_Float_Point *v1, const IVP_U_Float_Point *v2, IVP_DOUBLE factor)
{
    // vector addition
    IVP_IF_PREFETCH_ENABLED(IVP_TRUE)
    {
        IVP_DOUBLE a, b, c;
        a = (v1->k[0] - v2->k[0]);
        b = (v1->k[1] - v2->k[1]);
        a *= factor;
        c = (v1->k[2] - v2->k[2]);
        b *= factor;
        c *= factor;
        k[0] = a;
        k[1] = b;
        k[2] = c;
    }
    else
    {
        IVP_DOUBLE a, b, c;
        a = (v1->k[0] - v2->k[0]);
        b = (v1->k[1] - v2->k[1]);
        a *= factor;
        c = (v1->k[2] - v2->k[2]);
        b *= factor;
        c *= factor;
        k[0] = a;
        k[1] = b;
        k[2] = c;
    }
}

//////////////////////////////////////////////////////////////////////

inline IVP_DOUBLE IVP_U_Hesse::get_dist(const IVP_U_Float_Point *p) const
{
    IVP_IF_PREFETCH_ENABLED(IVP_TRUE)
    {
        return this->dot_product(p) + hesse_val;
    }
    else
    {
        return this->dot_product(p) + hesse_val;
    }
}

inline IVP_DOUBLE IVP_U_Float_Hesse::get_dist(const IVP_U_Float_Point *p) const
{
    IVP_IF_PREFETCH_ENABLED(IVP_TRUE)
    {
        return this->dot_product(p) + hesse_val;
    }
    else
    {
        return this->dot_product(p) + hesse_val;
    }
}

void IVP_U_Matrix3::inline_vimult3(const IVP_U_Float_Point *p_in, IVP_U_Float_Point *p_out) const
{
    IVP_IF_PREFETCH_ENABLED(IVP_TRUE)
    {
        IVP_DOUBLE a = get_elem(0, 0) * p_in->k[0] + get_elem(1, 0) * p_in->k[1] + get_elem(2, 0) * p_in->k[2];
        IVP_DOUBLE b = get_elem(0, 1) * p_in->k[0] + get_elem(1, 1) * p_in->k[1] + get_elem(2, 1) * p_in->k[2];
        IVP_DOUBLE c = get_elem(0, 2) * p_in->k[0] + get_elem(1, 2) * p_in->k[1] + get_elem(2, 2) * p_in->k[2];
        p_out->k[0] = (IVP_FLOAT)a;
        p_out->k[1] = (IVP_FLOAT)b;
        p_out->k[2] = (IVP_FLOAT)c;
    }
    else
    {
        IVP_DOUBLE a = get_elem(0, 0) * p_in->k[0] + get_elem(1, 0) * p_in->k[1] + get_elem(2, 0) * p_in->k[2];
        IVP_DOUBLE b = get_elem(0, 1) * p_in->k[0] + get_elem(1, 1) * p_in->k[1] + get_elem(2, 1) * p_in->k[2];
        IVP_DOUBLE c = get_elem(0, 2) * p_in->k[0] + get_elem(1, 2) * p_in->k[1] + get_elem(2, 2) * p_in->k[2];
        p_out->k[0] = (IVP_FLOAT)a;
        p_out->k[1] = (IVP_FLOAT)b;
        p_out->k[2] = (IVP_FLOAT)c;
    }
}

inline void IVP_U_Matrix::inline_vimult4(const IVP_U_Float_Point *p_in, IVP_U_Float_Point *p_out) const
{
    IVP_IF_PREFETCH_ENABLED(IVP_TRUE)
    {
        IVP_DOUBLE a = p_in->k[0] - vv.k[0];
        IVP_DOUBLE b = p_in->k[1] - vv.k[1];
        IVP_DOUBLE c = p_in->k[2] - vv.k[2];

        p_out->k[0] = get_elem(0, 0) * a + get_elem(1, 0) * b + get_elem(2, 0) * c;
        p_out->k[1] = get_elem(0, 1) * a + get_elem(1, 1) * b + get_elem(2, 1) * c;
        p_out->k[2] = get_elem(0, 2) * a + get_elem(1, 2) * b + get_elem(2, 2) * c;
    }
    else
    {
        IVP_DOUBLE a = p_in->k[0] - vv.k[0];
        IVP_DOUBLE b = p_in->k[1] - vv.k[1];
        IVP_DOUBLE c = p_in->k[2] - vv.k[2];

        p_out->k[0] = get_elem(0, 0) * a + get_elem(1, 0) * b + get_elem(2, 0) * c;
        p_out->k[1] = get_elem(0, 1) * a + get_elem(1, 1) * b + get_elem(2, 1) * c;
        p_out->k[2] = get_elem(0, 2) * a + get_elem(1, 2) * b + get_elem(2, 2) * c;
    }
}

void IVP_U_Matrix3::inline_vmult3(const IVP_U_Float_Point *p_in, IVP_U_Float_Point *p_out) const
{
    IVP_IF_PREFETCH_ENABLED(IVP_TRUE)
    {
        IVP_DOUBLE a = get_elem(0, 0) * p_in->k[0] + get_elem(0, 1) * p_in->k[1] + get_elem(0, 2) * p_in->k[2];
        IVP_DOUBLE b = get_elem(1, 0) * p_in->k[0] + get_elem(1, 1) * p_in->k[1] + get_elem(1, 2) * p_in->k[2];
        IVP_DOUBLE c = get_elem(2, 0) * p_in->k[0] + get_elem(2, 1) * p_in->k[1] + get_elem(2, 2) * p_in->k[2];
        p_out->k[0] = (IVP_FLOAT)a;
        p_out->k[1] = (IVP_FLOAT)b;
        p_out->k[2] = (IVP_FLOAT)c;
    }
    else
    {
        IVP_DOUBLE a = get_elem(0, 0) * p_in->k[0] + get_elem(0, 1) * p_in->k[1] + get_elem(0, 2) * p_in->k[2];
        IVP_DOUBLE b = get_elem(1, 0) * p_in->k[0] + get_elem(1, 1) * p_in->k[1] + get_elem(1, 2) * p_in->k[2];
        IVP_DOUBLE c = get_elem(2, 0) * p_in->k[0] + get_elem(2, 1) * p_in->k[1] + get_elem(2, 2) * p_in->k[2];
        p_out->k[0] = (IVP_FLOAT)a;
        p_out->k[1] = (IVP_FLOAT)b;
        p_out->k[2] = (IVP_FLOAT)c;
    }
}

inline void IVP_U_Matrix::inline_vmult4(const IVP_U_Float_Point *p_in, IVP_U_Float_Point *p_out) const
{
    IVP_IF_PREFETCH_ENABLED(IVP_TRUE)
    {
        IVP_DOUBLE h = p_in->k[0];
        IVP_DOUBLE a = h * get_elem(0, 0);
        IVP_DOUBLE b = h * get_elem(1, 0);
        IVP_DOUBLE c = h * get_elem(2, 0);
        IVP_DOUBLE x, y;
        h = p_in->k[1];
        x = h * get_elem(0, 1);
        y = h * get_elem(1, 1);
        a += x;
        x = h * get_elem(2, 1);
        b += y, c += x;
        h = p_in->k[2];
        x = h * get_elem(0, 2);
        y = h * get_elem(1, 2);
        a += x;
        x = h * get_elem(2, 2);
        b += y, c += x;
        a += vv.k[0];
        b += vv.k[1];
        c += vv.k[2];
        p_out->k[0] = (IVP_FLOAT)a;
        p_out->k[1] = (IVP_FLOAT)b;
        p_out->k[2] = (IVP_FLOAT)c;
    }
    else
    {
        IVP_DOUBLE h = p_in->k[0];
        IVP_DOUBLE a = h * get_elem(0, 0);
        IVP_DOUBLE b = h * get_elem(1, 0);
        IVP_DOUBLE c = h * get_elem(2, 0);
        IVP_DOUBLE x, y;
        h = p_in->k[1];
        x = h * get_elem(0, 1);
        y = h * get_elem(1, 1);
        a += x;
        x = h * get_elem(2, 1);
        b += y, c += x;
        h = p_in->k[2];
        x = h * get_elem(0, 2);
        y = h * get_elem(1, 2);
        a += x;
        x = h * get_elem(2, 2);
        b += y, c += x;
        a += vv.k[0];
        b += vv.k[1];
        c += vv.k[2];
        p_out->k[0] = (IVP_FLOAT)a;
        p_out->k[1] = (IVP_FLOAT)b;
        p_out->k[2] = (IVP_FLOAT)c;
    }
}

void IVP_U_Float_Point::inline_calc_cross_product(const IVP_U_Float_Point *v1, const IVP_U_Float_Point *v2)
{
#if IVP_ENABLE_X87_EMULATION
    // On the x87 the float products are exact; each component is rounded
    // once, at its float store. An SSE2 build rounds each product to a float.
    const IVP_X87_Vector<float> result = ivp_x87_evaluate_quick<IVP_X87_Vector<float> >("float cross product", [&](auto &fp, IVP_X87_Vector<float> &out) {
        const auto a0 = fp.load(v1->k[0]), a1 = fp.load(v1->k[1]), a2 = fp.load(v1->k[2]);
        const auto b0 = fp.load(v2->k[0]), b1 = fp.load(v2->k[1]), b2 = fp.load(v2->k[2]);
        out.k[0] = fp.store_float(fp.subtract(fp.multiply(a1, b2), fp.multiply(b1, a2)));
        out.k[1] = fp.store_float(fp.subtract(fp.multiply(a2, b0), fp.multiply(b2, a0)));
        out.k[2] = fp.store_float(fp.subtract(fp.multiply(a0, b1), fp.multiply(b0, a1)));
    });
    k[0] = result.k[0];
    k[1] = result.k[1];
    k[2] = result.k[2];
#else
    IVP_IF_PREFETCH_ENABLED(IVP_TRUE)
    {
        IVP_DOUBLE a = v1->k[1] * v2->k[2];
        IVP_DOUBLE a2 = v2->k[1] * v1->k[2];
        IVP_DOUBLE b = v1->k[2] * v2->k[0];
        IVP_DOUBLE b2 = v2->k[2] * v1->k[0];
        a -= a2;
        IVP_DOUBLE c = v1->k[0] * v2->k[1];
        IVP_DOUBLE c2 = v2->k[0] * v1->k[1];
        b -= b2;
        k[0] = (IVP_FLOAT)a;
        k[1] = (IVP_FLOAT)b;
        c -= c2;
        k[2] = (IVP_FLOAT)c;
    }
    else
    {
        IVP_DOUBLE a = v1->k[1] * v2->k[2];
        IVP_DOUBLE a2 = v2->k[1] * v1->k[2];
        IVP_DOUBLE b = v1->k[2] * v2->k[0];
        IVP_DOUBLE b2 = v2->k[2] * v1->k[0];
        a -= a2;
        IVP_DOUBLE c = v1->k[0] * v2->k[1];
        IVP_DOUBLE c2 = v2->k[0] * v1->k[1];
        b -= b2;
        k[0] = (IVP_FLOAT)a;
        k[1] = (IVP_FLOAT)b;
        c -= c2;
        k[2] = (IVP_FLOAT)c;
    }
#endif
}

void IVP_U_Float_Point::inline_calc_cross_product_and_normize(const IVP_U_Float_Point *v1, const IVP_U_Float_Point *v2)
{
    IVP_IF_PREFETCH_ENABLED(IVP_TRUE)
    {
        IVP_DOUBLE a = v1->k[1] * v2->k[2];
        IVP_DOUBLE a2 = v2->k[1] * v1->k[2];
        IVP_DOUBLE b = v1->k[2] * v2->k[0];
        IVP_DOUBLE b2 = v2->k[2] * v1->k[0];
        a -= a2;
        IVP_DOUBLE c = v1->k[0] * v2->k[1];
        IVP_DOUBLE c2 = v2->k[0] * v1->k[1];
        b -= b2;
        k[0] = (IVP_FLOAT)a;
        k[1] = (IVP_FLOAT)b;
        c -= c2;
        k[2] = (IVP_FLOAT)c;
        this->normize();
    }
    else
    {
        IVP_DOUBLE a = v1->k[1] * v2->k[2];
        IVP_DOUBLE a2 = v2->k[1] * v1->k[2];
        IVP_DOUBLE b = v1->k[2] * v2->k[0];
        IVP_DOUBLE b2 = v2->k[2] * v1->k[0];
        a -= a2;
        IVP_DOUBLE c = v1->k[0] * v2->k[1];
        IVP_DOUBLE c2 = v2->k[0] * v1->k[1];
        b -= b2;
        k[0] = (IVP_FLOAT)a;
        k[1] = (IVP_FLOAT)b;
        c -= c2;
        k[2] = (IVP_FLOAT)c;
        this->normize();
    }
}

void IVP_U_Float_Point::inline_set_vert_to_area_defined_by_three_points(const IVP_U_Float_Point *tp0, const IVP_U_Float_Point *tp1, const IVP_U_Float_Point *tp2)
{
    IVP_IF_PREFETCH_ENABLED(IVP_TRUE)
    {
        IVP_DOUBLE a0, a1, a2, b0, b1, b2;
        // calculate (not-normized) normal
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
    }
    else
    {
        IVP_DOUBLE a0, a1, a2, b0, b1, b2;
        // calculate (not-normized) normal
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
    }
}

inline void IVP_U_Quat::init()
{
    IVP_IF_PREFETCH_ENABLED(IVP_TRUE)
    {
        x = y = z = w = 0.0f;
    }
    else
    {
        x = y = z = w = 0.0f;
    }
}

inline IVP_DOUBLE IVP_U_Quat::acos_quat(const IVP_U_Quat *q) const
{
    // acosinus between two quats
    return x * q->x + y * q->y + z * q->z + w * q->w;
}

inline void IVP_U_Quat::inline_set_mult_quat(const IVP_U_Quat *q1, const IVP_U_Quat *q2)
{
#if IVP_ENABLE_X87_EMULATION
    set_mult_quat(q1, q2);
#else
    // Preserve the accumulation order and alias safety of RVA 0x1E7C0.
    const IVP_DOUBLE yy=q1->w*q2->y+q2->w*q1->y+q1->z*q2->x-q2->z*q1->x;
    const IVP_DOUBLE ww=q1->w*q2->w-q1->x*q2->x-q1->y*q2->y-q1->z*q2->z;
    const IVP_DOUBLE xx=q1->x*q2->w+q2->z*q1->y+q1->w*q2->x-q1->z*q2->y;
    const IVP_DOUBLE zz=q1->w*q2->z+q1->x*q2->y+q1->z*q2->w-q2->x*q1->y;
    x=xx; y=yy; z=zz; w=ww;
#endif
}

inline void IVP_U_Quat::inline_set_mult_quat(const IVP_U_Quat *q1, const IVP_U_Float_Quat *q2)
{
    // Fix UB on cast IVP_U_Float_Quat -> IVP_U_Quat
    IVP_U_Quat q3;
    q3.x = q2->x;
    q3.y = q2->y;
    q3.z = q2->z;
    q3.w = q2->w;
    this->inline_set_mult_quat(q1, &q3);
}

void IVP_U_Quat::normize_correct_step(int steps)
{
    IVP_IF_PREFETCH_ENABLED(IVP_TRUE)
    {
        IVP_U_Quat *quat = this;
        IVP_DOUBLE square = quat->x * quat->x + quat->y * quat->y + quat->z * quat->z + quat->w * quat->w;
        square *= 0.5f;
        IVP_DOUBLE factor = 1.5f - square;
        if (steps > 1)
            factor += 0.5f - (factor * factor * square);
        if (steps > 2)
            factor += 0.5f - (factor * factor * square);
        if (steps > 3)
            factor += 0.5f - (factor * factor * square);
        if (steps > 4)
            factor += 0.5f - (factor * factor * square);
        if (steps > 5)
            factor += 0.5f - (factor * factor * square);
        quat->x *= factor;
        quat->y *= factor;
        quat->z *= factor;
        quat->w *= factor;
    }
    else
    {
        IVP_U_Quat *quat = this;
        IVP_DOUBLE square = quat->x * quat->x + quat->y * quat->y + quat->z * quat->z + quat->w * quat->w;
        square *= 0.5f;
        IVP_DOUBLE factor = 1.5f - square;
        if (steps > 1)
            factor += 0.5f - (factor * factor * square);
        if (steps > 2)
            factor += 0.5f - (factor * factor * square);
        if (steps > 3)
            factor += 0.5f - (factor * factor * square);
        if (steps > 4)
            factor += 0.5f - (factor * factor * square);
        if (steps > 5)
            factor += 0.5f - (factor * factor * square);
        quat->x *= factor;
        quat->y *= factor;
        quat->z *= factor;
        quat->w *= factor;
    }
}

void IVP_U_Float_Quat::set(const IVP_U_Quat *source)
{
    x = (IVP_FLOAT)source->x;
    y = (IVP_FLOAT)source->y;
    z = (IVP_FLOAT)source->z;
    w = (IVP_FLOAT)source->w;
}

#endif // IVP_PIII
#endif

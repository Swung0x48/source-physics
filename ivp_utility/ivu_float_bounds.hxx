#ifndef IVP_U_FLOAT_BOUNDS_INCLUDED
#define IVP_U_FLOAT_BOUNDS_INCLUDED

// Short expressions ending in binary32. A binary64 approximation and a
// radius suffice. Reserve two binary64 units per operation for rounding
// here and in the model. A double spill widens the radius, never commits
// the approximation. A float spill requires a unique binary32 result.
class IVP_Float_Bounds
{
    bool valid;

public:
    struct Value
    {
        double center;
        double radius;

        static Value rounded(double v, double error)
        {
            // Inflate propagated error before accumulating new rounding.
            const Value result = {v, error * (1.0 + 1e-12) + fabs(v) * (1.0 / 4503599627370496.0)};
            return result;
        }
        Value operator+(Value b) const { return rounded(center + b.center, radius + b.radius); }
        Value operator-(Value b) const { return rounded(center - b.center, radius + b.radius); }
        Value operator*(Value b) const
        {
            const double product = center * b.center;
            const double error = (fabs(center) + radius) * b.radius + fabs(b.center) * radius;
            // Never certify an underflowed product as an exact zero.
            if (fabs(product) < 1e-280 && (center != 0 || radius != 0) && (b.center != 0 || b.radius != 0))
                return rounded(product, error + 1e-280);
            return rounded(product, error);
        }
    };

    typedef Value Vector[3];
    IVP_Float_Bounds() : valid(true) {}
    bool decided() const { return valid; }
    // A caller with a linear approximation can decline its entire
    // expression if the model might take a nonlinear branch.
    bool below(Value x, double limit)
    {
        const bool clear = x.center + x.radius < limit;
        valid &= clear;
        return clear;
    }
    bool greater(Value a, Value b)
    {
        const Value d = a - b;
        if (d.center > d.radius) return true;
        if (!(d.center <= -d.radius)) valid = false;
        return false;
    }

    int truncate_int(Value x)
    {
        // Only short positive event steps are eligible. Check the range
        // before conversion and require both endpoints in the same slot.
        // Account for rounding the endpoints themselves. In particular
        // the lower endpoint can round up to an exact integer.
        const double reach = x.radius == 0 ? 0 : x.radius + fabs(x.center) / 4503599627370496.0;
        const double low = x.center - reach, high = x.center + reach;
        if (!(low >= 0 && high < 2147483647.0) || int(low) != int(high))
        {
            valid = false;
            return 0;
        }
        return int(low);
    }

    Value operator()(double x)
    {
        valid &= fabs(x) <= 1e40 && (x == 0 || fabs(x) >= 1e-60);
        const Value result = {x, 0};
        return result;
    }
    Value operator()(Value x) const { return x; }

    Value dot_product(const IVP_U_Float_Point *a, const IVP_U_Float_Point *b)
    {
        // Binary32 products are exact in both formats. Two additions
        // contribute at most four binary64 units in the two evaluations.
        const double z = double(a->k[2]) * b->k[2];
        const double y = double(a->k[1]) * b->k[1];
        const double x = double(a->k[0]) * b->k[0];
        const double size = fabs(z) + fabs(y) + fabs(x);
        valid &= size < 1e80;
        const Value result = {(z + y) + x, size / 1125899906842624.0};
        return result;
    }
    Value store_extended(Value x) const { return x; }
    void cross(const float *a, const float *b, Vector &out)
    {
        for (int i = 0; i < 3; ++i)
        {
            const int j = (i + 1) % 3, k = (i + 2) % 3;
            out[i] = (*this)(a[j]) * (*this)(b[k]) - (*this)(a[k]) * (*this)(b[j]);
        }
    }
    float store_float(Value x)
    {
        float result = 0;
        valid &= x87_cert_to_float(x.center, x.radius, &result);
        return result;
    }
    float return_float(Value x) { return store_float(x); }
    Value spill_float(Value x) { return (*this)(store_float(x)); }

    Value square_root(Value x)
    {
        if (x.center == 0 && x.radius == 0) return x;
        // |sqrt(a) - sqrt(b)| <= |a - b| / sqrt(a) for a > 0, b >= 0.
        if (!(x.center > x.radius && x.center > 1e-150))
        {
            valid = false;
            return (*this)(0.0);
        }
        const double root = sqrt(x.center);
        return Value::rounded(root, x.radius / root);
    }
    Value spill_double(Value x) const { return Value::rounded(x.center, x.radius); }

    template <int X, int Y, int Z, class A, class B>
    Value dot(const A *a, const B *b)
    {
        return ivp_dot3((*this)(a[X]), (*this)(a[Y]), (*this)(a[Z]),
                        (*this)(b[X]), (*this)(b[Y]), (*this)(b[Z]));
    }

    template <bool Inverse, int X, int Y, int Z, class T>
    Value project(const IVP_U_Matrix3 *matrix, const T *v, int axis)
    {
        return ivp_dot3((*this)(matrix->get_elem(Inverse ? X : axis, Inverse ? axis : X)),
                        (*this)(matrix->get_elem(Inverse ? Y : axis, Inverse ? axis : Y)),
                        (*this)(matrix->get_elem(Inverse ? Z : axis, Inverse ? axis : Z)),
                        (*this)(v[X]), (*this)(v[Y]), (*this)(v[Z]));
    }
};

#endif

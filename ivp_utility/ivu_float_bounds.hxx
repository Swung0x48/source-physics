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

        static IVP_CERT_INLINE Value rounded(double v, double error)
        {
            // Inflate propagated error before accumulating new rounding.
            const Value result = {v, error * (1.0 + 1e-12) + fabs(v) * (1.0 / 4503599627370496.0)};
            return result;
        }
        IVP_CERT_INLINE Value operator+(Value b) const { return rounded(center + b.center, radius + b.radius); }
        IVP_CERT_INLINE Value operator-(Value b) const { return rounded(center - b.center, radius + b.radius); }
        IVP_CERT_INLINE Value operator*(Value b) const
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

    IVP_CERT_INLINE Value operator()(double x)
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
    IVP_CERT_INLINE float store_float(Value x)
    {
        // The expression entered through ivp_x87_can_certify. No
        // environment changes between its stores. As in libx87,
        // cover both endpoint roundings and use monotonicity. An
        // exact input on a midpoint must keep the tie and its sign.
        const double a = fabs(x.center);
        const double reach = x.radius == 0 ? 0 : x.radius + 2.0 * X87_CERT_U53_GUARD * a;
        const float result = float(x.center);
        const bool range = (a >= X87_CERT_F32_MIN && a <= X87_CERT_F32_MAX)
                        || (a == 0 && x.radius == 0);
        valid &= range && x.radius >= 0 && float(x.center - reach) == result && float(x.center + reach) == result;
        return result;
    }
    float return_float(Value x) { return store_float(x); }
    IVP_CERT_INLINE Value spill_float(Value x) { return (*this)(store_float(x)); }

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

private:
    // The operands of a stored coordinate product have zero input
    // radius. With the load checks above, a nonzero product is normal
    // in both formats. Charge just its rounding, using the same product.
    IVP_CERT_INLINE Value term(double x, double y)
    {
        const double product = (*this)(x).center * (*this)(y).center;
        return Value::rounded(product, 0);
    }
    IVP_CERT_INLINE Value term(Value x, double y) { return x * (*this)(y); }
    IVP_CERT_INLINE Value term(double x, Value y) { return (*this)(x) * y; }
    IVP_CERT_INLINE Value term(Value x, Value y) { return x * y; }

public:
    template <int X, int Y, int Z, class A, class B>
    IVP_CERT_INLINE Value dot(const A *a, const B *b)
    {
        return term(a[X], b[X]) + term(a[Y], b[Y]) + term(a[Z], b[Z]);
    }

    template <bool Inverse, int X, int Y, int Z, class T>
    IVP_CERT_INLINE Value project(const IVP_U_Matrix3 *matrix, const T *v, int axis)
    {
        return term(matrix->get_elem(Inverse ? X : axis, Inverse ? axis : X), v[X])
             + term(matrix->get_elem(Inverse ? Y : axis, Inverse ? axis : Y), v[Y])
             + term(matrix->get_elem(Inverse ? Z : axis, Inverse ? axis : Z), v[Z]);
    }
};

#endif

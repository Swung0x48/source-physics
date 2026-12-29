#ifndef IVP_U_EVALUATION_INCLUDED
#define IVP_U_EVALUATION_INCLUDED

#include <ivu_float.hxx>

// For expressions evaluated at IVP_DOUBLE precision or wider. Stored
// components keep their existing types. Native values use built-in operators.
class IVP_Native_Evaluation
{
public:
    typedef IVP_DOUBLE Value;
    typedef IVP_DOUBLE Vector[3];
    Value operator()(IVP_DOUBLE x) const { return x; }
    Value absolute(Value x) const { return IVP_Inline_Math::fabsd(x); }
    Value square_root(Value x) const { return IVP_Inline_Math::sqrtd(x); }
    Value isqrt(Value square, int steps) const { return IVP_Fast_Math::isqrt(square, steps); }
    Value cosine(Value x) const { return IVP_Inline_Math::cosd(x); }
    Value exponential(Value x) const { return IVP_Inline_Math::ivp_expf(x); }
    Value logarithm(Value x) const { return log(x); }
    Value arctangent(Value y, Value x) const { return IVP_Inline_Math::atan2d(y, x); }
    int truncate_int(Value x) const { return (int)x; }
    template <class T> Value quad_length(const T *p) const { return p->quad_length(); }
    template <class T> Value real_length(const T *p) const { return p->real_length(); }
    template <class A, class B> Value dot_product(const A *a, const B *b) const { return a->dot_product(b); }
    template <int X, int Y, int Z, class A, class B> Value dot(const A *a, const B *b) const
    {
        return ivp_dot3(Value(a[X]), Value(a[Y]), Value(a[Z]), Value(b[X]), Value(b[Y]), Value(b[Z]));
    }
    template <int X, int Y, int Z, class T> Value square(const T *v) const
    {
        return ivp_square3(Value(v[X]), Value(v[Y]), Value(v[Z]));
    }
    template <bool Inverse, int X, int Y, int Z, class T>
    Value project(const IVP_U_Matrix3 *m, const T *v, int axis) const
    {
        return ivp_dot3(Value(m->get_elem(Inverse ? X : axis, Inverse ? axis : X)),
                        Value(m->get_elem(Inverse ? Y : axis, Inverse ? axis : Y)),
                        Value(m->get_elem(Inverse ? Z : axis, Inverse ? axis : Z)),
                        Value(v[X]), Value(v[Y]), Value(v[Z]));
    }
    void cross(const IVP_FLOAT *a, const IVP_FLOAT *b, Vector &v) const
    {
        v[0] = ivp_cross_component(Value(a[1]), Value(a[2]), Value(b[1]), Value(b[2]));
        v[1] = ivp_cross_component(Value(a[2]), Value(a[0]), Value(b[2]), Value(b[0]));
        v[2] = ivp_cross_component(Value(a[0]), Value(a[1]), Value(b[0]), Value(b[1]));
    }
    Value store_extended(Value x) const { return x; }
    Value spill_float(Value x) const { return store_float(x); }
    Value spill_double(Value x) const { return x; }
    IVP_FLOAT store_float(Value x) const { return (IVP_FLOAT)x; }
    IVP_FLOAT return_float(Value x) const { return (IVP_FLOAT)x; }
    IVP_DOUBLE store_double(Value x) const { return x; }
    IVP_DOUBLE return_double(Value x) const { return x; }
};

#if IVP_ENABLE_X87_EMULATION
// A legacy extended entry point already has a caller-owned environment.
// Binding Storage by reference keeps its precision, rounding and exception flags.
template <class Storage>
class IVP_X87_Evaluation
{
    Storage fp;

public:
    typedef IVP_X87_Value Value;
    // Arrays retain register precision without a context pointer per component.
    typedef IVP_U_Float80 Vector[3];

    IVP_X87_Evaluation() : fp(IVP_X87_Control::current()) {}
    explicit IVP_X87_Evaluation(IVP_X87_Arithmetic &context) : fp(context) {}
    IVP_X87_Arithmetic &context() { return fp; }
    template <class T> Value operator()(T x) { return Value(fp, x); }
    Value product(double a, double b) { return (*this)(a) * (*this)(b); }
    Value twice(const Value &x) { return Value(fp, fp.twice(x.value)); }
    Value sine(const Value &x) { return Value(fp, fp.sine(x.value)); }
    Value absolute(const Value &x) { return Value(fp, fp.absolute(x.value)); }
    Value square_root(const Value &x) { return Value(fp, fp.square_root(x.value)); }
    Value isqrt(const Value &square, int steps) { return Value(fp, IVP_Fast_Math::isqrt_extended(fp, square.value, steps)); }
    Value cosine(const Value &x) { return Value(fp, fp.cosine(x.value)); }
    Value exponential(const Value &x) { return Value(fp, fp.exponential(x.value)); }
    Value logarithm(const Value &x) { return Value(fp, fp.log2_multiply(x.value, fp.natural_logarithm_of_two())); }
    Value arctangent(const Value &y, const Value &x) { return Value(fp, fp.arctangent(y.value, x.value)); }
    int truncate_int(const Value &x)
    {
        return (int)fp.store_double(fp.round_integer(x.value, IVP_X87_Arithmetic::ROUND_TO_ZERO));
    }
    template <class T> Value quad_length(const T *p) { return Value(fp, p->quad_length_extended(fp)); }
    template <class T> Value real_length(const T *p) { return Value(fp, p->real_length_extended(fp)); }
    template <class A, class B> Value dot_product(const A *a, const B *b)
    {
        return Value(fp, a->dot_product_extended(fp, b));
    }
    template <int X, int Y, int Z, class A, class B> Value dot(const A *a, const B *b)
    {
        return Value(fp, ivp_point_dot<X, Y, Z>(fp, a, b));
    }
    template <int X, int Y, int Z, class T> Value square(const T *v)
    {
        return Value(fp, ivp_point_square<X, Y, Z>(fp, v));
    }
    template <bool Inverse, int X, int Y, int Z, class T>
    Value project(const IVP_U_Matrix3 *m, const T *v, int axis)
    {
        return Value(fp, ivp_matrix_projection<Inverse, X, Y, Z>(fp, m, v, axis));
    }
    void cross(const IVP_FLOAT *a, const IVP_FLOAT *b, Vector &v) { ivp_point_cross(fp, a, b, v); }
    IVP_U_Float80 store_extended(const Value &x) { return x.value; }
    Value spill_float(const Value &x) { return (*this)(store_float(x)); }
    Value spill_double(const Value &x) { return (*this)(store_double(x)); }
    IVP_FLOAT store_float(const Value &x) { return fp.store_float(x.value); }
    IVP_FLOAT return_float(const Value &x) { return fp.return_float(x.value); }
    IVP_DOUBLE store_double(const Value &x) { return fp.store_double(x.value); }
    IVP_DOUBLE return_double(const Value &x) { return fp.return_double(x.value); }
};
#if IVP_X87_CERTIFICATES
#include <ivu_x87_rounded.hxx>
// Same expression interface as IVP_Eval, with an interval in each register.
// Keep the arithmetic local so one ambiguous store rejects the whole result.
template <bool Fused, class Arithmetic = IVP_X87_Certified_As<Fused> >
class IVP_Stored_Eval
{
    typedef typename Arithmetic::Register Register;
    Arithmetic fp;

public:
    struct Value
    {
        Arithmetic *fp;
        Register value;

        Value(Arithmetic &arithmetic, Register input) : fp(&arithmetic), value(input) {}
        IVP_CERT_INLINE Value operator+(const Value &b) const { return Value(*fp, fp->add(value, b.value)); }
        Value operator-() const { return Value(*fp, fp->negate(value)); }
        bool operator<(const Value &b) const { return b > *this; }
        IVP_CERT_INLINE Value operator-(const Value &b) const { return Value(*fp, fp->subtract(value, b.value)); }
        IVP_CERT_INLINE Value operator*(const Value &b) const { return Value(*fp, fp->multiply(value, b.value)); }
        IVP_CERT_INLINE Value operator/(const Value &b) const { return Value(*fp, fp->divide(value, b.value)); }
        IVP_CERT_INLINE bool operator>(const Value &b) const { return fp->compare(value, b.value) == IVP_X87_Arithmetic::GREATER; }
        IVP_CERT_INLINE bool operator>=(const Value &b) const
        {
            const IVP_X87_Arithmetic::Relation order = fp->compare(value, b.value);
            return order == IVP_X87_Arithmetic::GREATER || order == IVP_X87_Arithmetic::EQUAL;
        }
    };

    typedef Register Vector[3];
    bool decided() const { return fp.decided(); }
    template <class T> IVP_CERT_INLINE Value operator()(T x) { return Value(fp, fp.pair(fp.load(x))); }
    IVP_CERT_INLINE Value product(double a, double b)
    {
        return Value(fp, fp.multiply(fp.load(a), fp.load(b)));
    }
    Value operator()(Register x) { return Value(fp, x); }
    Value dot_product(const IVP_U_Float_Point *a, const IVP_U_Float_Point *b)
    {
        const double z = fp.multiply(fp.load(a->k[2]), fp.load(b->k[2]));
        const double y = fp.multiply(fp.load(a->k[1]), fp.load(b->k[1]));
        const double x = fp.multiply(fp.load(a->k[0]), fp.load(b->k[0]));
        return Value(fp, fp.add(fp.add(z, y), x));
    }
    Register store_extended(const Value &x) { return x.value; }
    IVP_CERT_INLINE float store_float(const Value &x) { return fp.store_float(x.value); }
    IVP_CERT_INLINE double store_double(const Value &x) { return fp.store_double(x.value); }
    float return_float(const Value &x) { return store_float(x); }
    double return_double(const Value &x) { return store_double(x); }
    Value absolute(const Value &x) { return Value(fp, fp.absolute(x.value)); }
    Value twice(const Value &x) { return x + x; }
    IVP_CERT_INLINE Value square_root(const Value &x) { return Value(fp, fp.square_root(x.value)); }
    IVP_CERT_INLINE Value isqrt(const Value &x, int steps) { return Value(fp, fp.inverse_root(x.value, steps)); }
    Value exponential(const Value &x) { return Value(fp, fp.exponential(x.value)); }
    int truncate_int(const Value &x) { return fp.truncate_int(x.value); }
    IVP_CERT_INLINE Value sine(const Value &x) { return Value(fp, fp.sine(x.value)); }
    Value arctangent(const Value &y, const Value &x) { return Value(fp, fp.arctangent(y.value, x.value)); }
    Value spill_double(const Value &x) { return (*this)(store_double(x)); }
    Value spill_float(const Value &x) { return (*this)(store_float(x)); }
    void cross(const float *a, const float *b, Vector &out)
    {
        for (int i = 0; i < 3; ++i)
        {
            const int j = (i + 1) % 3, k = (i + 2) % 3;
            const double left = fp.multiply(fp.load(a[j]), fp.load(b[k]));
            const double right = fp.multiply(fp.load(a[k]), fp.load(b[j]));
            out[i] = fp.add(left, -right);
        }
    }

    // Preserve the original operand types until multiplication. Loaded
    // floats have exact products. Loaded doubles have no low part to
    // normalize. Only a retained register carries an incoming radius.
    float component(float x) { return fp.load(x); }
    double component(double x) { return fp.load(x); }
    const Register &component(const Register &x) { return x; }

    template <int X, int Y, int Z, class A, class B>
    IVP_CERT_INLINE Value dot(const A *a, const B *b)
    {
        return Value(fp, fp.add(fp.add(fp.multiply(component(a[X]), component(b[X])),
                                      fp.multiply(component(a[Y]), component(b[Y]))),
                               fp.multiply(component(a[Z]), component(b[Z]))));
    }

    template <int X, int Y, int Z, class T>
    IVP_CERT_INLINE Value square(const T *v)
    {
        return dot<X, Y, Z>(v, v);
    }

    template <bool Inverse, int X, int Y, int Z, class T>
    Value project(const IVP_U_Matrix3 *matrix, const T *v, int axis)
    {
        const double row[3] = {
            matrix->get_elem(Inverse ? 0 : axis, Inverse ? axis : 0),
            matrix->get_elem(Inverse ? 1 : axis, Inverse ? axis : 1),
            matrix->get_elem(Inverse ? 2 : axis, Inverse ? axis : 2)};
        return dot<X, Y, Z>(row, v);
    }
};
typedef IVP_Stored_Eval<false> IVP_Certified_Eval;
typedef IVP_Stored_Eval<false, IVP_Rounded> IVP_Rounded_Eval;
#endif

#if IVP_X87_CERTIFICATES
#include <ivu_float_bounds.hxx>
#endif

class IVP_Eval : public IVP_X87_Evaluation<IVP_X87_Arithmetic>
{
public:
    typedef IVP_X87_Evaluation<IVP_X87_Arithmetic &> Borrowed;
};
// These sites observe the inverse root after a double spill. The
// surrounding projection can require a rounded retry even when this
// independent store is easy to decide.
template <class Eval>
inline double ivp_stored_inverse_root(Eval &fp, const typename Eval::Value &square)
{
    return fp.store_double(fp.isqrt(square, 2));
}

#if IVP_X87_CERTIFICATES
inline double ivp_stored_inverse_root(IVP_Rounded_Eval &fp, const IVP_Rounded_Eval::Value &square)
{
    if (square.value.lo == 0)
    {
        IVP_X87_Certified trial;
        const double root = trial.store_double(trial.inverse_root(trial.load(square.value.hi), 2));
        if (trial.decided()) return root;
    }
    return fp.store_double(fp.isqrt(square, 2));
}
#endif

// Only fixed-size numeric results cross this boundary. Inputs can alias
// the destination. The expression must have no other side effects.
#if !IVP_X87_CERTIFICATES
class IVP_Certified_Eval;
class IVP_Rounded_Eval;
class IVP_Float_Bounds;
#else
// For near-canceling projections the coarse interval usually straddles
// a store. A site can request the rounded pass directly.
template <class Expression, class Number>
inline bool ivp_try_expression(IVP_Rounded_Eval &fp, const Expression &expression, Number *out)
{
    expression(fp, out);
    return fp.decided();
}

template <class Fast, class Expression, class Number>
inline bool ivp_try_expression(Fast &fp, const Expression &expression, Number *out)
{
    expression(fp, out);
    if (fp.decided()) return true;
    IVP_Rounded_Eval retry;
    return ivp_try_expression(retry, expression, out);
}
#endif

template <int Count, class Fast, class Number, class Expression>
inline void ivp_evaluate_with(const char *site, const Expression &expression, Number *out,
                                const IVP_X87_Control control = IVP_X87_Control::current())
{
#if IVP_X87_CERTIFICATES
    if (ivp_x87_can_certify(control))
    {
        Fast fast;
        Number candidate[Count];
        if (ivp_try_expression(fast, expression, candidate))
        {
#if IVP_X87_CERTIFICATES == 2
            IVP_X87_Arithmetic model(control);
            IVP_Eval::Borrowed check(model);
            Number reference[Count];
            expression(check, reference);
            for (int i = 0; i < Count; ++i) ivp_x87_check_store(site, candidate[i], reference[i]);
#endif
            for (int i = 0; i < Count; ++i) out[i] = candidate[i];
            return;
        }
    }
#endif
    (void)site;
    IVP_X87_Arithmetic model(control);
    IVP_Eval::Borrowed eval(model);
    expression(eval, out);
}

#if IVP_X87_FUSED_STORES
// The processor check must dominate the entire specialized expression.
// Keep instructions requiring FMA in the callee.
template <int Count, class Number, class Expression>
__declspec(noinline) void ivp_x87_fused_stores(const char *site, const Expression &expression,
                                              Number *out, IVP_X87_Control control)
{
    ivp_evaluate_with<Count, IVP_Stored_Eval<true> >(site, expression, out, control);
}
#endif

template <int Count, class Number, class Expression>
inline void ivp_evaluate_stores(const char *site, const Expression &expression, Number *out,
                                const IVP_X87_Control control = IVP_X87_Control::current())
{
#if IVP_X87_FUSED_STORES
    if (IVP_X87_Control::has_lanes())
    {
        ivp_x87_fused_stores<Count>(site, expression, out, control);
        return;
    }
#endif
    ivp_evaluate_with<Count, IVP_Certified_Eval>(site, expression, out, control);
}

template <int Count, class Expression>
inline void ivp_evaluate_floats(const char *site, const Expression &expression, float *out)
{
    ivp_evaluate_with<Count, IVP_Float_Bounds>(site, expression, out);
}

#else
typedef IVP_Native_Evaluation IVP_Eval;

template <int Count, class Expression>
inline void ivp_evaluate_floats(const char *, const Expression &expression, float *out)
{
    IVP_Eval fp;
    expression(fp, out);
}
#endif

#endif

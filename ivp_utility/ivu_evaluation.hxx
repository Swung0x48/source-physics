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
class IVP_Evaluation : public IVP_X87_Evaluation<IVP_X87_Arithmetic>
{
public:
    typedef IVP_X87_Evaluation<IVP_X87_Arithmetic &> Borrowed;
};
#else
typedef IVP_Native_Evaluation IVP_Evaluation;
#endif

#endif

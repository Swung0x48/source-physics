#ifndef IVP_U_EVALUATION_INCLUDED
#define IVP_U_EVALUATION_INCLUDED

#include <ivu_linear.hxx>

// For expressions evaluated at IVP_DOUBLE precision or wider. Stored
// components keep their existing types. Native values use built-in operators.
class IVP_Native_Evaluation
{
public:
    typedef IVP_DOUBLE Value;
    Value operator()(IVP_DOUBLE x) const { return x; }
    Value absolute(Value x) const { return IVP_Inline_Math::fabsd(x); }
    Value square_root(Value x) const { return IVP_Inline_Math::sqrtd(x); }
    Value cosine(Value x) const { return IVP_Inline_Math::cosd(x); }
    Value exponential(Value x) const { return IVP_Inline_Math::ivp_expf(x); }
    Value logarithm(Value x) const { return log(x); }
    Value arctangent(Value y, Value x) const { return IVP_Inline_Math::atan2d(y, x); }
    int truncate_int(Value x) const { return (int)x; }
    template <class T> Value quad_length(const T *p) const { return p->quad_length(); }
    template <class T> Value real_length(const T *p) const { return p->real_length(); }
    template <class A, class B> Value dot_product(const A *a, const B *b) const { return a->dot_product(b); }
    Value spill_float(Value x) const { return store_float(x); }
    Value spill_double(Value x) const { return x; }
    IVP_FLOAT store_float(Value x) const { return (IVP_FLOAT)x; }
    IVP_FLOAT return_float(Value x) const { return (IVP_FLOAT)x; }
    IVP_DOUBLE store_double(Value x) const { return x; }
    IVP_DOUBLE return_double(Value x) const { return x; }
};

#if IVP_ENABLE_X87_EMULATION
class IVP_Evaluation
{
    IVP_X87_Arithmetic fp;

public:
    typedef IVP_X87_Value Value;

    IVP_Evaluation() : fp(IVP_X87_Control::current()) {}
    template <class T> Value operator()(T x) { return Value(fp, x); }
    Value absolute(const Value &x) { return Value(fp, fp.absolute(x.value)); }
    Value square_root(const Value &x) { return Value(fp, fp.square_root(x.value)); }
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
    Value spill_float(const Value &x) { return (*this)(store_float(x)); }
    Value spill_double(const Value &x) { return (*this)(store_double(x)); }
    IVP_FLOAT store_float(const Value &x) { return fp.store_float(x.value); }
    IVP_FLOAT return_float(const Value &x) { return fp.return_float(x.value); }
    IVP_DOUBLE store_double(const Value &x) { return fp.store_double(x.value); }
    IVP_DOUBLE return_double(const Value &x) { return fp.return_double(x.value); }
};
#else
typedef IVP_Native_Evaluation IVP_Evaluation;
#endif

#endif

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
    IVP_FLOAT store_float(const Value &x) { return fp.store_float(x.value); }
    IVP_FLOAT return_float(const Value &x) { return fp.return_float(x.value); }
    IVP_DOUBLE store_double(const Value &x) { return fp.store_double(x.value); }
    IVP_DOUBLE return_double(const Value &x) { return fp.return_double(x.value); }
};
#else
typedef IVP_Native_Evaluation IVP_Evaluation;
#endif

#endif

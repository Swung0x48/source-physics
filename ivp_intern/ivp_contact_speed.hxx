#ifndef IVP_CONTACT_SPEED_INCLUDED
#define IVP_CONTACT_SPEED_INCLUDED
#include <ivu_evaluation.hxx>

#if IVP_ENABLE_X87_EMULATION
// Rotation and translation use Z,Y,X accumulation. A matrix column may
// retain the rotation in a register. A closing speed always spills it.
struct IVP_Contact_Speed
{
    const IVP_U_Float_Point *rotation;
    const IVP_U_Float_Point *arm;
    const IVP_U_Float_Point *translation;
    const IVP_U_Float_Point *normal;
    bool spill_rotation;

    enum Operation { INITIAL, ADD, SUBTRACT };

#if IVP_X87_CERTIFICATES
    static IVP_X87_Sum dot(IVP_X87_Certified &fp, const IVP_U_Float_Point *a, const IVP_U_Float_Point *b)
    {
        // The product of finite binary32 inputs fits in binary64. Retain
        // exact low bits through each sum, including opposite signs.
        const double z = fp.multiply(fp.load(a->k[2]), fp.load(b->k[2]));
        const double y = fp.multiply(fp.load(a->k[1]), fp.load(b->k[1]));
        const double x = fp.multiply(fp.load(a->k[0]), fp.load(b->k[0]));
        return fp.add(fp.add(z, y), x);
    }

    double candidate(IVP_X87_Certified &fp, Operation op, double base) const
    {
        const IVP_X87_Sum turn = dot(fp, rotation, arm);
        const IVP_X87_Sum shift = dot(fp, translation, normal);
        const IVP_X87_Sum speed = spill_rotation ? fp.add(shift, fp.store_double(turn)) : fp.add(shift, turn);
        if (op == INITIAL) return fp.store_double(speed);
        return fp.store_double(fp.add(fp.load(base), op == ADD ? speed : fp.negate(speed)));
    }
#endif

    template <class Eval>
    double evaluate(Eval &fp, Operation op, double base) const
    {
        typename Eval::Value turn = fp.dot_product(rotation, arm);
        if (spill_rotation) turn = fp.spill_double(turn);
        const typename Eval::Value speed = fp.dot_product(translation, normal) + turn;
        if (op == INITIAL) return fp.store_double(speed);
        return fp.store_double(op == ADD ? fp(base) + speed : fp(base) - speed);
    }

    double update(const IVP_X87_Control &control, Operation op, double base) const
    {
#if IVP_X87_CERTIFICATES
        if (ivp_x87_can_certify(control))
        {
            IVP_X87_Certified fast;
            double result = candidate(fast, op, base);
            bool known = fast.decided();
            if (!known)
            {
                IVP_Rounded_Eval retry;
                result = evaluate(retry, op, base);
                known = retry.decided();
            }
            if (known)
            {
#if IVP_X87_CERTIFICATES == 2
                IVP_X87_Arithmetic model(control);
                IVP_Eval::Borrowed check(model);
                ivp_x87_check_store("contact speed", result, evaluate(check, op, base));
#endif
                return result;
            }
        }
#endif
        IVP_X87_Arithmetic model(control);
        IVP_Eval::Borrowed fp(model);
        return evaluate(fp, op, base);
    }
};
#endif
#endif

#ifndef IVP_VIRTUAL_MASS_INCLUDED
#define IVP_VIRTUAL_MASS_INCLUDED

#include <ivu_evaluation.hxx>

// Evaluate in the caller's precision. The contact solver spills each
// mass only when it needs both bodies.
template <class Eval>
inline typename Eval::Value ivp_virtual_mass(Eval &fp, const IVP_Core *core, const IVP_U_Float_Point *core_point)
{
#if IVP_ENABLE_X87_EMULATION
    const IVP_U_Float_Point *inverse = core->get_inv_rot_inertia();
    const typename Eval::Value x = fp(core_point->k[0]), y = fp(core_point->k[1]), z = fp(core_point->k[2]);
    const typename Eval::Value xx = fp.spill_float(x * x), yy = fp.spill_float(y * y), zz = z * z;

    // X and Y spill before inertia scaling. All three products spill before comparison.
    const typename Eval::Value sums[3] = { fp.spill_float(yy + zz), fp.spill_float(xx + zz), xx + yy };
    typename Eval::Value maximum = fp.spill_float(sums[0] * fp(inverse->k[0]));
    for (int axis = 1; axis < 3; ++axis)
    {
        const typename Eval::Value value = fp.spill_float(sums[axis] * fp(inverse->k[axis]));
        if (value > maximum) maximum = value;
    }
    return fp(1.0) / (maximum + fp(core->pinned ? 1.0f : core->get_inv_mass()));
#else
    IVP_USE(fp);
    return core->calc_virt_mass_worst_case(core_point);
#endif
}

#endif

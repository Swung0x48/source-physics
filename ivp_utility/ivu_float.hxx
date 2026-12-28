#ifndef IVP_U_FLOAT_INCLUDED
#define IVP_U_FLOAT_INCLUDED

#include <string.h>

#include <ivu_types.hxx>
#include <ivu_linear.hxx>
#if IVP_ENABLE_X87_EMULATION
#include <ivu_x87.hxx>
#if IVP_X87_CERTIFICATES
#include <ivu_x87_certified.hxx>
#include <ivu_x87_rounded.hxx>
#endif
#endif

template <class TBitLayout, class TValue>
inline TBitLayout ivp_bit_cast_layout(const TValue &value)
{
    IVP_ASSERT(sizeof(TBitLayout) == sizeof(TValue));
    TBitLayout layout;
    memcpy(&layout, &value, sizeof(layout));
    return layout;
}

#ifdef WIN32
#include <float.h>
#endif

#if defined(IVP_NO_DOUBLE)
#if defined(WIN32) || defined(PSXII) || defined(LINUX)
union p_float_ieee
{
    IVP_FLOAT val;
    struct
    {
        unsigned int valh : 23;
        unsigned int exp : 8;
        unsigned int signum : 1;
    } ln;
};
#else
union p_float_ieee
{
    IVP_FLOAT val;
    struct
    {
        unsigned int signum : 1;
        unsigned int exp : 8;
        unsigned int valh : 23;
    } ln;
};
#endif
#define IVP_EXP_FOR_ONE 0x7f
inline int PFM_LD(float a)
{
    p_float_ieee ieee = ivp_bit_cast_layout<p_float_ieee>(a);
    return ieee.ln.exp - IVP_EXP_FOR_ONE;
}
#else
#if (defined(POSIX) || defined(WIN32) || defined(__APPLE__) || defined(__unix__)) && \
    !defined(__POWERPC__) && !defined(GEKKO)

union p_double_ieee
{
    IVP_DOUBLE val;
    struct
    {
        int val;
        unsigned int valh : 20;
        unsigned int exp : 11;
        unsigned int signum : 1;
    } ln;
    struct
    {
        int l;
        int h;
    } ln2;
};
#define IVP_EXP_FOR_ONE 0x3ff
inline int PFM_LD(double a)
{
    p_double_ieee ieee = ivp_bit_cast_layout<p_double_ieee>(a);
    return ieee.ln.exp - IVP_EXP_FOR_ONE;
};
#endif

#if defined(__POWERPC__) || defined(GEKKO)
union p_double_ieee
{
    double val;
    struct
    {
        unsigned int signum : 1;
        unsigned int exp : 11;
        unsigned int valh : 20;
        int val;
    } ln;
    struct
    {
        int h;
        int l;
    } ln2;
};

#define P_EXP_FOR_ONE 0x3ff
inline int PFM_LD(double a)
{
    p_double_ieee ieee = ivp_bit_cast_layout<p_double_ieee>(a);
    return ieee.ln.exp - P_EXP_FOR_ONE;
};
#endif
#endif

class IVP_Fast_Math
{
public:
#if IVP_ENABLE_X87_EMULATION
    static IVP_U_Float80 isqrt_extended(IVP_X87_Arithmetic &fp, const IVP_U_Float80 &square, int resolution_steps)
    {
        const uint64_t bits = ivp_bit_cast_layout<uint64_t>(fp.store_double(square));
        const uint32_t high = static_cast<uint32_t>(bits >> 32);
        const uint64_t seed = uint64_t(((0x7ff00000u - high) >> 1) + 0x1ff00000u) << 32;
        IVP_U_Float80 inverse = fp.load(ivp_bit_cast_layout<double>(seed));
        const IVP_U_Float80 half = fp.load(0.5);
        const IVP_U_Float80 one = fp.load(1.0);
        const IVP_U_Float80 square_half = fp.multiply(square, half);
        IVP_U_Float80 correction = fp.subtract(half,
            fp.multiply(fp.multiply(square_half, inverse), inverse));
        inverse = fp.multiply(inverse, fp.add(one, correction));
        // The first correction multiplies h*x*x; subsequent ones use x*x*h.
        const int corrections = 1 + (resolution_steps > 0) +
            (resolution_steps > 1) + (resolution_steps > 2);
        for (int i = 0; i < corrections; ++i)
        {
            correction = fp.subtract(half,
                fp.multiply(fp.square(inverse), square_half));
            inverse = fp.multiply(inverse, fp.add(one, correction));
        }
        return inverse;
    }
    static IVP_U_Float80 isqrt_extended(IVP_X87_Arithmetic &fp, double square, int resolution_steps)
    {
        return isqrt_extended(fp, fp.load(square), resolution_steps);
    }
#endif
#if defined(PSXII)
    /// Calculates the dot product of the calling vector with v.
    /// \param v
    inline static IVP_DOUBLE isqrt(IVP_DOUBLE x, int /*resolution_steps*/)
    {
        float u = 1.0f;
    __asm__ __volatile__ ("
	.set noreorder
		rsqrt.s	%0, %1, %0
	.set reorder
	" : "+f" (x) : "f" (u));
	return x;
    }

    /// Calculates the dot product of the calling vector with v.
    /// \param v
    inline static IVP_DOUBLE sqrt(IVP_DOUBLE x)
    {
    __asm__ __volatile__ ("
	.set noreorder
		sqrt.s	%0, %0
	.set reorder
	" : "+f" (x) :);
	return x;
    }

#elif defined(IVP_NO_DOUBLE)
    static IVP_DOUBLE isqrt(IVP_DOUBLE square, int /*resolution_steps*/)
    {
        return 1.0f / IVP_Inline_Math::ivp_sqrtf(square);
    }

    static IVP_DOUBLE sqrt(IVP_DOUBLE x)
    {
        return IVP_Inline_Math::ivp_sqrtf(x);
    }
#else
    // fast 1/sqrt(x),
    // resolution for resolution_steps
    // 0 -> 1e-3
    // 1 -> 1e-7
    // 2 -> 1e-14
    // 3 -> 1e-16
    static double isqrt(double square, int resolution_steps)
    {
#if IVP_ENABLE_X87_EMULATION
        const IVP_X87_Control control = IVP_X87_Control::current();
#if IVP_X87_CERTIFICATES
        if (ivp_x87_can_certify(control))
        {
            IVP_X87_Certified fast;
            double result = fast.store_double(fast.inverse_root(fast.load(square), resolution_steps));
            bool known = fast.decided();
            if (!known)
            {
                IVP_Rounded retry;
                result = retry.store_double(retry.inverse_root(retry.pair(retry.load(square)), resolution_steps));
                known = retry.decided();
            }
            if (known)
            {
#if IVP_X87_CERTIFICATES == 2
                IVP_X87_Arithmetic model(control);
                ivp_x87_check_store("isqrt", result, model.return_double(isqrt_extended(model, square, resolution_steps)));
#endif
                return result;
            }
        }
#endif
        IVP_X87_Arithmetic fp(control);
        return fp.return_double(isqrt_extended(fp, square, resolution_steps));
#else
        IVP_ASSERT(IVP_Inline_Math::fabsd(square) > 0.0f);
        p_double_ieee ie = ivp_bit_cast_layout<p_double_ieee>(square);
        p_double_ieee h;
        h.val = 1.0f;
        h.ln2.h = ((0x07ff00000 - ie.ln2.h) >> 1) + 0x1ff00000;
        IVP_DOUBLE squareh = square * 0.5f;
        IVP_DOUBLE inv_sqrt = h.val;

        // RVA 0xDAE0/0xDB80 use x * (1 + (0.5 - x*x*h)), rather than
        // x += x * (0.5 - x*x*h). They differ under x87 PC24/PC53.
        // The first correction multiplies h*x*x; the later ones x*x*h.
        inv_sqrt *= 1.0 + (0.5 - squareh * inv_sqrt * inv_sqrt);
        inv_sqrt *= 1.0 + (0.5 - inv_sqrt * inv_sqrt * squareh);
        if (resolution_steps > 0)
            inv_sqrt *= 1.0 + (0.5 - inv_sqrt * inv_sqrt * squareh);
        if (resolution_steps > 1)
            inv_sqrt *= 1.0 + (0.5 - inv_sqrt * inv_sqrt * squareh);
        if (resolution_steps > 2)
            inv_sqrt *= 1.0 + (0.5 - inv_sqrt * inv_sqrt * squareh);

        IVP_ASSERT(IVP_Inline_Math::fabsd(1.0f - inv_sqrt * inv_sqrt * square) < 0.001f);
        return inv_sqrt;
#endif
    }
    static IVP_DOUBLE sqrt(IVP_DOUBLE x)
    {
        return ::sqrt(x);
    }
#endif
};

#endif

// IVP thread control and the shared arithmetic interface.
#include <ivu_x87.hxx>

#include <stdlib.h>

#if IVP_X87_CERTIFICATES && defined(_M_X64) && defined(_MSC_VER)
#include <intrin.h>
#endif

// Keep dispatch with the thread's existing control state.
static bool ivp_has_lanes()
{
#if IVP_X87_CERTIFICATES
    if (getenv("IVP_X87_PORTABLE")) return false;
#endif
#if IVP_X87_CERTIFICATES && defined(_M_X64) && defined(_MSC_VER)
    int info[4];
    __cpuid(info, 0);
    if (info[0] < 7) return false;
    __cpuid(info, 1);
    const int needed = (1 << 12) | (1 << 27) | (1 << 28); // FMA, OSXSAVE, AVX
    if ((info[2] & needed) != needed || (_xgetbv(0) & 6) != 6) return false;
    __cpuidex(info, 7, 0);
    return (info[1] & (1 << 5)) != 0;
#elif IVP_X87_CERTIFICATES && defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    return __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
#elif IVP_X87_CERTIFICATES && defined(__aarch64__)
    return true;
#else
    return false;
#endif
}

struct IVP_X87_Thread_Control
{
    bool selected;
    unsigned short saved;
    const bool lanes;
    IVP_X87_Thread_Control() : selected(false), saved(0), lanes(ivp_has_lanes()) {}
};

static thread_local IVP_X87_Thread_Control ivp_thread;

bool IVP_X87_Control::has_lanes()
{
    return ivp_thread.lanes;
}

IVP_X87_Control IVP_X87_Control::current()
{
    const x87_ctx_t control = x87_ctx_from_cw(ivp_get_fpu_control_word());
    IVP_X87_Control result = {static_cast<IVP_X87_Arithmetic::Precision>(control.prec),
        static_cast<IVP_X87_Arithmetic::Rounding>(control.round)};
    return result;
}

void IVP_X87_Control::set(const IVP_X87_Control &control)
{
    const unsigned short previous = ivp_get_fpu_control_word();
    if (!ivp_thread.selected)
        ivp_thread.saved = previous;
    const unsigned precision = control.precision == IVP_X87_Arithmetic::PRECISION_24 ? 0 :
        control.precision == IVP_X87_Arithmetic::PRECISION_53 ? 0x0200 : 0x0300;
    ivp_set_fpu_control_word(static_cast<unsigned short>(
        (previous & ~0x0f00) | precision | (control.rounding << 10)));
    ivp_thread.selected = true;
}

bool IVP_X87_Control::is_explicit()
{
    return ivp_thread.selected;
}

void IVP_X87_Control::reset()
{
    if (ivp_thread.selected)
    {
        const unsigned short current = ivp_get_fpu_control_word();
        ivp_set_fpu_control_word(static_cast<unsigned short>(
            (current & ~0x0f00) | (ivp_thread.saved & 0x0f00)));
    }
    ivp_thread.selected = false;
}

IVP_X87_Arithmetic::IVP_X87_Arithmetic(const IVP_X87_Control &control)
    : IVP_X87_Arithmetic(control.precision, control.rounding)
{
}

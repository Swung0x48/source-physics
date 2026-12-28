#include <cstdlib>
#include <ivu_x87.hxx>
#include <cstdio>

#if IVP_X87_ARITHMETIC == IVP_X87_HARD || IVP_X87_ARITHMETIC_TRANSCENDENTAL == IVP_X87_HARD
static unsigned short host_control()
{
    unsigned short control;
#if defined(_MSC_VER)
    __asm fnstcw control
#else
    __asm__ __volatile__("fnstcw %0" : "=m"(control));
#endif
    return control;
}

static void host_control(unsigned short control)
{
#if defined(_MSC_VER)
    __asm fldcw control
#else
    __asm__ __volatile__("fldcw %0" : : "m"(control) : "memory");
#endif
}
#endif

static void clear_flags(IVP_X87_Arithmetic &fp)
{
    fp.clear_exception_flags();
#if IVP_X87_ARITHMETIC == IVP_X87_HARD || IVP_X87_ARITHMETIC_TRANSCENDENTAL == IVP_X87_HARD
#if defined(_MSC_VER)
    __asm fnclex
#else
    __asm__ __volatile__("fnclex" : : : "memory");
#endif
#endif
}

static unsigned flags(const IVP_X87_Arithmetic &fp)
{
    unsigned result = fp.get_exception_flags();
#if IVP_X87_ARITHMETIC == IVP_X87_HARD || IVP_X87_ARITHMETIC_TRANSCENDENTAL == IVP_X87_HARD
    unsigned short status;
#if defined(_MSC_VER)
    __asm fnstsw status
#else
    __asm__ __volatile__("fnstsw %0" : "=m"(status) : : "memory");
#endif
    result |= status & 0x3f;
#endif
    return result;
}

static int check(bool condition, const char *message)
{
    if(condition) return 0;
    std::printf("FAIL: %s\n", message);
    return 1;
}

// Fixed extended results from the previous backend (217fab8). Keep these
// checks independent of the implementation used to evaluate each operation.
struct Expected
{
    uint16_t exponent;
    uint64_t significand;
    unsigned flags;
};

static bool same(const IVP_U_Float80 &value, const Expected &expected)
{
    return value.get_sign_exponent() == expected.exponent && value.get_significand() == expected.significand;
}

// Keep operands in integer form so neither a literal nor the scalar ABI
// quiets an sNaN or rounds an extended input before the operation under test.
static int check_arithmetic_boundaries()
{
    enum Operation { ROOT, ROUND, SCALE };
    // Each case indexes results by precision (24, 53, 64), then rounding
    // (nearest, down, up, toward zero).
    static const Expected results[] = {
        {0x8000, UINT64_C(0x0000000000000000), 0x00},
        {0x3fff, UINT64_C(0xb504f30000000000), 0x20},
        {0xffff, UINT64_C(0xc000000000000000), 0x01},
        {0x1fe0, UINT64_C(0xb504f30000000000), 0x22},
        {0x7fff, UINT64_C(0xc000000000000001), 0x01},
        {0x7fff, UINT64_C(0xc000000000000001), 0x00},
        {0x0000, UINT64_C(0x0000000000000000), 0x20},
        {0x8000, UINT64_C(0x0000000000000000), 0x20},
        {0x4000, UINT64_C(0x8000000000000000), 0x20},
        {0x4000, UINT64_C(0xc000000000000000), 0x20},
        {0x4000, UINT64_C(0x8000000000000000), 0x00},
        {0x3ffe, UINT64_C(0x8000000000000000), 0x00},
        {0x7fff, UINT64_C(0x8000000000000000), 0x28},
        {0x0000, UINT64_C(0x4000000000000000), 0x00},
        {0x0000, UINT64_C(0x0000000000000000), 0x32},
        {0xbfff, UINT64_C(0x8000000000000000), 0x20},
        {0x7ffe, UINT64_C(0xffffffffffffffff), 0x28},
        {0x3fff, UINT64_C(0xb504f40000000000), 0x20},
        {0x1fe0, UINT64_C(0xb504f40000000000), 0x22},
        {0x3fff, UINT64_C(0x8000000000000000), 0x20},
        {0x0000, UINT64_C(0x0000000000000001), 0x32},
        {0x3fff, UINT64_C(0xb504f333f9de6800), 0x20},
        {0x1fe0, UINT64_C(0xb504f333f9de6800), 0x22},
        {0x3fff, UINT64_C(0xb504f333f9de6000), 0x20},
        {0x1fe0, UINT64_C(0xb504f333f9de6000), 0x22},
        {0x3fff, UINT64_C(0xb504f333f9de6484), 0x20},
        {0x1fe0, UINT64_C(0xb504f333f9de6484), 0x22},
        {0x3fff, UINT64_C(0xb504f333f9de6485), 0x20},
        {0x1fe0, UINT64_C(0xb504f333f9de6485), 0x22}
    };
    struct Case { const char *name; Operation operation; uint16_t ae; uint64_t as; uint16_t be; uint64_t bs; unsigned char expected[12]; };
    const Case cases[] = {
        {"sqrt(-0)", ROOT, 0x8000, 0, 0, 0,
            {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}},
        {"sqrt(2)", ROOT, 0x4000, UINT64_C(0x8000000000000000), 0, 0,
            {1, 1, 17, 1, 21, 23, 21, 23, 25, 25, 27, 25}},
        {"sqrt(-1)", ROOT, 0xbfff, UINT64_C(0x8000000000000000), 0, 0,
            {2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2}},
        {"sqrt(min subnormal)", ROOT, 0, 1, 0, 0,
            {3, 3, 18, 3, 22, 24, 22, 24, 26, 26, 28, 26}},
        {"sqrt(sNaN)", ROOT, 0x7fff, UINT64_C(0x8000000000000001), 0, 0,
            {4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4}},
        {"sqrt(qNaN)", ROOT, 0x7fff, UINT64_C(0xc000000000000001), 0, 0,
            {5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5}},
        {"round(+0.5)", ROUND, 0x3ffe, UINT64_C(0x8000000000000000), 0, 0,
            {6, 6, 19, 6, 6, 6, 19, 6, 6, 6, 19, 6}},
        {"round(-0.5)", ROUND, 0xbffe, UINT64_C(0x8000000000000000), 0, 0,
            {7, 15, 7, 7, 7, 15, 7, 7, 7, 15, 7, 7}},
        {"round(2.5)", ROUND, 0x4000, UINT64_C(0xa000000000000000), 0, 0,
            {8, 8, 9, 8, 8, 8, 9, 8, 8, 8, 9, 8}},
        {"round(above 2.5)", ROUND, 0x4000, UINT64_C(0xa000000000000001), 0, 0,
            {9, 8, 9, 8, 9, 8, 9, 8, 9, 8, 9, 8}},
        {"scale(+1,+1.5) truncates", SCALE, 0x3fff, UINT64_C(0x8000000000000000), 0x3fff, UINT64_C(0xc000000000000000),
            {10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10}},
        {"scale(+1,-1.5) truncates", SCALE, 0x3fff, UINT64_C(0x8000000000000000), 0xbfff, UINT64_C(0xc000000000000000),
            {11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11}},
        {"scale overflow", SCALE, 0x7ffe, UINT64_C(0xffffffffffffffff), 0x3fff, UINT64_C(0x8000000000000000),
            {12, 16, 12, 16, 12, 16, 12, 16, 12, 16, 12, 16}},
        {"scale exact subnormal", SCALE, 1, UINT64_C(0x8000000000000000), 0xbfff, UINT64_C(0x8000000000000000),
            {13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13, 13}},
        {"scale underflow tie", SCALE, 0, 1, 0xbfff, UINT64_C(0x8000000000000000),
            {14, 14, 20, 14, 14, 14, 20, 14, 14, 14, 20, 14}},
        {"scale(-0,+3)", SCALE, 0x8000, 0, 0x4000, UINT64_C(0xc000000000000000),
            {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}}
    };
    int failures = 0;
    IVP_X87_Arithmetic fp;
    const IVP_X87_Arithmetic::Precision precisions[] = {
        IVP_X87_Arithmetic::PRECISION_24, IVP_X87_Arithmetic::PRECISION_53, IVP_X87_Arithmetic::PRECISION_64};
    for(unsigned p = 0; p < sizeof(precisions) / sizeof(precisions[0]); ++p)
    {
        for(int r = IVP_X87_Arithmetic::ROUND_NEAREST; r <= IVP_X87_Arithmetic::ROUND_TO_ZERO; ++r)
        {
            fp.set_precision(precisions[p]);
            fp.set_rounding(static_cast<IVP_X87_Arithmetic::Rounding>(r));
            for(unsigned i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i)
            {
                const Case &c = cases[i];
                const IVP_U_Float80 a = IVP_U_Float80::from_bits(c.ae, c.as);
                const IVP_U_Float80 b = IVP_U_Float80::from_bits(c.be, c.bs);
                const Expected &expected = results[c.expected[p * 4 + r]];
                clear_flags(fp);
                const IVP_U_Float80 actual = c.operation == ROOT ? fp.square_root(a)
                    : c.operation == ROUND ? fp.round_integer(a) : fp.scale(a, b);
                const unsigned actual_flags = flags(fp);
                const int failed = check(same(actual, expected) && actual_flags == expected.flags, c.name);
                if(failed) std::printf("  precision=%d rounding=%d flags=%02x expected=%02x\n",
                    static_cast<int>(precisions[p]), r, actual_flags, expected.flags);
                failures += failed;
            }
        }
    }
    return failures;
}

static int check_trig_boundaries()
{
    const IVP_U_Float80 inputs[] = {
        IVP_U_Float80::from_bits(0x403d, UINT64_C(0xffffffffffffffff)), // just below 2^63
        IVP_U_Float80::from_bits(0x403e, UINT64_C(0x8000000000000000)), // +2^63
        IVP_U_Float80::from_bits(0xc03e, UINT64_C(0x8000000000000000)), // -2^63
        IVP_U_Float80::from_bits(0x7fff, UINT64_C(0x8000000000000000)), // infinity
        IVP_U_Float80::from_bits(0x7fff, UINT64_C(0xc000000000000001)), // qNaN
        IVP_U_Float80::from_bits(0x7fff, UINT64_C(0x8000000000000001)), // sNaN
        IVP_U_Float80::from_bits(0x403e, 1),                          // unsupported unnormal
        IVP_U_Float80::from_bits(0xffff, UINT64_C(0x8000000000000000)), // -infinity
        IVP_U_Float80::from_bits(0x8000, 0)                           // -0
    };
    static const Expected results[][2] = {
        {{0x3ffe, UINT64_C(0xe0ab9300da6d2684), 0x20}, {0x3ffd, UINT64_C(0xf56ec1e0a37c4176), 0x20}},
        {{0x403e, UINT64_C(0x8000000000000000), 0x00}, {0x403e, UINT64_C(0x8000000000000000), 0x00}},
        {{0xc03e, UINT64_C(0x8000000000000000), 0x00}, {0xc03e, UINT64_C(0x8000000000000000), 0x00}},
        {{0xffff, UINT64_C(0xc000000000000000), 0x01}, {0xffff, UINT64_C(0xc000000000000000), 0x01}},
        {{0x7fff, UINT64_C(0xc000000000000001), 0x00}, {0x7fff, UINT64_C(0xc000000000000001), 0x00}},
        {{0x7fff, UINT64_C(0xc000000000000001), 0x01}, {0x7fff, UINT64_C(0xc000000000000001), 0x01}},
        {{0xffff, UINT64_C(0xc000000000000000), 0x01}, {0xffff, UINT64_C(0xc000000000000000), 0x01}},
        {{0xffff, UINT64_C(0xc000000000000000), 0x01}, {0xffff, UINT64_C(0xc000000000000000), 0x01}},
        {{0x8000, UINT64_C(0x0000000000000000), 0x00}, {0x3fff, UINT64_C(0x8000000000000000), 0x00}}
    };
    int failures = 0;
    IVP_X87_Arithmetic fp;
    for(unsigned i = 0; i < sizeof(inputs) / sizeof(inputs[0]); ++i)
    {
        for(int cosine = 0; cosine != 2; ++cosine)
        {
            const bool expected_outside = i == 1 || i == 2;
            const Expected &expected = results[i][cosine];
            clear_flags(fp);
            bool outside = !expected_outside;
            const IVP_U_Float80 actual = cosine ? fp.cosine(inputs[i], &outside) : fp.sine(inputs[i], &outside);
            const unsigned actual_flags = flags(fp);
            failures += check(outside == expected_outside, cosine ? "fcos range classification" : "fsin range classification");
            failures += check(actual_flags == expected.flags, "trig boundary flags");
            // In-range finite approximations may differ by processor. Here
            // require a finite result in [-1,1], not equality to Intel's bits.
            failures += check(i == 0 && IVP_X87_ARITHMETIC_TRANSCENDENTAL == IVP_X87_HARD
                ? (actual.get_sign_exponent() & 0x7fff) <= 0x3fff
                && ((actual.get_sign_exponent() & 0x7fff) != 0x3fff
                    || actual.get_significand() == UINT64_C(0x8000000000000000))
                : same(actual, expected), "trig boundary result");
        }
    }
    return failures;
}

static int check_transcendental_samples()
{
    // A small tolerance for these ordinary, well-conditioned inputs only;
    // it is not an error bound for all hardware transcendental arguments.
    const char *names[] = {"sin(0.5)", "cos(0.5)", "atan2(0.5,1.5)", "2^0.5-1", "0.5*log2(1.5)"};
    static const Expected results[] = {
        {0x3ffd, UINT64_C(0xf57743a2582f7f44), 0x20},
        {0x3ffe, UINT64_C(0xe0a94032dbea7cee), 0x20},
        {0x3ffd, UINT64_C(0xa4bc7d1934f70924), 0x20},
        {0x3ffd, UINT64_C(0xd413cccfe7799211), 0x20},
        {0x3ffd, UINT64_C(0x95c01a39fbd687a0), 0x20}
    };
    const IVP_U_Float80 half = IVP_U_Float80::from_bits(0x3ffe, UINT64_C(0x8000000000000000));
    const IVP_U_Float80 three_halves = IVP_U_Float80::from_bits(0x3fff, UINT64_C(0xc000000000000000));
    IVP_X87_Arithmetic fp;
    int failures = 0;
    const uint64_t tolerance = IVP_X87_ARITHMETIC_TRANSCENDENTAL == IVP_X87_HARD ? 2 : 0;
    for(unsigned i = 0; i < sizeof(names) / sizeof(names[0]); ++i)
    {
        const Expected &expected = results[i];
        clear_flags(fp);
        const IVP_U_Float80 actual = i == 0 ? fp.sine(half) : i == 1 ? fp.cosine(half)
            : i == 2 ? fp.arctangent(half, three_halves) : i == 3 ? fp.power2_minus1(half)
            : fp.log2_multiply(three_halves, half);
        const unsigned actual_flags = flags(fp);
        const uint64_t sig = actual.get_significand();
        const uint64_t distance = sig >= expected.significand ? sig - expected.significand : expected.significand - sig;
        failures += check(actual.get_sign_exponent() == expected.exponent && distance <= tolerance
            && actual_flags == expected.flags, names[i]);
        if(distance != 0) std::printf("%s: significand distance %llu ulp\n", names[i],
            static_cast<unsigned long long>(distance));
    }
    return failures;
}

int main()
{
#if IVP_X87_ARITHMETIC == IVP_X87_HARD || IVP_X87_ARITHMETIC_TRANSCENDENTAL == IVP_X87_HARD
    const unsigned short original_control = host_control();
    // Boundary checks deliberately raise every masked exception class.
    host_control(static_cast<unsigned short>((original_control & ~0x0f00) | 0x033f));
#endif
    int failures = check_arithmetic_boundaries() + check_trig_boundaries() + check_transcendental_samples();
    const IVP_X87_Control initial = IVP_X87_Control::current();
    const bool lanes = IVP_X87_Control::has_lanes();
    if (std::getenv("IVP_X87_PORTABLE")) failures += check(!lanes, "portable dispatch");
    failures += check(IVP_X87_Control::has_lanes() == lanes, "repeat dispatch");
    failures += check(!IVP_X87_Control::is_explicit(), "initial control is inherited");
    IVP_X87_Control::set(initial);
    failures += check(IVP_X87_Control::is_explicit(), "selecting the same word is explicit");
    IVP_X87_Control::reset();
    failures += check(!IVP_X87_Control::is_explicit(), "reset ends the selection");
    failures += check(IVP_X87_Control::has_lanes() == lanes, "control reset preserves dispatch");
    for(unsigned mode = 0; mode < 16; ++mode)
    {
        if ((mode & 3) == 1) continue; // Reserved precision.
        const unsigned short saved = ivp_get_fpu_control_word();
        const unsigned short word = static_cast<unsigned short>((saved & ~0x0f00) | (mode << 8));
        ivp_set_fpu_control_word(word);
        const IVP_X87_Control selected = IVP_X87_Control::current();
        const x87_ctx_t expected = x87_ctx_from_cw(ivp_get_fpu_control_word());
        ivp_set_fpu_control_word(saved);
        failures += check(int(selected.precision) == int(expected.prec) && int(selected.rounding) == int(expected.round),
                          "host control decoding");
    }
    const IVP_U_Float80 zero = IVP_U_Float80::from_bits(0, 0);
    const IVP_U_Float80 one = IVP_U_Float80::from_bits(0x3fff, UINT64_C(0x8000000000000000));
    const IVP_U_Float80 half = IVP_U_Float80::from_bits(0x3ffe, UINT64_C(0x8000000000000000));
    const IVP_U_Float80 below_one = IVP_U_Float80::from_bits(0x3ffe, UINT64_C(0xffffffffffffffff));
    const IVP_U_Float80 two = IVP_U_Float80::from_bits(0x4000, UINT64_C(0x8000000000000000));
    const IVP_U_Float80 snan = IVP_U_Float80::from_bits(0x7fff, UINT64_C(0x8000000000000001));
    const IVP_U_Float80 qnan = IVP_U_Float80::from_bits(0x7fff, UINT64_C(0xc000000000000001));
    const IVP_X87_Arithmetic::Precision precisions[] = {
        IVP_X87_Arithmetic::PRECISION_24, IVP_X87_Arithmetic::PRECISION_53, IVP_X87_Arithmetic::PRECISION_64};
    for(unsigned p = 0; p < sizeof(precisions) / sizeof(precisions[0]); ++p)
    {
        for(int r = IVP_X87_Arithmetic::ROUND_NEAREST; r <= IVP_X87_Arithmetic::ROUND_TO_ZERO; ++r)
        {
            IVP_X87_Arithmetic fp(precisions[p], static_cast<IVP_X87_Arithmetic::Rounding>(r));
            for(int cosine = 0; cosine != 2; ++cosine)
            {
                clear_flags(fp);
                if(cosine) fp.arccosine(half); else fp.arcsine(half);
                failures += check((flags(fp) & IVP_X87_Arithmetic::EXCEPTION_INEXACT_RESULT) != 0,
                    "asin/acos must preserve inexact");

                clear_flags(fp);
                if(cosine) fp.arccosine(below_one); else fp.arcsine(below_one);
                failures += check((flags(fp) & IVP_X87_Arithmetic::EXCEPTION_INEXACT_RESULT) != 0,
                    "asin/acos endpoint shortcuts must preserve argument-conversion flags");

                clear_flags(fp);
                if(cosine) fp.arccosine(two); else fp.arcsine(two);
                failures += check((flags(fp) & IVP_X87_Arithmetic::EXCEPTION_INVALID_OPERATION) != 0,
                    "asin/acos outside the domain must raise invalid");

                clear_flags(fp);
                if(cosine) fp.arccosine(snan); else fp.arcsine(snan);
                failures += check((flags(fp) & IVP_X87_Arithmetic::EXCEPTION_INVALID_OPERATION) != 0,
                    "asin/acos of a signaling NaN must preserve invalid");

                clear_flags(fp);
                if(cosine) fp.arccosine(qnan); else fp.arcsine(qnan);
                failures += check(flags(fp) == 0, "asin/acos of a quiet NaN must not raise exceptions");

                clear_flags(fp);
                fp.compare(snan, one);
                if(cosine) fp.arccosine(one); else fp.arcsine(zero);
                failures += check((flags(fp) & IVP_X87_Arithmetic::EXCEPTION_INVALID_OPERATION) != 0,
                    "asin/acos must preserve existing exceptions");
                clear_flags(fp);
                failures += check(flags(fp) == 0, "clearing exceptions must clear merged runtime flags");
            }
        }
    }

#if IVP_X87_ARITHMETIC == IVP_X87_HARD || IVP_X87_ARITHMETIC_TRANSCENDENTAL == IVP_X87_HARD
    const unsigned short saved = host_control();
    const unsigned short nearest64 = static_cast<unsigned short>((saved & ~0x0f00) | 0x0300);
    host_control(nearest64);
    IVP_X87_Arithmetic fp;
    const IVP_U_Float80 increment = IVP_U_Float80::from_bits(0x3fc3, UINT64_C(0x8000000000000000));
    const unsigned short alternatives[] = {0x0200, 0x0000, 0x0700, 0x0b00, 0x0f00};
    for(unsigned i = 0; i < sizeof(alternatives) / sizeof(alternatives[0]); ++i)
    {
        host_control(static_cast<unsigned short>((saved & ~0x0f00) | alternatives[i]));
        clear_flags(fp);
#if IVP_X87_ARITHMETIC == IVP_X87_HARD
        const IVP_U_Float80 sum = fp.add(one, increment);
        failures += check(sum.get_sign_exponent() == 0x3fff
            && sum.get_significand() == UINT64_C(0x8000000000000008),
            "HARD must retain the object's precision after the host control changes");
#endif
#if IVP_X87_ARITHMETIC_TRANSCENDENTAL == IVP_X87_HARD
        fp.sine(half);
        failures += check((fp.get_exception_flags() & IVP_X87_Arithmetic::EXCEPTION_INEXACT_RESULT) != 0,
            "HARD transcendentals must use software status when the host control differs");
#endif
        failures += check(host_control() == static_cast<unsigned short>((saved & ~0x0f00) | alternatives[i]),
            "falling back must preserve the host control word");
    }
#if IVP_X87_ARITHMETIC_TRANSCENDENTAL == IVP_X87_HARD
    host_control(nearest64);
    clear_flags(fp);
    const IVP_U_Float80 sine = fp.sine(half);
    failures += check(sine.get_sign_exponent() == 0x3ffd
        && flags(fp) == IVP_X87_Arithmetic::EXCEPTION_INEXACT_RESULT
        && fp.get_exception_flags() == 0, "restored control must re-enable native transcendentals");
#endif
#if IVP_X87_ARITHMETIC == IVP_X87_HARD
    // The existing loop checks fallback. Now return to native dispatch on
    // the same object, then combine flags raised on both sides of the switch.
    host_control(nearest64);
    clear_flags(fp);
    const IVP_U_Float80 quotient = fp.divide(one, zero);
    failures += check(quotient.get_sign_exponent() == 0x7fff
        && (flags(fp) & IVP_X87_Arithmetic::EXCEPTION_DIVISION_BY_ZERO) != 0
        && fp.get_exception_flags() == 0, "restored control must re-enable native arithmetic");
    host_control(static_cast<unsigned short>((nearest64 & ~0x0f00) | 0x0200));
    const IVP_U_Float80 invalid = fp.square_root(fp.negate(one));
    failures += check((invalid.get_sign_exponent() & 0x7fff) == 0x7fff
        && (fp.get_exception_flags() & IVP_X87_Arithmetic::EXCEPTION_INVALID_OPERATION) != 0
        && flags(fp) == (IVP_X87_Arithmetic::EXCEPTION_INVALID_OPERATION | IVP_X87_Arithmetic::EXCEPTION_DIVISION_BY_ZERO),
        "native and fallback exceptions must stay sticky across dispatch changes");
    fp.clear_exception_flags();
    failures += check(flags(fp) == IVP_X87_Arithmetic::EXCEPTION_DIVISION_BY_ZERO,
        "clearing object flags must leave host exceptions intact");
    clear_flags(fp);
    failures += check(flags(fp) == 0, "clearing both flag stores");
#endif
    host_control(saved);
    clear_flags(fp);
    host_control(original_control);
#endif
    std::printf("runtime-state failures: %d\n", failures);
    return failures ? 1 : 0;
}

// The inline fast path of IVP_X87_Arithmetic against the general C operations
// it short-cuts: results and exception flags must be identical for every
// operand class, including the cases the fast path declines.
// rpcndr.h defines this macro in Windows consumers of the public headers.
#define small char
#include <ivu_x87.hxx>
#undef small

#include <cstdio>
#include <cstdlib>
#include <cstring>

#if IVP_X87_ARITHMETIC == IVP_X87_HARD
static unsigned host_flags()
{
    unsigned short status;
#if defined(_MSC_VER)
    __asm fnstsw status
#else
    __asm__ __volatile__("fnstsw %0" : "=m"(status) : : "memory");
#endif
    return status & 0x3f;
}
#endif

static void clear_flags(IVP_X87_Arithmetic &fp)
{
    fp.clear_exception_flags();
#if IVP_X87_ARITHMETIC == IVP_X87_HARD
#if defined(_MSC_VER)
    __asm fnclex
#else
    __asm__ __volatile__("fnclex" : : : "memory");
#endif
#endif
}

static unsigned flags(const IVP_X87_Arithmetic &fp)
{
#if IVP_X87_ARITHMETIC == IVP_X87_HARD
    return fp.get_exception_flags() | host_flags();
#else
    return fp.get_exception_flags();
#endif
}

#define IVP_FLAGS_MATCH(fp, status) \
    (flags(fp) == x87_state_get_exceptions(&(status)))

namespace
{
uint64_t state = 0x9e3779b97f4a7c15ull;

uint64_t next()
{
    uint64_t z = (state += 0x9e3779b97f4a7c15ull);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
    return z ^ (z >> 31);
}

uint16_t random_sign() { return (next() & 1) ? 0x8000 : 0; }

int clamp_exponent(int exponent) { return exponent < 1 ? 1 : exponent > 0x7ffe ? 0x7ffe : exponent; }

// Ordinary values, near-cancellation partners, values loaded from float and
// double (exact results and ties), exponent-range ends and special encodings.
IVP_U_Float80 operand(const IVP_U_Float80 *partner)
{
    const uint64_t kind = next() % 100;
    if(partner && kind < 25)
    {
        const int bits = 1 + static_cast<int>(next() % 64);
        const uint64_t mask = bits == 64 ? ~0ull : (1ull << bits) - 1;
        const int exponent = clamp_exponent((partner->get_sign_exponent() & 0x7fff) + static_cast<int>(next() % 3) - 1);
        const uint16_t sign = static_cast<uint16_t>((partner->get_sign_exponent() & 0x8000) ^ ((next() & 3) ? 0 : 0x8000));
        return IVP_U_Float80::from_bits(static_cast<uint16_t>(exponent | sign),
            (partner->get_significand() ^ (next() & mask)) | (1ull << 63));
    }
    if(kind < 55)
        return IVP_U_Float80::from_bits(static_cast<uint16_t>((0x3fff - 64 + next() % 128) | random_sign()),
            next() | (1ull << 63));
    if(kind < 70)
    {
        const uint64_t mantissa = next() >> 11;
        return IVP_U_Float80::from_bits(static_cast<uint16_t>((0x3fff - 30 + next() % 60) | random_sign()),
            (mantissa | (1ull << 52)) << 11);
    }
    if(kind < 80)
        return IVP_U_Float80::from_bits(static_cast<uint16_t>((0x3fff - 20 + next() % 40) | random_sign()),
            ((next() >> 41) | (1ull << 23)) << 40);
    if(kind < 90)
    {
        static const int ends[] = {1, 30, 0x3fff - 1022, 0x3fff - 126, 0x3fff + 1023, 0x3fff + 127, 0x7ffe - 30, 0x7ffe};
        uint64_t significand = next() | (1ull << 63);
        if(next() & 1) significand |= 0x7ff;
        if(next() & 1) significand &= ~0xffffffffffull;
        return IVP_U_Float80::from_bits(
            static_cast<uint16_t>(clamp_exponent(ends[next() % 8] + static_cast<int>(next() % 9) - 4) | random_sign()),
            significand);
    }
    switch(next() % 7)
    {
    case 0: return IVP_U_Float80::from_bits(random_sign(), 0);
    case 1: return IVP_U_Float80::from_bits(random_sign(), next() >> 1);
    case 2: return IVP_U_Float80::from_bits(static_cast<uint16_t>(0x7fff | random_sign()), 1ull << 63);
    case 3: return IVP_U_Float80::from_bits(static_cast<uint16_t>(0x7fff | random_sign()), next() | (3ull << 62));
    case 4: return IVP_U_Float80::from_bits(static_cast<uint16_t>(0x7fff | random_sign()), (next() >> 2) | (1ull << 63) | 1);
    case 5: return IVP_U_Float80::from_bits(static_cast<uint16_t>((1 + next() % 0x7ffe) | random_sign()), next() >> 1);
    default: return IVP_U_Float80::from_bits(random_sign(), next() | (1ull << 63));
    }
}

x87_float80_t raw(const IVP_U_Float80 &value)
{
    return x87_from_bits(value.get_sign_exponent(), value.get_significand());
}

bool same(const IVP_U_Float80 &value, x87_float80_t expected)
{
    return value.get_significand() == expected.sig && value.get_sign_exponent() == expected.se;
}

x87_state_t reference_status(x87_prec_t precision = X87_PREC_64, x87_round_t rounding = X87_ROUND_NEAREST)
{
    x87_state_t status;
    x87_state_init(&status, precision, rounding);
    return status;
}

int failures = 0;

void check(bool ok, const char *operation, const IVP_U_Float80 &a, const IVP_U_Float80 &b)
{
    if(ok) return;
    if(++failures <= 10)
        std::printf("%s mismatch: %04x:%016llx %04x:%016llx\n", operation, a.get_sign_exponent(),
            static_cast<unsigned long long>(a.get_significand()), b.get_sign_exponent(),
            static_cast<unsigned long long>(b.get_significand()));
}
} // namespace

// A volatile call target keeps MSVC whole-program optimization from
// substituting an internal SSE calling convention for the x86 ST0 return.
static float return_float(IVP_X87_Arithmetic &fp, const IVP_U_Float80 &value)
{
    return fp.store_float(value);
}

static double return_double(IVP_X87_Arithmetic &fp, const IVP_U_Float80 &value)
{
    return fp.store_double(value);
}

static float (*volatile store_float)(IVP_X87_Arithmetic &, const IVP_U_Float80 &) = return_float;
static double (*volatile store_double)(IVP_X87_Arithmetic &, const IVP_U_Float80 &) = return_double;

int main(int argc, char **argv)
{
    const int cases = argc > 1 ? std::atoi(argv[1]) : 400000;
#if IVP_X87_ARITHMETIC == IVP_X87_HARD
    // The host path needs the executing FPU at the same selection.
    const unsigned short saved_control = ivp_get_fpu_control_word();
    ivp_set_fpu_control_word(static_cast<unsigned short>((saved_control & ~0x0f00) | 0x033f));
    if(!x87_native_control_matches())
    {
        std::puts("HARD test requires the executing x87 at 64-bit nearest");
        ivp_set_fpu_control_word(saved_control);
        return 1;
    }
#endif
    IVP_X87_Arithmetic fp(IVP_X87_Arithmetic::PRECISION_64, IVP_X87_Arithmetic::ROUND_NEAREST);
    for(int i = 0; i < cases; ++i)
    {
        const IVP_U_Float80 a = operand(0);
        const IVP_U_Float80 b = operand(&a);
        x87_state_t status;

        const x87_float80_t x = raw(a), y = raw(b);
        status = reference_status();
        clear_flags(fp);
        check(same(fp.add(a, b), x87_state_add_slow(&status, x, y, 0)) && IVP_FLAGS_MATCH(fp, status), "add", a, b);
        status = reference_status();
        clear_flags(fp);
        check(same(fp.subtract(a, b), x87_state_add_slow(&status, x, y, 1)) && IVP_FLAGS_MATCH(fp, status), "subtract", a, b);
        status = reference_status();
        clear_flags(fp);
        check(same(fp.multiply(a, b), x87_state_mul_slow(&status, x, y)) && IVP_FLAGS_MATCH(fp, status), "multiply", a, b);
        status = reference_status();
        clear_flags(fp);
        check(same(fp.square(a), x87_state_mul_slow(&status, x, x)) && IVP_FLAGS_MATCH(fp, status), "square", a, a);
        status = reference_status();
        clear_flags(fp);
        check(same(fp.twice(a), x87_state_add_slow(&status, x, x, 0)) && IVP_FLAGS_MATCH(fp, status), "twice", a, a);
        status = reference_status();
        clear_flags(fp);
        check(same(fp.divide(a, b), x87_state_div_slow(&status, x, y)) && IVP_FLAGS_MATCH(fp, status), "divide", a, b);
        status = reference_status();
        clear_flags(fp);
        check(same(fp.square_root(a), x87_state_sqrt_slow(&status, x)) && IVP_FLAGS_MATCH(fp, status), "sqrt", a, a);

        status = reference_status();
        clear_flags(fp);
        const float narrow = store_float(fp, a);
        const unsigned narrow_flags = flags(fp);
        const float narrow_reference = x87_state_store_f32_slow(&status, x);
        uint32_t narrow_expected;
        memcpy(&narrow_expected, &narrow_reference, sizeof(narrow_expected));
#if IVP_X87_ARITHMETIC == IVP_X87_HARD && (defined(__i386__) || (defined(_MSC_VER) && defined(_M_IX86)))
        // The x86 scalar ABI reloads the stored result with FLD m32/m64.
        // A subnormal return adds DE; model that load rather than dropping DE
        // from every flag comparison. The x86-64 diagnostic ABI uses SSE.
        x87_state_load_f32_slow(&status, narrow_reference);
#endif
        uint32_t narrow_bits;
        memcpy(&narrow_bits, &narrow, sizeof(narrow_bits));
        check(narrow_bits == narrow_expected && narrow_flags == x87_state_get_exceptions(&status),
            "store_float", a, a);

        status = reference_status();
        clear_flags(fp);
        const double wide = store_double(fp, a);
        const unsigned wide_flags = flags(fp);
        const double wide_reference = x87_state_store_f64_slow(&status, x);
        uint64_t wide_expected;
        memcpy(&wide_expected, &wide_reference, sizeof(wide_expected));
#if IVP_X87_ARITHMETIC == IVP_X87_HARD && (defined(__i386__) || (defined(_MSC_VER) && defined(_M_IX86)))
        x87_state_load_f64_slow(&status, wide_reference);
#endif
        uint64_t wide_bits;
        memcpy(&wide_bits, &wide, sizeof(wide_bits));
        check(wide_bits == wide_expected && wide_flags == x87_state_get_exceptions(&status),
            "store_double", a, a);

        const uint32_t single_bits = static_cast<uint32_t>(next());
        float single;
        memcpy(&single, &single_bits, sizeof(single));
        status = reference_status();
        clear_flags(fp);
        check(same(fp.load(single), x87_state_load_f32_slow(&status, single))
            && IVP_FLAGS_MATCH(fp, status),
            "load(float)", a, a);

        const uint64_t double_bits = next();
        const uint32_t other_bits = static_cast<uint32_t>(double_bits);
        float other;
        memcpy(&other, &other_bits, sizeof(other));
        status = reference_status();
        const x87_float80_t left = x87_state_load_f32_slow(&status, single);
        const x87_float80_t right = x87_state_load_f32_slow(&status, other);
        const x87_float80_t product = x87_state_mul_slow(&status, left, right);
        clear_flags(fp);
        check(same(fp.multiply_float(single, other), product) && IVP_FLAGS_MATCH(fp, status),
            "multiply_float", IVP_U_Float80::from_bits(left.se, left.sig),
            IVP_U_Float80::from_bits(right.se, right.sig));

        double value;
        memcpy(&value, &double_bits, sizeof(value));
        status = reference_status();
        clear_flags(fp);
        check(same(fp.load(value), x87_state_load_f64_slow(&status, value))
            && IVP_FLAGS_MATCH(fp, status),
            "load(double)", a, a);
    }

    // Other precision and rounding selections do not take the fast path.
    IVP_X87_Arithmetic narrow_precision(IVP_X87_Arithmetic::PRECISION_53, IVP_X87_Arithmetic::ROUND_NEAREST);
    IVP_X87_Arithmetic upward(IVP_X87_Arithmetic::PRECISION_64, IVP_X87_Arithmetic::ROUND_UP);
    for(int i = 0; i < cases / 10; ++i)
    {
        const IVP_U_Float80 a = operand(0);
        const IVP_U_Float80 b = operand(&a);
        x87_state_t status = reference_status(X87_PREC_53);
        check(same(narrow_precision.add(a, b), x87_state_add_slow(&status, raw(a), raw(b), 0)), "add (53-bit)", a, b);
        status = reference_status(X87_PREC_64, X87_ROUND_UP);
        check(same(upward.multiply(a, b), x87_state_mul_slow(&status, raw(a), raw(b))), "multiply (upward)", a, b);
    }

#if IVP_X87_ARITHMETIC == IVP_X87_HARD
    clear_flags(fp);
    ivp_set_fpu_control_word(saved_control);
#endif
    std::printf("fast-path failures: %d\n", failures);
    return failures ? 1 : 0;
}

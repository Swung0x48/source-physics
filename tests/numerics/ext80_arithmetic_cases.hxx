#ifndef IVP_NUMERICS_EXT80_ARITHMETIC_CASES_INCLUDED
#define IVP_NUMERICS_EXT80_ARITHMETIC_CASES_INCLUDED

#include <libx87/x87.h>

static x87_state_t make_status(x87_prec_t precision)
{
    x87_state_t status;
    x87_state_init(&status, precision, X87_ROUND_NEAREST);
    return status;
}

static bool same(x87_float80_t first, x87_float80_t second)
{
    return first.se == second.se && first.sig == second.sig;
}

static int check_rounding(x87_prec_t precision)
{
    const unsigned bits = precision;
    x87_state_t status = make_status(precision);
    const x87_float80_t one = x87_from_i32(1);
    x87_float80_t increment = one;
    increment.se -= static_cast<uint16_t>(bits + 1);
    int failures = !same(x87_state_add(&status, one, increment), one);
    x87_state_set_rounding(&status, X87_ROUND_UP);
    x87_float80_t next = one;
    next.sig += UINT64_C(1) << (64 - bits);
    failures += !same(x87_state_add(&status, one, increment), next);
    x87_state_set_rounding(&status, X87_ROUND_DOWN);
    failures += !same(x87_state_add(&status, one, increment), one);
    x87_state_set_rounding(&status, X87_ROUND_TO_ZERO);
    failures += !same(x87_state_add(&status, one, increment), one);
    return failures;
}

static int check_conversions()
{
    const x87_ctx_t ctx = x87_ctx_default();
    uint64_t state = UINT64_C(0x23865a73a429bc17);
    int failures = 0;
    for(unsigned i = 0; i < 4096; ++i)
    {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        const uint32_t single = static_cast<uint32_t>(state);
        if((single & 0x7f800000) != 0x7f800000)
        {
            float input;
            memcpy(&input, &single, sizeof(input));
            const float output = x87_to_f32(ctx, x87_from_f32(input));
            failures += memcmp(&input, &output, sizeof(input)) != 0;
        }
        if((state & UINT64_C(0x7ff0000000000000)) != UINT64_C(0x7ff0000000000000))
        {
            double input;
            memcpy(&input, &state, sizeof(input));
            const double output = x87_to_f64(ctx, x87_from_f64(input));
            failures += memcmp(&input, &output, sizeof(input)) != 0;
        }
    }
    return failures;
}

static int check_special_values()
{
    x87_state_t status = make_status(X87_PREC_64);
    const x87_float80_t zero = x87_from_i32(0);
    const x87_float80_t one = x87_from_i32(1);
    const x87_float80_t infinity = x87_state_div(&status, one, zero);
    int failures = infinity.se != 0x7fff || infinity.sig != UINT64_C(0x8000000000000000);
    failures += (x87_state_get_exceptions(&status) & X87_EXC_DIVBYZERO) == 0;
    status = make_status(X87_PREC_64);
    const x87_float80_t nan = x87_state_div(&status, zero, zero);
    failures += (nan.se & 0x7fff) != 0x7fff || !(nan.sig & UINT64_C(0x7fffffffffffffff));
    failures += (x87_state_get_exceptions(&status) & X87_EXC_INVALID) == 0;
    failures += x87_state_compare(&status, nan, one, true) != X87_UNORDERED;
    status = make_status(X87_PREC_64);
    x87_float80_t largest = one;
    largest.se = 0x7ffe;
    largest.sig = UINT64_C(0xffffffffffffffff);
    failures += x87_state_store_f32(&status, largest) != x87_to_f32(x87_ctx_default(), infinity);
    failures += (x87_state_get_exceptions(&status) & X87_EXC_OVERFLOW) == 0;
    return failures;
}

static int ivp_check_ext80_arithmetic()
{
    int failures = check_conversions() + check_special_values();
    const x87_prec_t precisions[] = {X87_PREC_24, X87_PREC_53, X87_PREC_64};
    for(unsigned i = 0; i < 3; ++i)
    {
        const x87_prec_t precision = precisions[i];
        x87_state_t status = make_status(precision);
        failures += check_rounding(precision);
        const x87_float80_t one = x87_from_i32(1);
        const x87_float80_t two = x87_from_i32(2);
        const x87_float80_t four = x87_from_i32(4);
        const x87_float80_t zero = x87_from_i32(0);
        failures += !same(x87_state_add(&status, one, one), two);
        failures += !same(x87_state_sub(&status, two, one), one);
        failures += !same(x87_state_mul(&status, two, two), four);
        failures += !same(x87_state_div(&status, four, two), two);
        failures += !same(x87_state_sqrt(&status, four), two);
        bool outside = true;
        failures += !same(x87_state_sin(&status, zero, &outside), zero) || outside;
        failures += !same(x87_state_cos(&status, zero, &outside), one) || outside;
        failures += !same(x87_state_f2xm1(&status, zero), zero);
        failures += !same(x87_state_fyl2x(&status, two, two), two);
        const x87_float80_t third = x87_state_div(&status, one, x87_from_i32(3));
        const uint64_t expected = precision == X87_PREC_24 ? UINT64_C(0xaaaaab0000000000)
            : precision == X87_PREC_53 ? UINT64_C(0xaaaaaaaaaaaaa800)
            : UINT64_C(0xaaaaaaaaaaaaaaab);
        failures += third.se != 0x3ffd || third.sig != expected;
    }
    return failures;
}


#endif

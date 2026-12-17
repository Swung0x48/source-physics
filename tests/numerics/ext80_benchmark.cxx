#ifdef IVP_BENCHMARK_ARITHMETIC
#include <ivu_x87.hxx>
#else
#include <libx87/x87.h>
#endif
#include <chrono>
#include <cstdio>
#include <cstdlib>


int main(int argc, char **argv)
{
    const unsigned count = argc > 1 ? static_cast<unsigned>(std::strtoul(argv[1], 0, 10)) : 1000000;
    if(!count) return 2;
#ifdef IVP_BENCHMARK_ARITHMETIC
    IVP_X87_Arithmetic fp;
    IVP_U_Float80 value = fp.load(1);
    const IVP_U_Float80 increment = fp.divide(value, fp.load(1024));
#else
    const x87_ctx_t ctx = x87_ctx_default();
    x87_float80_t value = x87_from_i32(1);
    const x87_float80_t increment = x87_div(ctx, value, x87_from_i32(1024));
#endif
    const std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();
    for(unsigned i = 0; i < count; ++i)
    {
#ifdef IVP_BENCHMARK_ARITHMETIC
        value = fp.add(value, increment);
        value = fp.multiply(value, increment);
        value = fp.add(value, increment);
#else
        value = x87_add(ctx, value, increment);
        value = x87_mul(ctx, value, increment);
        value = x87_add(ctx, value, increment);
#endif
    }
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
#ifdef IVP_BENCHMARK_ARITHMETIC
    const unsigned exponent = value.get_sign_exponent();
    const unsigned long long significand = value.get_significand();
#else
    const unsigned exponent = value.se;
    const unsigned long long significand = value.sig;
#endif
    std::printf("operations=%u seconds=%.6f mop_per_second=%.3f checksum=%04x:%016llx\n",
        count * 3, seconds, count * 3 / seconds / 1000000.0,
        exponent, significand);
    return 0;
}

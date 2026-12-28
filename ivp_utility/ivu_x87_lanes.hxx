// Shared AVX2 + FMA primitives. Only call through a dispatched entry point.
#ifndef IVP_U_X87_LANES_INCLUDED
#define IVP_U_X87_LANES_INCLUDED
#include <immintrin.h>
#if defined(_MSC_VER) && !defined(__clang__)
#define IVP_X87_LANES_OP __forceinline
#define IVP_X87_ROW_FN __declspec(noinline)
#else
#define IVP_X87_LANES_OP inline __attribute__((target("avx2,fma"), always_inline))
#define IVP_X87_ROW_FN __attribute__((target("avx2,fma"), noinline))
#endif

namespace
{
typedef __m256d IVP_X87_Lanes; // not in a struct: MSVC would copy that by halves through memory
enum { IVP_X87_LANE_COUNT = 4 };
typedef __m256d IVP_X87_Lane_Mask;
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_all(double x) { return _mm256_set1_pd(x); }
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_load(const double *p) { return _mm256_loadu_pd(p); }
static IVP_X87_LANES_OP void lanes_save(double *p, IVP_X87_Lanes a) { _mm256_storeu_pd(p, a); }
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_add(IVP_X87_Lanes a, IVP_X87_Lanes b) { return _mm256_add_pd(a, b); }
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_sub(IVP_X87_Lanes a, IVP_X87_Lanes b) { return _mm256_sub_pd(a, b); }
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_mul(IVP_X87_Lanes a, IVP_X87_Lanes b) { return _mm256_mul_pd(a, b); }
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_min(IVP_X87_Lanes a, IVP_X87_Lanes b) { return _mm256_min_pd(a, b); }
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_abs(IVP_X87_Lanes a) { return _mm256_andnot_pd(_mm256_set1_pd(-0.0), a); }
// a * b - c, rounded once
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_fms(IVP_X87_Lanes a, IVP_X87_Lanes b, IVP_X87_Lanes c) { return _mm256_fmsub_pd(a, b, c); }
static IVP_X87_LANES_OP IVP_X87_Lane_Mask lanes_equal(IVP_X87_Lanes a, IVP_X87_Lanes b) { return _mm256_cmp_pd(a, b, _CMP_EQ_OQ); }
static IVP_X87_LANES_OP IVP_X87_Lane_Mask lanes_less_equal(IVP_X87_Lanes a, IVP_X87_Lanes b) { return _mm256_cmp_pd(a, b, _CMP_LE_OQ); }
static IVP_X87_LANES_OP IVP_X87_Lane_Mask lanes_and(IVP_X87_Lane_Mask a, IVP_X87_Lane_Mask b) { return _mm256_and_pd(a, b); }
static IVP_X87_LANES_OP IVP_X87_Lane_Mask lanes_or(IVP_X87_Lane_Mask a, IVP_X87_Lane_Mask b) { return _mm256_or_pd(a, b); }
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_select(IVP_X87_Lane_Mask m, IVP_X87_Lanes a, IVP_X87_Lanes b) { return _mm256_blendv_pd(b, a, m); }
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_power(IVP_X87_Lanes a) { return _mm256_and_pd(a, _mm256_castsi256_pd(_mm256_set1_epi64x(0x7ff0000000000000))); } // 2^exponent
static IVP_X87_LANES_OP unsigned lanes_bits(IVP_X87_Lane_Mask m) { return static_cast<unsigned>(_mm256_movemask_pd(m)); }
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_two_sum(IVP_X87_Lanes a, IVP_X87_Lanes b, IVP_X87_Lanes *rest)
{
    const IVP_X87_Lanes sum = lanes_add(a, b), part = lanes_sub(sum, a);
    *rest = lanes_add(lanes_sub(a, lanes_sub(sum, part)), lanes_sub(b, part));
    return sum;
}
// IVP_X87_Certified::load: 0, or 2^-190 ... below 2^121
static IVP_X87_LANES_OP IVP_X87_Lane_Mask lanes_loaded(IVP_X87_Lanes a)
{
    const IVP_X87_Lanes size = lanes_abs(a);
    return lanes_or(lanes_equal(a, lanes_all(0.0)),
        lanes_and(lanes_less_equal(lanes_all(6.372367644529809e-58), size),
            lanes_less_equal(size, lanes_all(2.6584559915698315e36))));
}
// IVP_X87_Certified::rounded: the error with the model's rounding of hi + lo
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_rounded(IVP_X87_Lanes hi, IVP_X87_Lanes lo, IVP_X87_Lanes error)
{
    return lanes_add(error, lanes_min(lanes_mul(lanes_all(1.0 / 18446744073709551616.0), lanes_abs(hi)),
        lanes_add(lanes_abs(lo), error)));
}
// IVP_X87_Certified::store_double
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_store(IVP_X87_Lanes hi, IVP_X87_Lanes lo, IVP_X87_Lanes error, IVP_X87_Lane_Mask *decided)
{
    IVP_X87_Lanes rest;
    const IVP_X87_Lanes sum = lanes_two_sum(hi, lo, &rest), value = lanes_select(lanes_equal(sum, hi), hi, sum),
        reach = lanes_mul(error, lanes_all(1.0 + 1.0 / 1048576.0));
    *decided = lanes_and(*decided, lanes_and(lanes_equal(lanes_add(value, lanes_add(rest, reach)), value),
        lanes_equal(lanes_add(value, lanes_sub(rest, reach)), value)));
    return value;
}

}
#endif

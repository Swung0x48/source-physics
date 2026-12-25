// The row operations of the solver (ivu_x87_certified.hxx) on several elements at a time: AVX2 with FMA, found when the
// program runs, or NEON. The formulas, the bounds and what is decided are those of IVP_X87_Certified, element by element;
// the rest of a product comes from a fused multiply-add, which gives the same number as Dekker's product. An element that
// is not decided is left to the model by itself.

#include <ivu_x87_certified.hxx>

#if IVP_ENABLE_X87_EMULATION

#if IVP_X87_CERTIFICATES && (defined(_M_X64) || defined(__x86_64__))
#define IVP_X87_ROWS_AVX2 1
#include <immintrin.h>
#include <stdlib.h>
#if defined(_MSC_VER) && !defined(__clang__)
#include <intrin.h>
#define IVP_X87_ROWS_TARGET
#else
#define IVP_X87_ROWS_TARGET __attribute__((target("avx2,fma")))
#endif
#elif IVP_X87_CERTIFICATES && (defined(__aarch64__) || defined(_M_ARM64))
#define IVP_X87_ROWS_NEON 1
#include <arm_neon.h>
#define IVP_X87_ROWS_TARGET
#endif

#if IVP_X87_ROWS_AVX2 || IVP_X87_ROWS_NEON
#if IVP_X87_ROWS_AVX2
typedef __m256d IVP_X87_Lanes; // not in a struct: MSVC would copy that by halves through memory
enum { IVP_X87_LANE_COUNT = 4 };
typedef __m256d IVP_X87_Lane_Mask;
#define IVP_X87_LANES_OP IVP_X87_ROWS_TARGET IVP_X87_FORCEINLINE
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_all(double x) { return _mm256_set1_pd(x); }
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_load(const double *p) { return _mm256_loadu_pd(p); }
static IVP_X87_LANES_OP void lanes_save(double *p, IVP_X87_Lanes a) { _mm256_storeu_pd(p, a); }
// the first `size` lanes, 1 to 3 of them, and 0 in the others
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_load_first(const double *p, int size)
{
    const __m256d first = _mm256_zextpd128_pd256(size == 1 ? _mm_load_sd(p) : _mm_loadu_pd(p));
    return size == 3 ? _mm256_insertf128_pd(first, _mm_load_sd(p + 2), 1) : first;
}
// Both halves are taken before the branches: MSVC may clear the upper halves of the registers ahead of a branch and use one
// after it again, and then all other code runs slowly.
static IVP_X87_LANES_OP void lanes_save_first(double *p, IVP_X87_Lanes a, int size)
{
    const __m128d low = _mm256_castpd256_pd128(a), high = _mm256_extractf128_pd(a, 1);
    if (size == 1) _mm_store_sd(p, low);
    else _mm_storeu_pd(p, low);
    if (size == 3) _mm_store_sd(p + 2, high);
}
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

static bool ivp_x87_find_lanes()
{
    if (getenv("IVP_X87_PORTABLE")) return false; // for tests: the forms of a processor without AVX2 and FMA
#if defined(_MSC_VER) && !defined(__clang__)
    int info[4];
    __cpuid(info, 0);
    if (info[0] < 7) return false;
    __cpuid(info, 1);
    const int needed = (1 << 12) | (1 << 27) | (1 << 28); // FMA, OSXSAVE, AVX
    if ((info[2] & needed) != needed || (_xgetbv(0) & 6) != 6) return false;
    __cpuidex(info, 7, 0);
    return (info[1] & (1 << 5)) != 0; // AVX2
#else
    return __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
#endif
}
extern const bool ivp_x87_processor_fuses = ivp_x87_find_lanes();
static bool ivp_x87_has_lanes() { return ivp_x87_processor_fuses; }
#else
typedef float64x2_t IVP_X87_Lanes;
enum { IVP_X87_LANE_COUNT = 2 };
typedef uint64x2_t IVP_X87_Lane_Mask;
#define IVP_X87_LANES_OP IVP_X87_FORCEINLINE
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_all(double x) { return vdupq_n_f64(x); }
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_load(const double *p) { return vld1q_f64(p); }
static IVP_X87_LANES_OP void lanes_save(double *p, IVP_X87_Lanes a) { vst1q_f64(p, a); }
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_load_first(const double *p, int) { return vcombine_f64(vld1_f64(p), vdup_n_f64(0.0)); } // one of two
static IVP_X87_LANES_OP void lanes_save_first(double *p, IVP_X87_Lanes a, int) { vst1_f64(p, vget_low_f64(a)); }
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_add(IVP_X87_Lanes a, IVP_X87_Lanes b) { return vaddq_f64(a, b); }
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_sub(IVP_X87_Lanes a, IVP_X87_Lanes b) { return vsubq_f64(a, b); }
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_mul(IVP_X87_Lanes a, IVP_X87_Lanes b) { return vmulq_f64(a, b); }
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_min(IVP_X87_Lanes a, IVP_X87_Lanes b) { return vminq_f64(a, b); }
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_abs(IVP_X87_Lanes a) { return vabsq_f64(a); }
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_fms(IVP_X87_Lanes a, IVP_X87_Lanes b, IVP_X87_Lanes c) { return vfmaq_f64(vnegq_f64(c), a, b); }
static IVP_X87_LANES_OP IVP_X87_Lane_Mask lanes_equal(IVP_X87_Lanes a, IVP_X87_Lanes b) { return vceqq_f64(a, b); }
static IVP_X87_LANES_OP IVP_X87_Lane_Mask lanes_less_equal(IVP_X87_Lanes a, IVP_X87_Lanes b) { return vcleq_f64(a, b); }
static IVP_X87_LANES_OP IVP_X87_Lane_Mask lanes_and(IVP_X87_Lane_Mask a, IVP_X87_Lane_Mask b) { return vandq_u64(a, b); }
static IVP_X87_LANES_OP IVP_X87_Lane_Mask lanes_or(IVP_X87_Lane_Mask a, IVP_X87_Lane_Mask b) { return vorrq_u64(a, b); }
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_select(IVP_X87_Lane_Mask m, IVP_X87_Lanes a, IVP_X87_Lanes b) { return vbslq_f64(m, a, b); }
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_power(IVP_X87_Lanes a) { return vreinterpretq_f64_u64(vandq_u64(vreinterpretq_u64_f64(a), vdupq_n_u64(0x7ff0000000000000))); }
static IVP_X87_LANES_OP unsigned lanes_bits(IVP_X87_Lane_Mask m) { return static_cast<unsigned>((vgetq_lane_u64(m, 0) & 1) | (vgetq_lane_u64(m, 1) & 2)); }
static bool ivp_x87_has_lanes() { return true; }
#endif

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

struct IVP_X87_Row_Multiple
{
    IVP_X87_Lanes factor;
    IVP_X87_LANES_OP IVP_X87_Lanes operator()(IVP_X87_Lanes from, IVP_X87_Lanes to, IVP_X87_Lane_Mask *decided) const
    {
        const IVP_X87_Lanes product = lanes_mul(factor, from), rest = lanes_fms(factor, from, product);
        const IVP_X87_Lanes error = lanes_rounded(product, rest, lanes_all(0.0));
        IVP_X87_Lanes sum_rest;
        const IVP_X87_Lanes sum = lanes_two_sum(product, to, &sum_rest), lo = lanes_add(sum_rest, rest);
        *decided = lanes_and(lanes_loaded(from), lanes_loaded(to));
        return lanes_store(sum, lo, lanes_rounded(sum, lo, error), decided);
    }
};
// IVP_X87_Certified::multiply_exactly, then add(IVP_X87_Sum, double)
struct IVP_X87_Row_Elimination
{
    IVP_X87_Lanes factor;
    IVP_X87_LANES_OP IVP_X87_Lanes operator()(IVP_X87_Lanes from, IVP_X87_Lanes to, IVP_X87_Lane_Mask *decided) const
    {
        const IVP_X87_Lanes product = lanes_mul(factor, from), rest = lanes_fms(factor, from, product), power = lanes_power(product);
        const IVP_X87_Lane_Mask below = lanes_and(lanes_equal(lanes_abs(product), power), lanes_less_equal(lanes_mul(product, rest), lanes_all(0.0)));
        const IVP_X87_Lanes step = lanes_mul(power, lanes_select(below, lanes_all(1.5 / 4096), lanes_all(1.5 / 2048)));
        const IVP_X87_Lanes product_rest = lanes_sub(lanes_add(rest, step), step);
        IVP_X87_Lanes sum_rest, last;
        const IVP_X87_Lanes sum = lanes_two_sum(product, to, &sum_rest), lo = lanes_two_sum(sum_rest, product_rest, &last);
        const IVP_X87_Lanes grid_step = lanes_mul(sum, lanes_all(1.0 / 1024.0)), grid = lanes_sub(lanes_add(lo, grid_step), grid_step);
        *decided = lanes_and(lanes_loaded(from), lanes_loaded(to));
        return lanes_store(sum, lo, lanes_rounded(sum, lanes_sub(lo, grid), lanes_abs(last)), decided);
    }
};
struct IVP_X87_Row_Reciprocal // hi, normalized, is at least 2^-121: no product vanishes
{
    IVP_X87_Lanes hi, lo, error;
    IVP_X87_LANES_OP IVP_X87_Lanes operator()(IVP_X87_Lanes from, IVP_X87_Lanes, IVP_X87_Lane_Mask *decided) const
    {
        const IVP_X87_Lanes product = lanes_mul(hi, from), rest = lanes_add(lanes_fms(hi, from, product), lanes_mul(lo, from));
        *decided = lanes_loaded(from);
        return lanes_store(product, rest, lanes_rounded(product, rest, lanes_mul(error, lanes_abs(from))), decided);
    }
};

// The elements of a group that has some undecided, or that is counted or checked: value[k] where bit k of `decided` is set;
// element(from, to) is the sequence of one element, for the others.
template <class Element>
static IVP_X87_NOINLINE void ivp_x87_finish_group(const char *place, double *to, const double *old_from, const double *old_to,
    const double *value, unsigned decided, int size, const Element &element)
{
    for (int k = 0; k < size; ++k)
    {
        const bool good = (decided >> k & 1) != 0;
        const auto sequence = element(old_from[k], old_to[k]);
        ivp_x87_certificate_seen<double>(place, sequence, value[k], good);
        to[k] = good ? value[k] : ivp_x87_evaluate_undecided<double>(place, sequence);
    }
}
// to[i] = operation(from[i], to[i])
template <class Operation, class Element>
static IVP_X87_LANES_OP void ivp_x87_run_row(const char *place, double *to, const double *from, int size, const Operation &operation, const Element &element)
{
    const int COUNT = IVP_X87_LANE_COUNT;
    const unsigned all = IVP_X87_CERTIFICATES >= IVP_X87_CERTIFICATES_COUNT ? ~0u : (1u << COUNT) - 1; // ~0u: none is
    IVP_X87_Lane_Mask mask;
    int i = 0;
    for (; i + COUNT <= size; i += COUNT)
    {
        const IVP_X87_Lanes a = lanes_load(from + i), b = lanes_load(to + i), value = operation(a, b, &mask);
        const unsigned decided = lanes_bits(mask);
        if (decided == all)
        {
            lanes_save(to + i, value);
            continue;
        }
        double old_from[COUNT], old_to[COUNT], result[COUNT];
        lanes_save(old_from, a);
        lanes_save(old_to, b);
        lanes_save(result, value);
        ivp_x87_finish_group(place, to + i, old_from, old_to, result, decided, COUNT, element);
    }
    if (i < size) // the places beyond the row are 0, which is decided
    {
        const int left = size - i;
        const IVP_X87_Lanes a = lanes_load_first(from + i, left), b = lanes_load_first(to + i, left), value = operation(a, b, &mask);
        const unsigned decided = lanes_bits(mask);
        if (decided == all)
        {
            lanes_save_first(to + i, value, left);
            return;
        }
        double old_from[COUNT], old_to[COUNT], result[COUNT];
        lanes_save(old_from, a);
        lanes_save(old_to, b);
        lanes_save(result, value);
        ivp_x87_finish_group(place, to + i, old_from, old_to, result, decided, left, element);
    }
}

template <class Operation>
static IVP_X87_ROWS_TARGET void ivp_x87_add_multiple_row_lanes(const char *place, double *to, const double *from, double factor, int size)
{
    const Operation operation = {lanes_all(factor)};
    ivp_x87_run_row(place, to, from, size, operation, [factor](double a, double b) {
        return [=](auto &fp, double &result) { result = fp.store_double(fp.add(fp.multiply(fp.load(factor), fp.load(a)), fp.load(b))); };
    });
}
static IVP_X87_ROWS_TARGET void ivp_x87_multiply_row_lanes(double *row, const IVP_X87_Pair &reciprocal, double divisor, int size)
{
    const IVP_X87_Row_Reciprocal operation = {lanes_all(reciprocal.hi), lanes_all(reciprocal.lo),
        lanes_all(reciprocal.error)};
    ivp_x87_run_row("row times reciprocal, lanes", row, row, size, operation, [divisor](double a, double) {
        return [=](auto &fp, double &result) { result = fp.store_double(fp.multiply(fp.divide(fp.load(1.0), fp.load(divisor)), fp.load(a))); };
    });
}
#endif

#if IVP_X87_ROWS_AVX2
// Points and matrices: one lane an axis, the fourth unused. Each function returns whether every axis is decided; what it
// writes is no result otherwise. The bounds count half a unit of the model for every rounding; the 1.01 covers the low
// parts, left out of the sizes, and the roundings of the low parts themselves, 2^-104 of the same numbers.
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_three(const double *p) { return _mm256_maskload_pd(p, _mm256_set_epi64x(0, -1, -1, -1)); }
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_three(const float *p) { return _mm256_cvtps_pd(_mm_maskload_ps(p, _mm_set_epi32(0, -1, -1, -1))); }
static IVP_X87_LANES_OP void lanes_save_three(double *p, IVP_X87_Lanes a) { _mm256_maskstore_pd(p, _mm256_set_epi64x(0, -1, -1, -1), a); }
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_negate(IVP_X87_Lanes a) { return _mm256_xor_pd(a, lanes_all(-0.0)); }
static IVP_X87_LANES_OP bool lanes_decided(IVP_X87_Lane_Mask decided) { return (lanes_bits(decided) & 7) == 7; }
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_yzx(IVP_X87_Lanes a) { return _mm256_permute4x64_pd(a, 0xc9); }
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_zxy(IVP_X87_Lanes a) { return _mm256_permute4x64_pd(a, 0xd2); }
// a float is loaded as it is: an infinity or a NaN leaves its sums undecided
static IVP_X87_LANES_OP IVP_X87_Lane_Mask lanes_loaded_as(const double *, IVP_X87_Lanes a) { return lanes_loaded(a); }
static IVP_X87_LANES_OP IVP_X87_Lane_Mask lanes_loaded_as(const float *, IVP_X87_Lanes) { return lanes_equal(lanes_all(0.0), lanes_all(0.0)); }

static IVP_X87_LANES_OP void lanes_transpose(IVP_X87_Lanes row0, IVP_X87_Lanes row1, IVP_X87_Lanes row2, IVP_X87_Lanes column[3])
{
    const IVP_X87_Lanes none = lanes_all(0.0);
    const IVP_X87_Lanes low01 = _mm256_unpacklo_pd(row0, row1), high01 = _mm256_unpackhi_pd(row0, row1),
        low2 = _mm256_unpacklo_pd(row2, none), high2 = _mm256_unpackhi_pd(row2, none);
    column[0] = _mm256_permute2f128_pd(low01, low2, 0x20);
    column[1] = _mm256_permute2f128_pd(high01, high2, 0x20);
    column[2] = _mm256_permute2f128_pd(low01, low2, 0x31);
}
static IVP_X87_LANES_OP void lanes_columns(const double *const rows[3], IVP_X87_Lanes column[3])
{
    lanes_transpose(lanes_three(rows[0]), lanes_three(rows[1]), lanes_three(rows[2]), column);
}
// A sum of three products, its low part and its bound, for whatever order the model adds them in: no partial sum is
// larger than the products together.
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_dot(const IVP_X87_Lanes a[3], const IVP_X87_Lanes b[3], IVP_X87_Lanes *low, IVP_X87_Lanes *error)
{
    const IVP_X87_Lanes product0 = lanes_mul(a[0], b[0]), product1 = lanes_mul(a[1], b[1]), product2 = lanes_mul(a[2], b[2]);
    IVP_X87_Lanes part_rest, sum_rest;
    const IVP_X87_Lanes part = lanes_two_sum(product0, product1, &part_rest), sum = lanes_two_sum(part, product2, &sum_rest);
    *low = lanes_add(lanes_add(lanes_add(lanes_fms(a[0], b[0], product0), lanes_fms(a[1], b[1], product1)), part_rest),
        lanes_add(lanes_fms(a[2], b[2], product2), sum_rest));
    const IVP_X87_Lanes size = lanes_add(lanes_add(lanes_abs(product0), lanes_abs(product1)), lanes_abs(product2));
    *error = lanes_mul(lanes_all(1.01 / 18446744073709551616.0), lanes_add(lanes_add(size, size), lanes_abs(sum)));
    return sum;
}
// IVP_X87_Certified::store_float, with a store as a double before it covered too
static IVP_X87_LANES_OP __m128 lanes_store_float(IVP_X87_Lanes hi, IVP_X87_Lanes lo, IVP_X87_Lanes error, IVP_X87_Lane_Mask *decided)
{
    // hi alone is the model's number, ties included, if there is nothing beside it
    const IVP_X87_Lanes size = lanes_abs(hi), beside = lanes_add(lanes_abs(lo), error),
        slack = _mm256_andnot_pd(lanes_equal(beside, lanes_all(0.0)),
            lanes_add(lanes_mul(beside, lanes_all(1.0 + 1.0 / 1048576.0)), lanes_mul(size, lanes_all(1.0 / 2251799813685248.0))));
    const __m128 low = _mm256_cvtpd_ps(lanes_sub(hi, slack)), high = _mm256_cvtpd_ps(lanes_add(hi, slack));
    *decided = lanes_and(*decided, lanes_and(lanes_less_equal(slack, size),
        _mm256_castsi256_pd(_mm256_cvtepi32_epi64(_mm_castps_si128(_mm_cmpeq_ps(low, high))))));
    return _mm256_cvtpd_ps(hi);
}
static IVP_X87_LANES_OP bool lanes_finish(double *out, IVP_X87_Lanes hi, IVP_X87_Lanes lo, IVP_X87_Lanes error, IVP_X87_Lane_Mask decided)
{
    lanes_save_three(out, lanes_store(hi, lo, error, &decided));
    return lanes_decided(decided);
}
static IVP_X87_LANES_OP bool lanes_finish(float *out, IVP_X87_Lanes hi, IVP_X87_Lanes lo, IVP_X87_Lanes error, IVP_X87_Lane_Mask decided)
{
    _mm_maskstore_ps(out, _mm_set_epi32(0, -1, -1, -1), lanes_store_float(hi, lo, error, &decided));
    return lanes_decided(decided);
}

template <class T>
static IVP_X87_LANES_OP bool lanes_direction(const double *const rows[3], bool inverse, const T *point, T *out)
{
    const IVP_X87_Lanes at = lanes_three(point);
    const IVP_X87_Lanes factor[3] = {_mm256_permute4x64_pd(at, 0x00), _mm256_permute4x64_pd(at, 0x55), _mm256_permute4x64_pd(at, 0xaa)};
    IVP_X87_Lanes column[3], low, error;
    if (inverse)
        for (int i = 0; i < 3; ++i) column[i] = lanes_three(rows[i]);
    else
        lanes_columns(rows, column);
    const IVP_X87_Lane_Mask decided = lanes_and(lanes_and(lanes_loaded(column[0]), lanes_loaded(column[1])),
        lanes_and(lanes_loaded(column[2]), lanes_loaded_as(point, at)));
    const IVP_X87_Lanes sum = lanes_dot(column, factor, &low, &error);
    return lanes_finish(out, sum, low, error, decided);
}
IVP_X87_ROWS_TARGET bool ivp_x87_direction_lanes(const double *const rows[3], bool inverse, const double *point, double *out)
{
    return lanes_direction(rows, inverse, point, out);
}
IVP_X87_ROWS_TARGET bool ivp_x87_direction_lanes(const double *const rows[3], bool inverse, const float *point, float *out)
{
    return lanes_direction(rows, inverse, point, out);
}

// out[i] = the sum of factors[i][k] * rows[k]; a bit for every row of `out` that is decided
IVP_X87_ROWS_TARGET unsigned ivp_x87_matrix_product_lanes(const double factors[3][3], const double *const rows[3], bool transposed, double out[3][3])
{
    IVP_X87_Lanes column[3];
    if (transposed)
        lanes_columns(rows, column);
    else
        for (int i = 0; i < 3; ++i) column[i] = lanes_three(rows[i]);
    const IVP_X87_Lane_Mask loaded = lanes_and(lanes_and(lanes_loaded(column[0]), lanes_loaded(column[1])), lanes_loaded(column[2]));
    unsigned decided = 0;
    for (int i = 0; i < 3; ++i)
    {
        IVP_X87_Lanes low, error;
        const IVP_X87_Lanes factor[3] = {lanes_all(factors[i][0]), lanes_all(factors[i][1]), lanes_all(factors[i][2])};
        const IVP_X87_Lanes sum = lanes_dot(column, factor, &low, &error);
        decided |= static_cast<unsigned>(lanes_finish(out[i], sum, low, error, lanes_and(loaded, lanes_loaded(lanes_three(factors[i]))))) << i;
    }
    return decided;
}

// The sum of the products of the rows and point - origin, the offsets rounded once each.
template <class In, class Out>
static IVP_X87_LANES_OP bool lanes_inverse_position(const double *const rows[3], const double *origin, const In *point, Out *out)
{
    const IVP_X87_Lanes at = lanes_three(point), from = lanes_three(origin);
    IVP_X87_Lane_Mask decided = lanes_and(lanes_loaded_as(point, at), lanes_loaded(from));
    IVP_X87_Lanes offset_rest;
    const IVP_X87_Lanes offset = lanes_two_sum(at, lanes_negate(from), &offset_rest),
        offset_error = lanes_min(lanes_mul(lanes_all(1.0 / 18446744073709551616.0), lanes_abs(offset)), lanes_abs(offset_rest));
    const IVP_X87_Lanes hi[3] = {_mm256_permute4x64_pd(offset, 0x00), _mm256_permute4x64_pd(offset, 0x55), _mm256_permute4x64_pd(offset, 0xaa)};
    const IVP_X87_Lanes lo[3] = {_mm256_permute4x64_pd(offset_rest, 0x00), _mm256_permute4x64_pd(offset_rest, 0x55), _mm256_permute4x64_pd(offset_rest, 0xaa)};
    const IVP_X87_Lanes off[3] = {_mm256_permute4x64_pd(offset_error, 0x00), _mm256_permute4x64_pd(offset_error, 0x55), _mm256_permute4x64_pd(offset_error, 0xaa)};
    IVP_X87_Lanes row[3], low, error;
    for (int i = 0; i < 3; ++i)
    {
        row[i] = lanes_three(rows[i]);
        decided = lanes_and(decided, lanes_loaded(row[i]));
    }
    const IVP_X87_Lanes sum = lanes_dot(row, hi, &low, &error);
    low = lanes_add(low, lanes_add(lanes_add(lanes_mul(row[0], lo[0]), lanes_mul(row[1], lo[1])), lanes_mul(row[2], lo[2])));
    error = lanes_add(error, lanes_add(lanes_add(lanes_mul(lanes_abs(row[0]), off[0]), lanes_mul(lanes_abs(row[1]), off[1])),
        lanes_mul(lanes_abs(row[2]), off[2])));
    return lanes_finish(out, sum, low, error, decided);
}
IVP_X87_ROWS_TARGET bool ivp_x87_inverse_position_lanes(const double *const rows[3], const double *origin, const double *point, double *out)
{
    return lanes_inverse_position(rows, origin, point, out);
}
IVP_X87_ROWS_TARGET bool ivp_x87_inverse_position_lanes(const double *const rows[3], const double *origin, const double *point, float *out)
{
    return lanes_inverse_position(rows, origin, point, out);
}
IVP_X87_ROWS_TARGET bool ivp_x87_inverse_position_lanes(const double *const rows[3], const double *origin, const float *point, double *out)
{
    return lanes_inverse_position(rows, origin, point, out);
}

IVP_X87_ROWS_TARGET bool ivp_x87_inverse_position_lanes(const double *const rows[3], const double *origin, const float *point, float *out)
{
    return lanes_inverse_position(rows, origin, point, out);
}

// Numbers of IVP_X87_Certified, one in every lane, as hi, lo and error (not a struct, see IVP_X87_Lanes).
// The lanes of `spill` are stored as doubles by the model here and loaded again.
static IVP_X87_LANES_OP void lanes_spill(IVP_X87_Lanes &hi, IVP_X87_Lanes &lo, IVP_X87_Lanes &error, IVP_X87_Lane_Mask spill, IVP_X87_Lane_Mask *decided)
{
    IVP_X87_Lane_Mask stored = _mm256_castsi256_pd(_mm256_set1_epi64x(-1));
    const IVP_X87_Lanes whole = lanes_store(hi, lo, error, &stored);
    *decided = _mm256_andnot_pd(_mm256_andnot_pd(stored, spill), *decided);
    hi = lanes_select(spill, whole, hi);
    lo = _mm256_andnot_pd(spill, lo);
    error = _mm256_andnot_pd(spill, error);
}
// The product as the model rounds it to 64 bits: hi + rest is exact, 1.5 * 2^52 units of the last of the 64 bits added to
// the rest round it to them, ties to even as in hi. Only where hi is a power of two may the product be below it, with
// units of half the size: there the rest stays, and is its own bound.
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_multiply(IVP_X87_Lanes a, IVP_X87_Lanes b, IVP_X87_Lanes *lo, IVP_X87_Lanes *error)
{
    const IVP_X87_Lanes product = lanes_mul(a, b), rest = lanes_fms(a, b, product), power = lanes_power(product),
        round = lanes_mul(power, lanes_all(1.5 / 2048.0)), rounded = lanes_sub(lanes_add(rest, round), round);
    const IVP_X87_Lane_Mask edge = lanes_equal(lanes_abs(product), power);
    *lo = lanes_select(edge, rest, rounded);
    *error = lanes_and(edge, lanes_abs(rest));
    return product;
}
// What the sum of two such numbers has beside its hi, `rest` being that of the two hi. The model's rounding is bounded as in
// IVP_X87_Certified::rounded_sum: a sum of doubles that fits 64 bits has none.
static IVP_X87_LANES_OP void lanes_sum_rest(IVP_X87_Lanes sum, IVP_X87_Lanes rest, IVP_X87_Lanes &lo, IVP_X87_Lanes &error)
{
    const IVP_X87_Lanes step = lanes_mul(sum, lanes_all(1.0 / 1024.0));
    lo = lanes_add(rest, lo);
    error = lanes_rounded(sum, lanes_sub(lo, lanes_sub(lanes_add(lo, step), step)), error);
}

// ((row0 * x + row1 * y) + row2 * z) + origin, where the first two axes store the first product and the first sum as
// doubles, and the first axis its third sum too if `first_sum` is set.
IVP_X87_ROWS_TARGET bool ivp_x87_position_lanes(const double *const rows[3], const double *origin, const double *point, bool first_sum, double *out)
{
    const __m256i first = _mm256_set_epi64x(0, 0, 0, -1), two = _mm256_set_epi64x(0, 0, -1, -1);
    IVP_X87_Lanes column[3];
    lanes_columns(rows, column);
    const IVP_X87_Lanes at = lanes_three(point), to = lanes_three(origin);
    IVP_X87_Lane_Mask decided = lanes_and(lanes_and(lanes_loaded(column[0]), lanes_loaded(column[1])),
        lanes_and(lanes_loaded(column[2]), lanes_and(lanes_loaded(at), lanes_loaded(to))));
    IVP_X87_Lanes lo, error, product_lo, product_error, rest;
    IVP_X87_Lanes sum = lanes_multiply(column[0], _mm256_permute4x64_pd(at, 0x00), &lo, &error);
    lanes_spill(sum, lo, error, _mm256_castsi256_pd(two), &decided);
    IVP_X87_Lanes product = lanes_multiply(column[1], _mm256_permute4x64_pd(at, 0x55), &product_lo, &product_error);
    sum = lanes_two_sum(product, sum, &rest);
    lo = lanes_add(lo, product_lo);
    error = lanes_add(error, product_error);
    lanes_sum_rest(sum, rest, lo, error);
    lanes_spill(sum, lo, error, _mm256_castsi256_pd(two), &decided);
    product = lanes_multiply(column[2], _mm256_permute4x64_pd(at, 0xaa), &product_lo, &product_error);
    sum = lanes_two_sum(product, sum, &rest);
    lo = lanes_add(lo, product_lo);
    error = lanes_add(error, product_error);
    lanes_sum_rest(sum, rest, lo, error);
    if (first_sum) lanes_spill(sum, lo, error, _mm256_castsi256_pd(first), &decided);
    sum = lanes_two_sum(sum, to, &rest);
    lanes_sum_rest(sum, rest, lo, error);
    return lanes_finish(out, sum, lo, error, decided);
}

// a * b - c * d
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_products_difference(IVP_X87_Lanes a, IVP_X87_Lanes b, IVP_X87_Lanes c, IVP_X87_Lanes d, IVP_X87_Lanes *low, IVP_X87_Lanes *bound)
{
    IVP_X87_Lanes lo, error, minus_lo, minus_error, rest;
    const IVP_X87_Lanes plus = lanes_multiply(a, b, &lo, &error), minus = lanes_multiply(lanes_negate(c), d, &minus_lo, &minus_error),
        difference = lanes_two_sum(plus, minus, &rest);
    lo = lanes_add(lo, minus_lo);
    error = lanes_add(error, minus_error);
    lanes_sum_rest(difference, rest, lo, error);
    *low = lo;
    *bound = error;
    return difference;
}
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_cross(IVP_X87_Lanes a, IVP_X87_Lanes b, IVP_X87_Lanes *low, IVP_X87_Lanes *bound)
{
    return lanes_products_difference(lanes_yzx(a), lanes_zxy(b), lanes_zxy(a), lanes_yzx(b), low, bound);
}
IVP_X87_ROWS_TARGET bool ivp_x87_cross_product_lanes(const double *a, const double *b, double *out)
{
    const IVP_X87_Lanes first = lanes_three(a), second = lanes_three(b);
    IVP_X87_Lanes lo, error;
    const IVP_X87_Lanes product = lanes_cross(first, second, &lo, &error);
    return lanes_finish(out, product, lo, error, lanes_and(lanes_loaded(first), lanes_loaded(second)));
}
// a - b, if it is a double
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_exact_difference(IVP_X87_Lanes a, IVP_X87_Lanes b, IVP_X87_Lane_Mask *decided)
{
    IVP_X87_Lanes rest;
    const IVP_X87_Lanes difference = lanes_two_sum(a, lanes_negate(b), &rest);
    *decided = lanes_and(*decided, lanes_equal(rest, lanes_all(0.0)));
    return difference;
}
// (p1 - p0) x (p2 - p0)
IVP_X87_ROWS_TARGET bool ivp_x87_triangle_normal_lanes(const float *p0, const float *p1, const float *p2, double *out)
{
    const IVP_X87_Lanes from = lanes_three(p0);
    IVP_X87_Lane_Mask decided = lanes_equal(from, from);
    const IVP_X87_Lanes first = lanes_exact_difference(lanes_three(p1), from, &decided), second = lanes_exact_difference(lanes_three(p2), from, &decided);
    IVP_X87_Lanes lo, error;
    const IVP_X87_Lanes product = lanes_cross(first, second, &lo, &error);
    return lanes_finish(out, product, lo, error, decided);
}

// by * (time - since) + start
template <class By, class Start, class Out>
static IVP_X87_LANES_OP bool lanes_multiple(const By *by, double time, double since, const Start *start, Out *out)
{
    const IVP_X87_Lanes from = lanes_three(by), to = lanes_three(start), now = lanes_all(time), then = lanes_all(since);
    IVP_X87_Lane_Mask decided = lanes_and(lanes_and(lanes_loaded(now), lanes_loaded(then)), lanes_and(lanes_loaded_as(by, from), lanes_loaded_as(start, to)));
    const IVP_X87_Lanes factor = lanes_exact_difference(now, then, &decided);
    IVP_X87_Lanes lo, error, rest;
    const IVP_X87_Lanes product = lanes_multiply(from, factor, &lo, &error), sum = lanes_two_sum(product, to, &rest);
    lanes_sum_rest(sum, rest, lo, error);
    return lanes_finish(out, sum, lo, error, decided);
}
IVP_X87_ROWS_TARGET bool ivp_x87_multiple_lanes(const double *by, double time, double since, const double *start, double *out)
{
    return lanes_multiple(by, time, since, start, out);
}
IVP_X87_ROWS_TARGET bool ivp_x87_multiple_lanes(const float *by, double time, double since, const double *start, double *out)
{
    return lanes_multiple(by, time, since, start, out);
}
IVP_X87_ROWS_TARGET bool ivp_x87_multiple_lanes(const float *by, double time, double since, const float *start, float *out)
{
    return lanes_multiple(by, time, since, start, out);
}

// IVP_Compact_Ledge_Solver::calc_unscaled_s_val_K_space: -(p1 - p0) * (p0 - point) and (p1 - p0) * (p1 - point), the
// latter's offsets stored as doubles.
IVP_X87_ROWS_TARGET bool ivp_x87_s_values_lanes(const float *p0, const float *p1, const double *point, float *out)
{
    const IVP_X87_Lanes start = lanes_three(p0), end = lanes_three(p1), at = lanes_three(point), minus = lanes_negate(at);
    IVP_X87_Lane_Mask decided = lanes_loaded(at);
    const IVP_X87_Lanes edge = lanes_exact_difference(end, start, &decided);
    IVP_X87_Lanes start_lo, end_lo, rest0, rest1;
    const IVP_X87_Lanes from_start = lanes_two_sum(start, minus, &start_lo), end_hi = lanes_two_sum(end, minus, &end_lo),
        from_end = lanes_store(end_hi, end_lo, lanes_rounded(end_hi, end_lo, lanes_all(0.0)), &decided);
    IVP_X87_Lanes a_lo, b_lo, a_error, b_error;
    const IVP_X87_Lanes a = lanes_multiply(edge, from_start, &a_lo, &a_error), b = lanes_multiply(edge, from_end, &b_lo, &b_error);
    // an offset that is no double: the roundings of it, of its product and of the rest above
    const IVP_X87_Lane_Mask whole = lanes_equal(start_lo, lanes_all(0.0));
    a_lo = lanes_add(a_lo, lanes_mul(edge, start_lo));
    a_error = lanes_select(whole, a_error, lanes_add(a_error, lanes_mul(lanes_abs(a), lanes_all(3.03 / 18446744073709551616.0))));
    // the x, the y and the z of both in the lanes 0 and 1
    const IVP_X87_Lanes x = _mm256_unpacklo_pd(a, b), y = _mm256_unpackhi_pd(a, b), z = _mm256_permute2f128_pd(x, x, 0x11),
        x_lo = _mm256_unpacklo_pd(a_lo, b_lo), y_lo = _mm256_unpackhi_pd(a_lo, b_lo), z_lo = _mm256_permute2f128_pd(x_lo, x_lo, 0x11),
        x_error = _mm256_unpacklo_pd(a_error, b_error), y_error = _mm256_unpackhi_pd(a_error, b_error), z_error = _mm256_permute2f128_pd(x_error, x_error, 0x11);
    IVP_X87_Lanes sum = lanes_two_sum(z, y, &rest0), lo = lanes_add(z_lo, y_lo), error = lanes_add(z_error, y_error);
    lanes_sum_rest(sum, rest0, lo, error);
    sum = lanes_two_sum(sum, x, &rest1);
    lo = lanes_add(lo, x_lo);
    error = lanes_add(error, x_error);
    lanes_sum_rest(sum, rest1, lo, error);
    IVP_X87_Lane_Mask stored = lanes_equal(at, at);
    const __m128 values = _mm_xor_ps(lanes_store_float(sum, lo, error, &stored), _mm_set_ps(0.0f, 0.0f, 0.0f, -0.0f));
    _mm_storel_pi(reinterpret_cast<__m64 *>(out), values);
    return ((lanes_bits(decided) & (lanes_bits(stored) | 4)) & 7) == 7;
}

// (a[0] * b[0] + a[1] * b[1]) + a[2] * b[2]
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_ordered_dot(const IVP_X87_Lanes a[3], const IVP_X87_Lanes b[3], IVP_X87_Lanes *low, IVP_X87_Lanes *bound)
{
    IVP_X87_Lanes lo, error, next_lo, next_error, rest;
    IVP_X87_Lanes sum = lanes_multiply(a[0], b[0], &lo, &error);
    for (int i = 1; i < 3; ++i)
    {
        sum = lanes_two_sum(sum, lanes_multiply(a[i], b[i], &next_lo, &next_error), &rest);
        lo = lanes_add(lo, next_lo);
        error = lanes_add(error, next_error);
        lanes_sum_rest(sum, rest, lo, error);
    }
    *low = lo;
    *bound = error;
    return sum;
}
// IVP_Compact_Ledge_Solver::calc_unscaled_qr_vals_F_space; out: scale, r, the rest, q
IVP_X87_ROWS_TARGET bool ivp_x87_qr_values_lanes(const float *tp, const float *next, const float *prev, const double *point, float *out)
{
    const IVP_X87_Lanes from = lanes_three(next), at = lanes_three(point), none = lanes_all(0.0);
    IVP_X87_Lane_Mask decided = lanes_loaded(at);
    const IVP_X87_Lanes Q = lanes_exact_difference(lanes_three(tp), from, &decided), R = lanes_exact_difference(lanes_three(prev), from, &decided);
    IVP_X87_Lanes rest, lo, error;
    const IVP_X87_Lanes offset = lanes_two_sum(at, lanes_negate(from), &rest), P = lanes_store(offset, rest, lanes_rounded(offset, rest, none), &decided);
    IVP_X87_Lanes axis[3], a[3], b[3], c[3], d[3];
    lanes_transpose(Q, R, P, axis); // Q R P 0
    for (int i = 0; i < 3; ++i)
    {
        a[i] = _mm256_permute4x64_pd(axis[2 - i], 0x94); // Q R R P
        b[i] = _mm256_permute4x64_pd(axis[2 - i], 0x04); // Q R Q Q
        c[i] = _mm256_permute4x64_pd(axis[2 - i], 0xaa); // P
        d[i] = _mm256_permute4x64_pd(axis[2 - i], 0x55); // R
    }
    // the sums start with z and y, but for Q * Q with z and x
    const IVP_X87_Lanes a_y = a[1], b_y = b[1];
    a[1] = _mm256_blend_pd(a_y, a[2], 1), a[2] = _mm256_blend_pd(a[2], a_y, 1);
    b[1] = _mm256_blend_pd(b_y, b[2], 1), b[2] = _mm256_blend_pd(b[2], b_y, 1);
    IVP_X87_Lanes hi = lanes_ordered_dot(a, b, &lo, &error);
    const IVP_X87_Lanes dots = lanes_store(hi, lo, error, &decided); // QQ RR QR sq
    hi = lanes_ordered_dot(c, d, &lo, &error);
    const IVP_X87_Lanes sr = lanes_store(hi, lo, error, &decided);
    // RR * QQ - QR * QR, sq * RR - sr * QR, sr * QQ - sq * QR
    hi = lanes_products_difference(_mm256_blend_pd(_mm256_permute4x64_pd(dots, 0x0d), sr, 4), _mm256_permute4x64_pd(dots, 0x04),
        _mm256_blend_pd(_mm256_permute4x64_pd(dots, 0x32), sr, 2), _mm256_permute4x64_pd(dots, 0xaa), &lo, &error);
    lanes_spill(hi, lo, error, _mm256_castsi256_pd(_mm256_set_epi64x(0, 0, 0, -1)), &decided);
    // (scale - q) - r
    IVP_X87_Lanes left = lanes_two_sum(hi, lanes_negate(_mm256_permute4x64_pd(hi, 0x55)), &rest), left_lo = lanes_negate(_mm256_permute4x64_pd(lo, 0x55)),
        left_error = _mm256_permute4x64_pd(error, 0x55);
    lanes_sum_rest(left, rest, left_lo, left_error);
    left = lanes_two_sum(left, lanes_negate(_mm256_permute4x64_pd(hi, 0xaa)), &rest);
    left_lo = lanes_sub(left_lo, _mm256_permute4x64_pd(lo, 0xaa));
    left_error = lanes_add(left_error, _mm256_permute4x64_pd(error, 0xaa));
    lanes_sum_rest(left, rest, left_lo, left_error);
    _mm_storeu_ps(out, lanes_store_float(_mm256_blend_pd(_mm256_permute4x64_pd(hi, 0x68), _mm256_permute4x64_pd(left, 0x00), 4),
        _mm256_blend_pd(_mm256_permute4x64_pd(lo, 0x68), _mm256_permute4x64_pd(left_lo, 0x00), 4),
        _mm256_blend_pd(_mm256_permute4x64_pd(error, 0x68), _mm256_permute4x64_pd(left_error, 0x00), 4), &decided));
    return lanes_bits(decided) == 15;
}

// lanes_spill for a store as a float
static IVP_X87_LANES_OP void lanes_spill_float(IVP_X87_Lanes &hi, IVP_X87_Lanes &lo, IVP_X87_Lanes &error, IVP_X87_Lane_Mask spill, IVP_X87_Lane_Mask *decided)
{
    IVP_X87_Lane_Mask stored = _mm256_castsi256_pd(_mm256_set1_epi64x(-1));
    const IVP_X87_Lanes narrow = _mm256_cvtps_pd(lanes_store_float(hi, lo, error, &stored));
    *decided = _mm256_andnot_pd(_mm256_andnot_pd(stored, spill), *decided);
    hi = lanes_select(spill, narrow, hi);
    lo = _mm256_andnot_pd(spill, lo);
    error = _mm256_andnot_pd(spill, error);
}
// IVP_Core::get_surface_speed_on_test: rows * (rotation x point) + center, z of the cross product and x and y of the
// product with the matrix stored as floats
IVP_X87_ROWS_TARGET bool ivp_x87_surface_speed_lanes(const double *const rows[3], const float *rotation, const float *point, const float *center, float *out)
{
    const __m256i third = _mm256_set_epi64x(0, -1, 0, 0), first_two = _mm256_set_epi64x(0, 0, -1, -1);
    IVP_X87_Lanes column[3], lo, error, rest0, rest1;
    lanes_columns(rows, column);
    IVP_X87_Lane_Mask decided = lanes_and(lanes_and(lanes_loaded(column[0]), lanes_loaded(column[1])), lanes_loaded(column[2]));
    IVP_X87_Lanes speed = lanes_cross(lanes_three(rotation), lanes_three(point), &lo, &error);
    lanes_spill_float(speed, lo, error, _mm256_castsi256_pd(third), &decided);
    const IVP_X87_Lanes speed0 = _mm256_permute4x64_pd(speed, 0x00), speed1 = _mm256_permute4x64_pd(speed, 0x55), speed2 = _mm256_permute4x64_pd(speed, 0xaa),
        product0 = lanes_mul(column[0], speed0), product1 = lanes_mul(column[1], speed1), product2 = lanes_mul(column[2], speed2);
    const IVP_X87_Lanes part = lanes_two_sum(product2, product1, &rest1), size = lanes_add(lanes_add(lanes_abs(product0), lanes_abs(product1)), lanes_abs(product2));
    IVP_X87_Lanes sum = lanes_two_sum(part, product0, &rest0),
        low = lanes_add(lanes_add(lanes_add(lanes_fms(column[0], speed0, product0), lanes_mul(column[0], _mm256_permute4x64_pd(lo, 0x00))),
                            lanes_add(lanes_fms(column[1], speed1, product1), lanes_mul(column[1], _mm256_permute4x64_pd(lo, 0x55)))),
            lanes_add(lanes_fms(column[2], speed2, product2), lanes_add(rest0, rest1))),
        bound = lanes_add(lanes_mul(size, lanes_all(3.03 / 18446744073709551616.0)),
            lanes_mul(lanes_all(1.01), lanes_add(lanes_mul(lanes_abs(column[0]), _mm256_permute4x64_pd(error, 0x00)), lanes_mul(lanes_abs(column[1]), _mm256_permute4x64_pd(error, 0x55)))));
    lanes_spill_float(sum, low, bound, _mm256_castsi256_pd(first_two), &decided);
    sum = lanes_two_sum(sum, lanes_three(center), &rest0);
    lanes_sum_rest(sum, rest0, low, bound);
    return lanes_finish(out, sum, low, bound, decided);
}

// a product that is stored as a double at once: hi, unless it may be a tie
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_store_product(IVP_X87_Lanes a, IVP_X87_Lanes b, IVP_X87_Lane_Mask *decided)
{
    IVP_X87_Lanes lo, error;
    const IVP_X87_Lanes hi = lanes_multiply(a, b, &lo, &error);
    return lanes_store(hi, lo, error, decided);
}
// IVP_U_Quat::set_matrix: twice x, y and z, their products stored as doubles, z2 * w alone kept extended.
IVP_X87_ROWS_TARGET bool ivp_x87_quat_matrix_lanes(const double *quat, double out[3][3])
{
    const IVP_X87_Lanes q = lanes_load(quat), twice = lanes_add(q, q), none = lanes_all(0.0); // x y z w
    IVP_X87_Lane_Mask decided = lanes_loaded(q);
    decided = lanes_and(decided, _mm256_permute4x64_pd(decided, 0xff)); // w counts for every lane
    IVP_X87_Lanes lo, error, turn_lo, turn_error;
    const IVP_X87_Lanes square = lanes_store_product(twice, q, &decided),                                               // xx yy zz ww
        mixed = lanes_store_product(_mm256_permute4x64_pd(twice, 0xe9), _mm256_permute4x64_pd(q, 0xd0), &decided);      // xy xz yz ww
    IVP_X87_Lanes turn = lanes_multiply(twice, _mm256_permute4x64_pd(q, 0xff), &turn_lo, &turn_error);                  // wx wy wz ww
    lanes_spill(turn, turn_lo, turn_error, _mm256_castsi256_pd(_mm256_set_epi64x(0, 0, -1, -1)), &decided);
    // 1 - (zz + yy), 1 - (zz + xx), 1 - (yy + xx)
    IVP_X87_Lanes sum_rest, sum_step, one_rest, last;
    const IVP_X87_Lanes sum = lanes_two_sum(lanes_yzx(square), lanes_zxy(square), &sum_rest);
    sum_step = lanes_mul(sum, lanes_all(1.0 / 1024.0));
    const IVP_X87_Lanes sum_error = lanes_rounded(sum, lanes_sub(sum_rest, lanes_sub(lanes_add(sum_rest, sum_step), sum_step)), none);
    const IVP_X87_Lanes one = lanes_two_sum(lanes_all(1.0), lanes_negate(sum), &one_rest), low = lanes_two_sum(one_rest, lanes_negate(sum_rest), &last),
        one_step = lanes_mul(one, lanes_all(1.0 / 1024.0)), grid = lanes_sub(lanes_add(low, one_step), one_step);
    const IVP_X87_Lanes diagonal = lanes_store(one, low, lanes_rounded(one, lanes_sub(low, grid), lanes_add(sum_error, lanes_abs(last))), &decided);
    // mixed +- turn, the turns in the order wz wy wx
    turn = _mm256_permute4x64_pd(turn, 0xc6);
    turn_lo = _mm256_permute4x64_pd(turn_lo, 0xc6);
    turn_error = _mm256_permute4x64_pd(turn_error, 0xc6);
    IVP_X87_Lanes plus_rest, minus_rest;
    const IVP_X87_Lanes plus = lanes_two_sum(turn, mixed, &plus_rest), minus = lanes_two_sum(mixed, lanes_negate(turn), &minus_rest);
    lo = turn_lo;
    error = turn_error;
    lanes_sum_rest(plus, plus_rest, lo, error);
    const IVP_X87_Lanes stored_plus = lanes_store(plus, lo, error, &decided);
    lo = lanes_negate(turn_lo);
    error = turn_error;
    lanes_sum_rest(minus, minus_rest, lo, error);
    const IVP_X87_Lanes stored_minus = lanes_store(minus, lo, error, &decided);
    double same[4], more[4], less[4];
    lanes_save(same, diagonal);
    lanes_save(more, stored_plus);  // xy + wz, xz + wy, yz + wx
    lanes_save(less, stored_minus); // xy - wz, xz - wy, yz - wx
    out[0][0] = same[0], out[0][1] = less[0], out[0][2] = more[1];
    out[1][0] = more[0], out[1][1] = same[1], out[1][2] = less[2];
    out[2][0] = less[1], out[2][1] = more[2], out[2][2] = same[2];
    return lanes_decided(decided);
}
#endif

void ivp_x87_add_multiple_row(double *to, const double *from, double factor, int size)
{
#if IVP_X87_ROWS_AVX2 || IVP_X87_ROWS_NEON
    IVP_X87_Certified fp;
    fp.load(factor);
    if (fp.decided() && IVP_X87_Control::is_extended_nearest() && ivp_x87_has_lanes())
    {
        ivp_x87_add_multiple_row_lanes<IVP_X87_Row_Multiple>("row plus multiple, lanes", to, from, factor, size);
        return;
    }
#endif
    ivp_x87_add_multiple_row_scalar(to, from, factor, size);
}

void ivp_x87_eliminate_row(double *to, const double *from, double factor, int size)
{
#if IVP_X87_ROWS_AVX2 || IVP_X87_ROWS_NEON
    IVP_X87_Certified fp;
    fp.load(factor);
    if (fp.decided() && IVP_X87_Control::is_extended_nearest() && ivp_x87_has_lanes())
    {
        ivp_x87_add_multiple_row_lanes<IVP_X87_Row_Elimination>("elimination row, lanes", to, from, factor, size);
        return;
    }
#endif
    ivp_x87_add_multiple_row_scalar(to, from, factor, size);
}

void ivp_x87_multiply_row_by_reciprocal(double *row, double divisor, int size)
{
#if IVP_X87_ROWS_AVX2 || IVP_X87_ROWS_NEON
    IVP_X87_Certified fp;
    IVP_X87_Pair reciprocal = fp.divide(fp.load(1.0), fp.load(divisor));
    IVP_X87_Certified::normalize(&reciprocal);
    if (fp.decided() && IVP_X87_Control::is_extended_nearest() && ivp_x87_has_lanes())
    {
        ivp_x87_multiply_row_lanes(row, reciprocal, divisor, size);
        return;
    }
#endif
    ivp_x87_multiply_row_by_reciprocal_scalar(row, divisor, size);
}

#if IVP_X87_ROWS_AVX2
// x + y + z + w, as hi, lo and the sum of the sizes in every lane
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_total(IVP_X87_Lanes hi, IVP_X87_Lanes lo, IVP_X87_Lanes *low, IVP_X87_Lanes *size)
{
    IVP_X87_Lanes rest0, rest1;
    const IVP_X87_Lanes half = lanes_two_sum(hi, _mm256_permute4x64_pd(hi, 0x4e), &rest0), total = lanes_two_sum(half, _mm256_permute4x64_pd(half, 0xb1), &rest1);
    const IVP_X87_Lanes low_part = lanes_add(lanes_add(lo, _mm256_permute4x64_pd(lo, 0x4e)), rest0), size_part = lanes_add(lanes_abs(hi), _mm256_permute4x64_pd(lanes_abs(hi), 0x4e));
    *low = lanes_add(lanes_add(low_part, _mm256_permute4x64_pd(low_part, 0xb1)), rest1);
    *size = lanes_add(size_part, _mm256_permute4x64_pd(size_part, 0xb1));
    return total;
}
// The first part of IVP_U_Quat::set_interpolate_smoothly: the size of the cosine, its sign and if it is below the limit.
// The model's four products and three sums are rounded, in whatever order.
IVP_X87_ROWS_TARGET bool ivp_x87_quat_cosine_lanes(const double *from, const double *to, double limit, double *value, float *sign, int32_t *below)
{
    const IVP_X87_Lanes a = lanes_load(from), b = lanes_load(to), product = lanes_mul(a, b);
    IVP_X87_Lanes lo, size;
    const IVP_X87_Lanes total = lanes_total(product, lanes_fms(a, b, product), &lo, &size), error = lanes_mul(size, lanes_all(4.04 / 18446744073709551616.0));
    IVP_X87_Lane_Mask decided = lanes_and(lanes_loaded(a), lanes_loaded(b));
    const double cosine = _mm256_cvtsd_f64(lanes_store(total, lo, error, &decided)), sum = _mm256_cvtsd_f64(size);
    const double absolute = cosine < 0 ? -cosine : cosine, margin = absolute < limit ? limit - absolute : absolute - limit;
    *value = absolute;
    *sign = cosine > 0 ? 1.0f : -1.0f;
    *below = absolute < limit;
    return (static_cast<unsigned>(lanes_bits(decided) == 15) & static_cast<unsigned>(absolute > sum * 9.094947017729282e-13)
        & static_cast<unsigned>(margin > sum * 9.094947017729282e-13)) != 0;
}
// The second part for close quaternions: linear = (sign * to - from) * time + from, stored but for the w of its square;
// half = its square / 2, factor = 1.5 - half, twice factor += 0.5 - factor * factor * half, and linear * factor.
//
// The bound of the factor, u = 2^-64 and E that of the square: if the model's factor f and half h are within e and E / 2 of
// the ones here, F and H, then its next one is within |f - F| * |1 - (f + F) * h| + F * F * E / 2 and its own roundings of
// the next one here. The square is within 2^-10 of 1, so h is within 2^-11 of 0.5, every f within 2^-10 of 1, and
// |1 - (f + F) * h| < 2^-8; the roundings are at most 1.002 u * h + 0.503 u + 2^-9 u + 1.002 u < 2.02 u.
// e0 <= E / 2 + 1.001 u; e1 <= 0.503 E + 2.03 u; e2 <= 0.505 E + 2.04 u. The rest pays for the arithmetic here.
IVP_X87_ROWS_TARGET bool ivp_x87_quat_between_lanes(const double *from, const double *to, double time, float sign, double *out)
{
    const IVP_X87_Lanes first = lanes_load(from), last = lanes_load(to), at = lanes_all(time), half = lanes_all(0.5);
    IVP_X87_Lane_Mask decided = lanes_and(lanes_and(lanes_loaded(first), lanes_loaded(last)), lanes_loaded(at));
    IVP_X87_Lanes rest, lo = lanes_all(0.0), error = lo;
    const IVP_X87_Lanes change = lanes_two_sum(lanes_mul(lanes_all(sign), last), lanes_negate(first), &rest);
    lanes_sum_rest(change, rest, lo, error);
    const IVP_X87_Lanes step = lanes_mul(change, at);
    lo = lanes_add(lanes_fms(change, at, step), lanes_mul(lo, at));
    error = lanes_rounded(step, lo, lanes_mul(error, lanes_abs(at)));
    const IVP_X87_Lanes wide = lanes_two_sum(step, first, &rest);
    lanes_sum_rest(wide, rest, lo, error);
    const IVP_X87_Lanes linear = lanes_store(wide, lo, error, &decided);
    decided = lanes_and(decided, lanes_loaded(linear));

    // x, y and z as stored, w as it was
    const IVP_X87_Lanes part = _mm256_blend_pd(linear, wide, 8), part_lo = _mm256_blend_pd(lanes_all(0.0), lo, 8), product = lanes_mul(part, part);
    IVP_X87_Lanes low, size;
    const IVP_X87_Lanes square = lanes_total(product, lanes_add(lanes_fms(part, part, product), lanes_mul(lanes_add(part, part), part_lo)), &low, &size);
    const IVP_X87_Lanes w_error = _mm256_permute4x64_pd(lanes_mul(lanes_abs(part), error), 0xff),
        square_error = lanes_add(lanes_mul(size, lanes_all(4.04 / 18446744073709551616.0)), lanes_mul(w_error, lanes_all(2.02)));
    decided = lanes_and(decided, lanes_less_equal(lanes_abs(lanes_sub(square, lanes_all(1.0))), lanes_all(1.0 / 1025.0)));

    const IVP_X87_Lanes h = lanes_mul(square, half), h_lo = lanes_mul(low, half);
    IVP_X87_Lanes f = lanes_two_sum(lanes_all(1.5), lanes_negate(h), &rest), f_lo = lanes_sub(rest, h_lo);
    for (int i = 0; i < 2; ++i)
    {
        const IVP_X87_Lanes power = lanes_mul(f, f), power_lo = lanes_add(lanes_fms(f, f, power), lanes_mul(lanes_add(f, f), f_lo)), scaled = lanes_mul(power, h),
            scaled_lo = lanes_add(lanes_fms(power, h, scaled), lanes_add(lanes_mul(power, h_lo), lanes_mul(power_lo, h)));
        IVP_X87_Lanes left_rest, sum_rest;
        const IVP_X87_Lanes left = lanes_two_sum(half, lanes_negate(scaled), &left_rest), next = lanes_two_sum(f, left, &sum_rest);
        f_lo = lanes_add(lanes_add(sum_rest, f_lo), lanes_sub(left_rest, scaled_lo));
        f = next;
    }
    const IVP_X87_Lanes f_error = lanes_add(lanes_mul(square_error, lanes_all(0.51)), lanes_all(2.1 / 18446744073709551616.0));
    const IVP_X87_Lanes result = lanes_mul(f, linear), result_lo = lanes_add(lanes_fms(f, linear, result), lanes_mul(f_lo, linear));
    lanes_save(out, lanes_store(result, result_lo, lanes_rounded(result, result_lo, lanes_mul(f_error, lanes_abs(linear))), &decided));
    return lanes_bits(decided) == 15;
}
#endif
#endif

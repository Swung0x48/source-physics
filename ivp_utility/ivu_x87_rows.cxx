// The row operations of the solver (ivu_x87_certified.hxx) on several elements at a time: AVX2 with FMA, found when the
// program runs, or NEON. The formulas, the bounds and what is decided are those of IVP_X87_Certified, element by element;
// the rest of a product comes from a fused multiply-add, which gives the same number as Dekker's product. An element that
// is not decided is left to the model by itself.

#include <ivu_x87_certified.hxx>

#if IVP_ENABLE_X87_EMULATION

#if IVP_X87_CERTIFICATES && (defined(_M_X64) || defined(__x86_64__))
#define IVP_X87_ROWS_AVX2 1
#include <immintrin.h>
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
    if (i < size)
    {
        double old_from[COUNT], old_to[COUNT], result[COUNT];
        for (int k = 0; k < COUNT; ++k) // the last element again in the places beyond the row
        {
            const int at = i + k < size ? i + k : size - 1;
            old_from[k] = from[at];
            old_to[k] = to[at];
        }
        const IVP_X87_Lanes value = operation(lanes_load(old_from), lanes_load(old_to), &mask);
        const unsigned decided = lanes_bits(mask);
        lanes_save(result, value);
        if (decided == all)
            for (int k = 0; i + k < size; ++k) to[i + k] = result[k];
        else
            ivp_x87_finish_group(place, to + i, old_from, old_to, result, decided, size - i, element);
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

static IVP_X87_LANES_OP void lanes_columns(const double *const rows[3], IVP_X87_Lanes column[3])
{
    const IVP_X87_Lanes row0 = lanes_three(rows[0]), row1 = lanes_three(rows[1]), row2 = lanes_three(rows[2]), none = lanes_all(0.0);
    const IVP_X87_Lanes low01 = _mm256_unpacklo_pd(row0, row1), high01 = _mm256_unpackhi_pd(row0, row1),
        low2 = _mm256_unpacklo_pd(row2, none), high2 = _mm256_unpackhi_pd(row2, none);
    column[0] = _mm256_permute2f128_pd(low01, low2, 0x20);
    column[1] = _mm256_permute2f128_pd(high01, high2, 0x20);
    column[2] = _mm256_permute2f128_pd(low01, low2, 0x31);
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
    const IVP_X87_Lanes size = lanes_abs(hi), slack = lanes_add(lanes_mul(lanes_add(lanes_abs(lo), error), lanes_all(1.0 + 1.0 / 1048576.0)),
        lanes_mul(size, lanes_all(1.0 / 2251799813685248.0)));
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
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_multiply(IVP_X87_Lanes a, IVP_X87_Lanes b, IVP_X87_Lanes *lo, IVP_X87_Lanes *error)
{
    const IVP_X87_Lanes product = lanes_mul(a, b), rest = lanes_fms(a, b, product);
    *lo = rest;
    *error = lanes_rounded(product, rest, lanes_all(0.0));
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

IVP_X87_ROWS_TARGET bool ivp_x87_cross_product_lanes(const double *a, const double *b, double *out)
{
    const IVP_X87_Lanes first = lanes_three(a), second = lanes_three(b);
    IVP_X87_Lanes lo, error, minus_lo, minus_error, rest;
    const IVP_X87_Lanes plus = lanes_multiply(lanes_yzx(first), lanes_zxy(second), &lo, &error),
        minus = lanes_multiply(lanes_negate(lanes_zxy(first)), lanes_yzx(second), &minus_lo, &minus_error),
        difference = lanes_two_sum(plus, minus, &rest);
    lo = lanes_add(lo, minus_lo);
    error = lanes_add(error, minus_error);
    lanes_sum_rest(difference, rest, lo, error);
    return lanes_finish(out, difference, lo, error, lanes_and(lanes_loaded(first), lanes_loaded(second)));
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
#endif

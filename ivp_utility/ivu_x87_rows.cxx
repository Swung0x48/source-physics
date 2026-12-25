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
static bool ivp_x87_has_lanes()
{
    static const bool found = ivp_x87_find_lanes();
    return found;
}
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
        to[k] = good ? value[k] : ivp_x87_evaluate_model<double>(sequence);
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
bool ivp_x87_has_position_lanes() { return ivp_x87_has_lanes(); }
// One lane an axis: ((row2 * z + row1 * y) + row0 * x), x, y and z being point - origin, rounded once each. The bound is
// that of IVP_X87_Certified: half a unit of the model for every rounding, and what the offsets' own roundings become; the
// 1.01 covers the low parts, left out of the sizes, and the roundings of `low`, 2^-104 of the same numbers.
IVP_X87_ROWS_TARGET bool ivp_x87_inverse_position_lanes(const double *row0, const double *row1, const double *row2,
    const double *origin, const double *point, double *out)
{
    const double *const rows[3] = {row0, row1, row2};
    const __m256i three = _mm256_set_epi64x(0, -1, -1, -1);
    const IVP_X87_Lanes at = _mm256_set_pd(0, point[2], point[1], point[0]), from = _mm256_maskload_pd(origin, three);
    IVP_X87_Lane_Mask decided = lanes_and(lanes_loaded(at), lanes_loaded(from));
    IVP_X87_Lanes offset_rest;
    const IVP_X87_Lanes half = lanes_all(1.0 / 18446744073709551616.0),
        offset = lanes_two_sum(at, _mm256_xor_pd(from, lanes_all(-0.0)), &offset_rest),
        offset_error = lanes_min(lanes_mul(half, lanes_abs(offset)), lanes_abs(offset_rest));
    const IVP_X87_Lanes hi[3] = {_mm256_permute4x64_pd(offset, 0x00), _mm256_permute4x64_pd(offset, 0x55), _mm256_permute4x64_pd(offset, 0xaa)};
    const IVP_X87_Lanes lo[3] = {_mm256_permute4x64_pd(offset_rest, 0x00), _mm256_permute4x64_pd(offset_rest, 0x55), _mm256_permute4x64_pd(offset_rest, 0xaa)};
    const IVP_X87_Lanes off[3] = {_mm256_permute4x64_pd(offset_error, 0x00), _mm256_permute4x64_pd(offset_error, 0x55), _mm256_permute4x64_pd(offset_error, 0xaa)};
    IVP_X87_Lanes product[3], rest[3], error = lanes_all(0.0), size = lanes_all(0.0);
    for (int i = 0; i < 3; ++i)
    {
        const IVP_X87_Lanes row = _mm256_maskload_pd(rows[i], three);
        decided = lanes_and(decided, lanes_loaded(row));
        product[i] = lanes_mul(row, hi[i]);
        rest[i] = lanes_add(lanes_fms(row, hi[i], product[i]), lanes_mul(row, lo[i]));
        error = lanes_add(error, lanes_mul(lanes_abs(row), off[i]));
        size = lanes_add(size, lanes_abs(product[i]));
    }
    IVP_X87_Lanes part_rest, sum_rest;
    const IVP_X87_Lanes part = lanes_two_sum(product[2], product[1], &part_rest), sum = lanes_two_sum(part, product[0], &sum_rest);
    const IVP_X87_Lanes low = lanes_add(lanes_add(lanes_add(rest[2], rest[1]), part_rest), lanes_add(rest[0], sum_rest));
    size = lanes_add(size, lanes_add(lanes_abs(part), lanes_abs(sum)));
    const IVP_X87_Lanes value = lanes_store(sum, low, lanes_add(error, lanes_mul(lanes_all(1.01 / 18446744073709551616.0), size)), &decided);
    decided = _mm256_andnot_pd(lanes_equal(value, lanes_all(0.0)), decided); // the sign of a zero is left to the scalar form
    _mm256_maskstore_pd(out, three, value);
    return (lanes_bits(decided) & 7) == 7;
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

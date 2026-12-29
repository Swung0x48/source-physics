// Evaluate a group of scalar certificates together. Never read beyond the
// current row. Return false without committing any lane on ambiguity.
#ifndef IVP_X87_ROWS_INCLUDED
#define IVP_X87_ROWS_INCLUDED

#include <ivu_x87_certified.hxx>

#if defined(__x86_64__) || defined(_M_X64)
#include <ivu_x87_lanes.hxx>

namespace
{
// A cheaper bound suffices on ordinary scaled rows. Elimination
// needs a tighter product bound when adjacent columns nearly cancel.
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
// Round the product to the 64-bit grid before adding a term that may cancel it.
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

static IVP_X87_LANES_OP __m256i lanes_active(int size)
{
    return _mm256_cmpgt_epi64(_mm256_set1_epi64x(size), _mm256_set_epi64x(3, 2, 1, 0));
}

// Stop at the first undecided group. The caller resumes at its first
// entry. All full groups stay in the vector function until then.
template <class Operation>
static IVP_X87_LANES_OP int lanes_prefix(double *target, const double *source, double factor, int size)
{
    const Operation operation = {lanes_all(factor)};
    IVP_X87_Lane_Mask valid;
    int i = 0;
    for (; size - i >= 4; i += 4)
    {
        const IVP_X87_Lanes value = operation(lanes_load(source + i), lanes_load(target + i), &valid);
        if (lanes_bits(valid) != 15) return i;
        lanes_save(target + i, value);
    }
    if (i < size)
    {
        const __m256i mask = lanes_active(size - i);
        const IVP_X87_Lanes value = operation(_mm256_maskload_pd(source + i, mask),
                                              _mm256_maskload_pd(target + i, mask), &valid);
        if (lanes_bits(valid) != 15) return i;
        _mm256_maskstore_pd(target + i, mask, value);
    }
    return size;
}

static IVP_X87_ROW_FN int ivp_try_add_row(double *target, const double *source, double factor,
                                          int size = IVP_X87_LANE_COUNT, bool eliminate = true)
{
    if (eliminate) return lanes_prefix<IVP_X87_Row_Elimination>(target, source, factor, size);
    return lanes_prefix<IVP_X87_Row_Multiple>(target, source, factor, size);
}

static IVP_X87_ROW_FN bool ivp_try_scale_row(double *target, const IVP_X87_Pair &scale, int size = IVP_X87_LANE_COUNT)
{
    const IVP_X87_Row_Reciprocal operation = {lanes_all(scale.hi), lanes_all(scale.lo), lanes_all(scale.error)};
    IVP_X87_Lane_Mask valid;
    const __m256i active = lanes_active(size);
    const IVP_X87_Lanes value = operation(_mm256_maskload_pd(target, active), lanes_all(0.0), &valid);
    if (lanes_bits(valid) != 15) return false;
    _mm256_maskstore_pd(target, active, value);
    return true;
}
}

#undef IVP_X87_LANES_OP
#undef IVP_X87_ROW_FN
#define IVP_X87_ROW_LANES 1
#elif X87_CERT_NEON
#define IVP_X87_ROW_LANES 1
enum { IVP_X87_LANE_COUNT = 2 };

inline int ivp_try_add_row(double *target, const double *source, double factor,
                           int size = IVP_X87_LANE_COUNT, bool = true)
{
    int i = 0;
    while (size - i >= 2 && x87_cert_neon_eliminate_pair(target + i, source + i, vdupq_n_f64(factor)))
        i += 2;
    return i;
}

inline bool ivp_try_scale_row(double *target, const IVP_X87_Pair &scale, int size = IVP_X87_LANE_COUNT)
{
    if (size != 2) return false;
    const double error = scale.error * (1.0 + 1.0 / 1048576.0);
    return x87_cert_neon_scale_pair_by_dd(target, x87_cert_dd_make(scale.hi, scale.lo, error));
}
#endif
#endif

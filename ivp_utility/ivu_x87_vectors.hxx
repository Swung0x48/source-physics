#ifndef IVP_U_X87_VECTORS_INCLUDED
#define IVP_U_X87_VECTORS_INCLUDED
#include <ivu_x87_lanes.hxx>

namespace
{
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_three(const double *p) { return _mm256_maskload_pd(p, _mm256_set_epi64x(0, -1, -1, -1)); }
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_three(const float *p) { return _mm256_cvtps_pd(_mm_maskload_ps(p, _mm_set_epi32(0, -1, -1, -1))); }
static IVP_X87_LANES_OP void lanes_save_three(double *p, IVP_X87_Lanes a) { _mm256_maskstore_pd(p, _mm256_set_epi64x(0, -1, -1, -1), a); }
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_negate(IVP_X87_Lanes a) { return _mm256_xor_pd(a, lanes_all(-0.0)); }
static IVP_X87_LANES_OP bool lanes_decided(IVP_X87_Lane_Mask decided) { return (lanes_bits(decided) & 7) == 7; }
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_yzx(IVP_X87_Lanes a) { return _mm256_permute4x64_pd(a, 0xc9); }
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_zxy(IVP_X87_Lanes a) { return _mm256_permute4x64_pd(a, 0xd2); }
// All finite floats fit the product range. The smallest nonzero
// magnitude is 2^-149 and the largest is below 2^128. Even with
// a double factor in the lane range the product is normal.
static IVP_X87_LANES_OP IVP_X87_Lane_Mask lanes_loaded_as(const double *, IVP_X87_Lanes a) { return lanes_loaded(a); }
static IVP_X87_LANES_OP IVP_X87_Lane_Mask lanes_loaded_as(const float *, IVP_X87_Lanes a)
{
    return lanes_less_equal(lanes_abs(a), lanes_all(3.4028234663852886e38));
}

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
// A refused expression leaves all three output components untouched.
// This lets a point operation commit directly even when out aliases an input.
static IVP_X87_LANES_OP bool lanes_finish(double *out, IVP_X87_Lanes hi, IVP_X87_Lanes lo, IVP_X87_Lanes error, IVP_X87_Lane_Mask decided)
{
    const IVP_X87_Lanes result = lanes_store(hi, lo, error, &decided);
    if (!lanes_decided(decided)) return false;
    lanes_save_three(out, result);
    return true;
}
static IVP_X87_LANES_OP bool lanes_finish(float *out, IVP_X87_Lanes hi, IVP_X87_Lanes lo, IVP_X87_Lanes error, IVP_X87_Lane_Mask decided)
{
    const __m128 result = lanes_store_float(hi, lo, error, &decided);
    if (!lanes_decided(decided)) return false;
    _mm_maskstore_ps(out, _mm_set_epi32(0, -1, -1, -1), result);
    return true;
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
static IVP_X87_ROW_FN bool ivp_x87_direction_lanes(const double *const rows[3], bool inverse, const double *point, double *out)
{
    return lanes_direction(rows, inverse, point, out);
}
static IVP_X87_ROW_FN bool ivp_x87_direction_lanes(const double *const rows[3], bool inverse, const float *point, float *out)
{
    return lanes_direction(rows, inverse, point, out);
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
static IVP_X87_ROW_FN bool ivp_x87_inverse_position_lanes(const double *const rows[3], const double *origin, const double *point, double *out)
{
    return lanes_inverse_position(rows, origin, point, out);
}
static IVP_X87_ROW_FN bool ivp_x87_inverse_position_lanes(const double *const rows[3], const double *origin, const double *point, float *out)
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
// doubles, and the first axis its second sum only in the ordinary position transform.
template <bool SpillX, class Input>
static IVP_X87_ROW_FN bool ivp_x87_position_lanes(const double *const rows[3], const double *origin, const Input *point, double *out)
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
    if (SpillX) lanes_spill(sum, lo, error, _mm256_castsi256_pd(first), &decided);
    sum = lanes_two_sum(sum, to, &rest);
    lanes_sum_rest(sum, rest, lo, error);
    return lanes_finish(out, sum, lo, error, decided);
}

}
#endif

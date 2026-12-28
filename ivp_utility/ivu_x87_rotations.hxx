#ifndef IVP_U_X87_ROTATIONS_INCLUDED
#define IVP_U_X87_ROTATIONS_INCLUDED
#include <ivu_x87_vectors.hxx>

namespace
{
// a product that is stored as a double at once: hi, unless it may be a tie
static IVP_X87_LANES_OP IVP_X87_Lanes lanes_store_product(IVP_X87_Lanes a, IVP_X87_Lanes b, IVP_X87_Lane_Mask *decided)
{
    IVP_X87_Lanes lo, error;
    const IVP_X87_Lanes hi = lanes_multiply(a, b, &lo, &error);
    return lanes_store(hi, lo, error, decided);
}
// IVP_U_Quat::set_matrix: twice x, y and z, their products stored as doubles, z2 * w alone kept extended.
static IVP_X87_ROW_FN bool ivp_x87_quat_matrix_lanes(const double *quat, double *out)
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
    out[0] = same[0], out[1] = less[0], out[2] = more[1];
    out[3] = more[0], out[4] = same[1], out[5] = less[2];
    out[6] = less[1], out[7] = more[2], out[8] = same[2];
    return lanes_decided(decided);
}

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
static IVP_X87_ROW_FN bool ivp_x87_quat_cosine_lanes(const double *from, const double *to, double limit, double *value, float *sign, int32_t *below)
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
static IVP_X87_ROW_FN bool ivp_x87_quat_between_lanes(const double *from, const double *to, double time, float sign, double *out)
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

// Hamilton product in the order of IVP_U_Quat::set_mult_quat. Each lane
// carries one result. Three sums and the rounded products contribute at
// most 4u times the sum of magnitudes, with 1% slack for residuals.
static IVP_X87_ROW_FN bool ivp_quat_product(const double *left, const double *right, double *out)
{
    const IVP_X87_Lanes a = lanes_load(left), b = lanes_load(right);
    IVP_X87_Lane_Mask decided = lanes_and(lanes_loaded(a), lanes_loaded(b));
    const IVP_X87_Lanes negate_w = _mm256_set_pd(-0.0, 0.0, 0.0, 0.0);
    const IVP_X87_Lanes x[4] = {
        _mm256_permute4x64_pd(a, _MM_SHUFFLE(3, 3, 3, 0)),
        _mm256_xor_pd(negate_w, _mm256_permute4x64_pd(a, _MM_SHUFFLE(0, 0, 1, 1))),
        _mm256_xor_pd(negate_w, _mm256_permute4x64_pd(a, _MM_SHUFFLE(1, 2, 2, 3))),
        lanes_negate(_mm256_permute4x64_pd(a, _MM_SHUFFLE(2, 1, 0, 2)))};
    const IVP_X87_Lanes y[4] = {
        _mm256_permute4x64_pd(b, _MM_SHUFFLE(3, 2, 1, 3)),
        _mm256_permute4x64_pd(b, _MM_SHUFFLE(0, 1, 3, 2)),
        _mm256_permute4x64_pd(b, _MM_SHUFFLE(1, 3, 0, 0)),
        _mm256_permute4x64_pd(b, _MM_SHUFFLE(2, 0, 2, 1))};
    IVP_X87_Lanes sum = lanes_mul(x[0], y[0]), size = lanes_abs(sum), lo = lanes_fms(x[0], y[0], sum);
    for (int i = 1; i < 4; ++i)
    {
        IVP_X87_Lanes rest;
        const IVP_X87_Lanes product = lanes_mul(x[i], y[i]);
        sum = lanes_two_sum(sum, product, &rest);
        size = lanes_add(size, lanes_abs(product));
        lo = lanes_add(lo, lanes_add(rest, lanes_fms(x[i], y[i], product)));
    }
    const IVP_X87_Lanes error = lanes_mul(size, lanes_all(4.04 / 18446744073709551616.0));
    lanes_save(out, lanes_store(sum, lo, error, &decided));
    return lanes_bits(decided) == 15;
}
}
#endif

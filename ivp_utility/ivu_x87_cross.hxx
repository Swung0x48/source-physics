#ifndef IVP_U_X87_CROSS_INCLUDED
#define IVP_U_X87_CROSS_INCLUDED
#include <ivu_x87_vectors.hxx>

namespace
{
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
static IVP_X87_ROW_FN bool ivp_x87_cross_product_lanes(const double *a, const double *b, double *out)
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
// Accept only differences that fit binary64 exactly. That makes the
// p2 - p0 spill a no-op without losing the extended p1 - p0 edge.
static IVP_X87_ROW_FN bool ivp_x87_triangle_normal_lanes(const float *p0, const float *p1, const float *p2, double *out)
{
    const IVP_X87_Lanes from = lanes_three(p0);
    IVP_X87_Lane_Mask decided = lanes_loaded(from);
    const IVP_X87_Lanes first = lanes_exact_difference(lanes_three(p1), from, &decided), second = lanes_exact_difference(lanes_three(p2), from, &decided);
    IVP_X87_Lanes lo, error;
    const IVP_X87_Lanes product = lanes_cross(first, second, &lo, &error);
    return lanes_finish(out, product, lo, error, decided);
}
}
#endif

#ifndef IVP_RESIDUAL_INCLUDED
#define IVP_RESIDUAL_INCLUDED

#include <math.h>

#if IVP_X87_CERTIFICATES
#include <ivu_x87_rounded.hxx>

// The ignored column contributes its value without a multiplier. Include
// it before the only store, even when no active columns precede it.
inline bool ivp_try_active_sum(const double *delta, const double *row, const int *indices,
                               int count, double ignored, double *out)
{
    x87_cert_dd_t dot;
    if (x87_cert_input_safe(ignored) && x87_cert_dd_dot_indexed(delta, row, indices, count, &dot)
        && x87_cert_dd_to_double(x87_cert_dd_add_f64(dot, ignored), out)) return true;

    IVP_Rounded fp;
    IVP_Rounded::Register sum = fp.pair(0);
    for (int j = 0; j < count; ++j)
    {
        const int k = indices[j];
        sum = fp.add(sum, fp.product(delta[k], row[k]));
    }
    *out = fp.store_double(fp.add(sum, fp.load(ignored)));
    return fp.decided();
}
#endif

// Prove only the stability decision. Do not use this as a stored dot.
// Each product passes through at most count additions, two subtractions
// and a double store. For count <= 4096 the sum of the absolute products
// and offsets times 8(count + 4) binary64 units bounds both calculations
// and the rounding of the bound. The tiny floor covers subnormal terms.
inline bool ivp_small_residual(const double *row, const double *x, int count,
                               double b, double expected, double tolerance)
{
    if (count < 0 || count > 4096) return false;
    double sum = 0, size = fabs(b) + fabs(expected);
    for (int i = count - 1; i >= 0; --i)
    {
        const double product = row[i] * x[i];
        size += fabs(product);
        sum += product;
    }
    const double error = size * ((count + 4) / 1125899906842624.0) + 1e-280;
    return size < 1e200 && fabs((sum - b) - expected) + error < tolerance;
}

#endif

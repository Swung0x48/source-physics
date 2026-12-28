#ifndef IVP_SCALE_ROWS_INCLUDED
#define IVP_SCALE_ROWS_INCLUDED

#include <ivu_evaluation.hxx>
#if IVP_ENABLE_X87_EMULATION
// The reciprocal stays extended for both spans. The scale of a desired
// velocity vector, by contrast, must be stored before multiplication.
void ivp_scale_rows(IVP_DOUBLE divisor, IVP_DOUBLE *first, int first_count,
                    IVP_DOUBLE *second = 0, int second_count = 0,
                    IVP_X87_Control control = IVP_X87_Control::current());
#endif
#endif

#include "ext80_arithmetic_cases.hxx"
#include "x87_precision_cases.hxx"

extern "C" int ivp_ext80_arithmetic()
{
    return ivp_check_ext80_arithmetic() + ivp_check_x87_precision();
}

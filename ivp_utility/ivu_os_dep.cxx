// Copyright (C) Ipion Software GmbH 1999-2000. All rights reserved.

#include <cstring>
#include <ivu_types.hxx>

// WIN32 ---------------------------------------------------------------------

// returns 0 .. 1.0
IVP_FLOAT ivp_rand(int &seed)
{
    const uint next_seed = (uint)seed * 75U;
    std::memcpy(&seed, &next_seed, sizeof(seed));
    IVP_FLOAT res = (seed & 0xffff) / (float)0x10000;
    return res;
}

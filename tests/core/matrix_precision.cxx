#include <ivp_physics.hxx>
#include <ivu_fpu.hxx>
#include <stdio.h>

static unsigned reads;
static unsigned short control_word = 0x037f;

static unsigned short read_control_word()
{
    ++reads;
    return control_word;
}

static void write_control_word(unsigned short word)
{
    control_word = word;
}

#define CHECK(condition) do { if (!(condition)) { printf("Failed at line %d: %s\n", __LINE__, #condition); return 1; } } while (0)

int main()
{
    ivp_set_fpu_control_word_callbacks(read_control_word, write_control_word);
    IVP_U_Matrix a, b, inverse;
    a.init();
    a.set_elem(0, 0, 2);
    a.set_elem(0, 1, 1);
    a.set_elem(2, 2, 4);
    a.vv.set(5, 3, 8);
    reads = 0;
    CHECK(inverse.real_invert(&a) == IVP_OK);
    CHECK(reads == IVP_ENABLE_X87_EMULATION);
    CHECK(inverse.vv.k[0] == -1 && inverse.vv.k[1] == -3 && inverse.vv.k[2] == -2);

    b.init();
    b.set_elem(0, 1, 2);
    b.vv.set(1, 2, 1);
    reads = 0;
    a.mi2mult4(&b, &a);
    CHECK(reads == IVP_ENABLE_X87_EMULATION);
    CHECK(a.get_elem(0, 0) == 4 && a.get_elem(1, 0) == 2);
    CHECK(a.vv.k[0] == -1 && a.vv.k[1] == -1 && a.vv.k[2] == 4);

    b.set_elem(2, 2, 0);
    reads = 0;
    CHECK(b.real_invert() == IVP_FAULT);
    CHECK(reads == IVP_ENABLE_X87_EMULATION);

#if IVP_ENABLE_X87_EMULATION && !defined(IVP_NO_DOUBLE)
    // The upper-right inverse element is (1 + d) * (1 - d) - 1.
    const double d = 1.0 / 134217728.0;
    a.init();
    a.set_elem(0, 1, 1.0 + d);
    a.set_elem(0, 2, 1.0);
    a.set_elem(1, 2, 1.0 - d);
    CHECK(inverse.real_invert(&a) == IVP_OK);
    CHECK(inverse.get_elem(0, 2) == -d * d);
    {
        IVP_FPU_Precision_Scope scope(53);
        CHECK(inverse.real_invert(&a) == IVP_OK);
        CHECK(inverse.get_elem(0, 2) == 0.0);
    }
    CHECK(control_word == 0x037f);
#endif
    ivp_set_fpu_control_word_callbacks(0, 0);
    return 0;
}

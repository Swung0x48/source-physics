// Copyright (C) Ipion Software GmbH 1999-2000. All rights reserved.

#include <ivu_linear.hxx>
#if IVP_ENABLE_X87_EMULATION
#include <ivu_x87.hxx>
#include <ivu_x87_certified.hxx>
#endif
#include <ivu_libm.hxx>

#define IVP_QUAT_DELTA 1e-6f  // error tolerance

#if IVP_ENABLE_X87_EMULATION
static IVP_U_Float80 ivp_quat_square(IVP_X87_Arithmetic &fp,
    const IVP_U_Float80 &x, const IVP_U_Float80 &y,
    const IVP_U_Float80 &z, const IVP_U_Float80 &w)
{
    return fp.add(fp.add(fp.add(fp.multiply(x, x), fp.multiply(y, y)),
        fp.multiply(z, z)), fp.multiply(w, w));
}

static void ivp_quat_scale(IVP_X87_Arithmetic &fp, IVP_U_Quat *quat,
    const IVP_U_Float80 &factor)
{
    quat->x = fp.store_double(fp.multiply(factor, fp.load(quat->x)));
    quat->y = fp.store_double(fp.multiply(factor, fp.load(quat->y)));
    quat->z = fp.store_double(fp.multiply(factor, fp.load(quat->z)));
    quat->w = fp.store_double(fp.multiply(factor, fp.load(quat->w)));
}

// The square length as above for any arithmetic, and a quaternion's four numbers with what became of them.
template <class Fp>
static IVP_X87_FORCEINLINE auto ivp_quat_square(Fp &fp, const IVP_U_Quat &quat)
{
    const auto x = fp.load(quat.x), y = fp.load(quat.y), z = fp.load(quat.z), w = fp.load(quat.w);
    return fp.add(fp.add(fp.add(fp.multiply(x, x), fp.multiply(y, y)), fp.multiply(z, z)), fp.multiply(w, w));
}

struct IVP_Quat_Scaled
{
    double x, y, z, w;
    int64_t done;

    template <class Fp, class V>
    IVP_X87_FORCEINLINE void set(Fp &fp, const IVP_U_Quat &quat, const V &factor)
    {
        x = fp.store_double(fp.multiply(factor, fp.load(quat.x)));
        y = fp.store_double(fp.multiply(factor, fp.load(quat.y)));
        z = fp.store_double(fp.multiply(factor, fp.load(quat.z)));
        w = fp.store_double(fp.multiply(factor, fp.load(quat.w)));
        done = 1;
    }
    void write(IVP_U_Quat *quat) const
    {
        if (!done) return;
        quat->x = x;
        quat->y = y;
        quat->z = z;
        quat->w = w;
    }
};

template <class Fp, class V>
static IVP_X87_FORCEINLINE auto ivp_quat_sine_polynomial(Fp &fp, const V &angle)
{
    const auto cube = fp.multiply(fp.multiply(angle, angle), angle);
    return fp.subtract(angle, fp.multiply(cube, fp.load(1.0f / 6.0f)));
}
#endif

void IVP_U_Quat::get_angles(IVP_U_Float_Point *angles_out)
{
    IVP_DOUBLE f = 2.0f;
    angles_out->k[0] = f * IVP_Inline_Math::asind(x);
    angles_out->k[1] = f * IVP_Inline_Math::asind(y);
    angles_out->k[2] = f * IVP_Inline_Math::asind(z);
}

void IVP_U_Quat::set_fast_multiple(const IVP_U_Point *angles, IVP_DOUBLE factor)
{
    IVP_DOUBLE f = factor * .5f;
    x = IVP_Inline_Math::sind(angles->k[0] * f);
    y = IVP_Inline_Math::sind(angles->k[1] * f);
    z = IVP_Inline_Math::sind(angles->k[2] * f);

    IVP_DOUBLE n = x * x + y * y + z * z;                        //@@CB
    w = IVP_Inline_Math::sqrtd(1.0f - ((n > 1.0f) ? 1.0f : n));  //@@CB
    //	w = IVP_Inline_Math::sqrtd(1.0f - n);
}

// RVA 0x18F80 stores binary64 components, retaining the float 1/6 constant.
inline IVP_DOUBLE ivp_very_fast_sin(IVP_DOUBLE x)
{
    return x - x * x * x * (1.0f / 6.0f);
}

void IVP_U_Quat::set_very_fast_multiple(const IVP_U_Float_Point *angles, IVP_DOUBLE factor)
{
#if IVP_ENABLE_X87_EMULATION
    *this = ivp_x87_evaluate<IVP_U_Quat>("small rotation", [&](auto &fp, IVP_U_Quat &out) {
        const auto half_factor = fp.multiply(fp.load(factor), fp.load(0.5));
        out.x = fp.store_double(ivp_quat_sine_polynomial(fp, fp.multiply(fp.load(angles->k[0]), half_factor)));
        out.y = fp.store_double(ivp_quat_sine_polynomial(fp, fp.multiply(fp.load(angles->k[1]), half_factor)));
        const auto wide_z = ivp_quat_sine_polynomial(fp, fp.multiply(half_factor, fp.load(angles->k[2])));
        out.z = fp.store_double(wide_z);
        const auto square = fp.add(fp.add(fp.multiply(wide_z, wide_z),
            fp.multiply(fp.load(out.y), fp.load(out.y))), fp.multiply(fp.load(out.x), fp.load(out.x)));
        out.w = fp.store_double(fp.square_root(fp.subtract(fp.load(1.0), square)));
    });
#else
    IVP_DOUBLE f = factor * .5f;
    x = ivp_very_fast_sin(angles->k[0] * f);
    y = ivp_very_fast_sin(angles->k[1] * f);
    z = ivp_very_fast_sin(angles->k[2] * f);
    w = IVP_Inline_Math::sqrtd(1.0 - (z * z + y * y + x * x));
#endif
}

void IVP_U_Quat::set_fast_multiple_with_clip(const IVP_U_Float_Point *angles, IVP_DOUBLE factor)
{
#if IVP_ENABLE_X87_EMULATION
    *this = ivp_x87_evaluate<IVP_U_Quat>("rotation of a step", [&](auto &fp, IVP_U_Quat &out) {
        const auto one = fp.load(1.0);
        const auto half_factor = fp.multiply(fp.load(factor), fp.load(0.5));
        out.x = fp.store_double(fp.sine(fp.multiply(fp.load(angles->k[0]), half_factor)));
        out.y = fp.store_double(fp.sine(fp.multiply(fp.load(angles->k[1]), half_factor)));
        auto wide_z = fp.sine(fp.multiply(half_factor, fp.load(angles->k[2])));
        out.z = fp.store_double(wide_z);
        auto square = fp.add(fp.add(fp.multiply(fp.load(out.x), fp.load(out.x)),
            fp.multiply(fp.load(out.y), fp.load(out.y))), fp.multiply(wide_z, wide_z));
        if (fp.compare(square, one) == IVP_X87_Arithmetic::GREATER)
        {
            const auto scale = fp.divide(fp.load(1.0 - P_RES_EPS), fp.square_root(square));
            out.x = fp.store_double(fp.multiply(scale, fp.load(out.x)));
            out.y = fp.store_double(fp.multiply(scale, fp.load(out.y)));
            wide_z = fp.multiply(scale, fp.load(out.z));
            out.z = fp.store_double(wide_z);
            square = fp.add(fp.add(fp.multiply(wide_z, wide_z),
                fp.multiply(fp.load(out.y), fp.load(out.y))), fp.multiply(fp.load(out.x), fp.load(out.x)));
        }
        out.w = fp.store_double(fp.square_root(fp.subtract(one, square)));
    });
#else
    IVP_DOUBLE f = factor * .5f;
    x = IVP_Inline_Math::ivp_sinf(angles->k[0] * f);
    y = IVP_Inline_Math::ivp_sinf(angles->k[1] * f);
    z = IVP_Inline_Math::ivp_sinf(angles->k[2] * f);

    IVP_DOUBLE qlen = x * x + y * y + z * z;
    if (qlen > 1.0f)
    {  // reverse quat needed
        IVP_DOUBLE ilen = (1.0f - P_RES_EPS) / IVP_Inline_Math::sqrtd(qlen);
        x *= ilen;
        y *= ilen;
        z *= ilen;
        qlen = x * x + y * y + z * z;
    }
    w = IVP_Inline_Math::sqrtd(1.0f - qlen);
#endif
}

void IVP_U_Quat::set(IVP_DOUBLE rot_x, IVP_DOUBLE rot_y, IVP_DOUBLE rot_z)
{
    IVP_DOUBLE f = .5f;
    x = IVP_Inline_Math::sind(rot_x * f);
    y = IVP_Inline_Math::sind(rot_y * f);
    z = IVP_Inline_Math::sind(rot_z * f);
    IVP_DOUBLE qlen_set = x * x + y * y + z * z;
    w = (qlen_set < 1.0f) ? IVP_Inline_Math::sqrtd(1.0f - qlen_set) : 0.0f;
}

void IVP_U_Quat::set_matrix(IVP_DOUBLE m[4][4]) const
{
    const IVP_U_Quat *quat = this;
    IVP_DOUBLE wx, wy, wz, xx, yy, yz, xy, xz, zz, x2, y2, z2;

    x2 = quat->x + quat->x; y2 = quat->y + quat->y; z2 = quat->z + quat->z;
    xx = quat->x * x2; xy = quat->x * y2; xz = quat->x * z2;
    yy = quat->y * y2; yz = quat->y * z2; zz = quat->z * z2;
    wx = quat->w * x2; wy = quat->w * y2; wz = quat->w * z2;

    m[0][0] = 1.0f - (yy + zz);
    m[0][1] = xy - wz;
    m[0][2] = xz + wy;
    m[0][3] = 0.0f;

    m[1][0] = xy + wz;
    m[1][1] = 1.0f - (xx + zz);
    m[1][2] = yz - wx;
    m[1][3] = 0.0f;

    m[2][0] = xz - wy;
    m[2][1] = yz + wx;
    m[2][2] = 1.0f - (xx + yy);
    m[2][3] = 0.0f;

    m[3][0] = 0.0f;
    m[3][1] = 0.0f;
    m[3][2] = 0.0f;
    m[3][3] = 1.0f;
}

void IVP_U_Quat::set_matrix(IVP_U_Matrix3 *mat) const
{
#if IVP_ENABLE_X87_EMULATION
    struct Elements { IVP_DOUBLE k[3][3]; };
    const double numbers[4] = {x, y, z, w};
    const Elements elements = ivp_x87_evaluate_lanes<Elements>("quat to matrix", IVP_X87_LANES_CALL(ivp_x87_quat_matrix_lanes(numbers, out.k)), [&](auto &fp, Elements &result) {
        const auto one = fp.load(1.0);
        // A load is exact, so each component is loaded once (the original reloads
        // them from memory; the values are the same).
        const auto qx = fp.load(x), qy = fp.load(y), qz = fp.load(z), qw = fp.load(w);
        const auto x2 = fp.round_double(fp.add(qx, qx));
        const auto y2 = fp.round_double(fp.add(qy, qy));
        const auto z2 = fp.add(qz, qz);
        const auto xx = fp.round_double(fp.multiply(x2, qx));
        const auto xy = fp.round_double(fp.multiply(y2, qx));
        const auto xz = fp.round_double(fp.multiply(z2, qx));
        const auto yy = fp.round_double(fp.multiply(y2, qy));
        const auto yz = fp.round_double(fp.multiply(z2, qy));
        const auto zz = fp.round_double(fp.multiply(z2, qz));
        const auto wx = fp.round_double(fp.multiply(x2, qw));
        const auto wy = fp.round_double(fp.multiply(y2, qw));
        const auto wz = ivp_x87_multiply_exactly(fp, qw, z2);
        result.k[0][0] = fp.store_double(fp.subtract(one, fp.add(zz, yy)));
        result.k[0][1] = fp.store_double(fp.subtract(xy, wz));
        result.k[0][2] = fp.store_double(fp.add(wy, xz));
        result.k[1][0] = fp.store_double(fp.add(wz, xy));
        result.k[1][1] = fp.store_double(fp.subtract(one, fp.add(zz, xx)));
        result.k[1][2] = fp.store_double(fp.subtract(yz, wx));
        result.k[2][0] = fp.store_double(fp.subtract(xz, wy));
        result.k[2][1] = fp.store_double(fp.add(wx, yz));
        result.k[2][2] = fp.store_double(fp.subtract(one, fp.add(yy, xx)));
    });
    for (int row = 0; row < 3; ++row)
        for (int col = 0; col < 3; ++col)
            mat->set_elem(row, col, elements.k[row][col]);
#elif !defined(IVP_USE_PS2_VU0_)
    const IVP_U_Quat *quat = this;
    IVP_DOUBLE wx, wy, wz, xx, yy, yz, xy, xz, zz, x2, y2, z2;

  x2 = quat->x + quat->x; y2 = quat->y + quat->y; z2 = quat->z + quat->z;
  xx = quat->x * x2; xy = quat->x * y2; xz = quat->x * z2;
  yy = quat->y * y2; yz = quat->y * z2; zz = quat->z * z2;
  wx = quat->w * x2; wy = quat->w * y2; wz = quat->w * z2;

    mat->set_elem(0, 0, 1.0f - (yy + zz));
    mat->set_elem(0, 1, xy - wz);
    mat->set_elem(0, 2, xz + wy);

    mat->set_elem(1, 0, xy + wz);
    mat->set_elem(1, 1, 1.0f - (xx + zz));
    mat->set_elem(1, 2, yz - wx);

    mat->set_elem(2, 0, xz - wy);
    mat->set_elem(2, 1, yz + wx);
    mat->set_elem(2, 2, 1.0f - (xx + yy));
#else
   	asm __volatile__
	("
	    lqc2    vf4,0x0(%1)   #quat
	    vadd.xyzw vf5, vf4, vf4	    # vf5 x2,y2,z2,w2
	    vaddw.xyz vf10,vf0,vf0	    # vf10  1 1 1 2
	    #nop
	    #nop

	    vmulw.xyzw vf9, vf4, vf5	    # vf9 wx,wy,wz,ww
	    vmulx.xyzw vf6, vf4, vf5	    # vf6 xx,xy,xz,xw
	    vmuly.xyzw vf7, vf4, vf5	    # vf7 yx,yy,yz,yw
	    vmulz.xyzw vf8, vf4, vf5	    # vf8 zx,zy,zz,zw

	    vsubz.y  vf12, vf6, vf9	    # xy - wz
	    vaddz.x  vf13, vf7, vf9	    # xy + wz
	    vsuby.x  vf14, vf8, vf9	    # xz - wy

	    vsuby.x  vf12, vf10, vf7	    # 1.0 - yy
	    vsubx.y  vf13, vf10, vf6	    # 1.0 - xx
	    vsubx.z  vf14, vf10, vf6	    # 1.0 - xx

	    vaddy.z  vf12, vf6, vf9	    # xz + wy
	    vsubx.z  vf13, vf7, vf9	    # yz - wx
	    vaddx.y  vf14, vf8, vf9	    # yz + wx

	    vsubz.x  vf12, vf12, vf8	    # 1.0 - yy - zz
	    vsubz.y  vf13, vf13, vf8	    # 1.0 - xx - zz
	    vsuby.z  vf14, vf14, vf7	    # 1.0 - xx - yy	    

		
	    sqc2    vf12,0x0(%0)
	    sqc2    vf13,0x10(%0)
	    sqc2    vf14,0x20(%0)
	"
	: /*no output */
	: "r" (mat) , "r" (this)
	: "memory" );
#endif
}

//  Comments: remember matrix (in OGL) is represented in COLUMN major form
void IVP_U_Quat::set_quaternion(const IVP_U_Matrix3 *mat)
{
#if IVP_ENABLE_X87_EMULATION
    IVP_X87_Arithmetic fp(IVP_X87_Control::current());
    const IVP_U_Float80 zero = fp.load(0.0), one = fp.load(1.0), half = fp.load(0.5);
    const IVP_U_Float80 trace = fp.add(fp.add(fp.load(mat->get_elem(2, 2)),
        fp.load(mat->get_elem(0, 0))), fp.load(mat->get_elem(1, 1)));
    if (fp.compare(trace, zero) == IVP_X87_Arithmetic::GREATER)
    {
        const IVP_U_Float80 root = fp.square_root(fp.add(trace, one));
        w = fp.store_double(fp.multiply(root, half));
        const IVP_U_Float80 scale = fp.divide(half, root);
        x = fp.store_double(fp.multiply(fp.subtract(fp.load(mat->get_elem(2, 1)), fp.load(mat->get_elem(1, 2))), scale));
        y = fp.store_double(fp.multiply(fp.subtract(fp.load(mat->get_elem(0, 2)), fp.load(mat->get_elem(2, 0))), scale));
        z = fp.store_double(fp.multiply(fp.subtract(fp.load(mat->get_elem(1, 0)), fp.load(mat->get_elem(0, 1))), scale));
    }
    else
    {
        int i = 0;
        if (mat->get_elem(1, 1) > mat->get_elem(0, 0)) i = 1;
        if (mat->get_elem(2, 2) > mat->get_elem(i, i)) i = 2;
        const int next[3] = { 1, 2, 0 };
        const int j = next[i], k = next[j];
        const IVP_U_Float80 root = fp.square_root(fp.add(fp.subtract(fp.load(mat->get_elem(i, i)),
            fp.add(fp.load(mat->get_elem(k, k)), fp.load(mat->get_elem(j, j)))), one));
        IVP_DOUBLE components[3];
        components[i] = fp.store_double(fp.multiply(root, half));
        const IVP_X87_Arithmetic::Relation relation = fp.compare(root, zero);
        const IVP_U_Float80 scale = relation == IVP_X87_Arithmetic::EQUAL || relation == IVP_X87_Arithmetic::UNORDERED ?
            root : fp.divide(half, root);
        w = fp.store_double(fp.multiply(fp.subtract(fp.load(mat->get_elem(k, j)), fp.load(mat->get_elem(j, k))), scale));
        components[j] = fp.store_double(fp.multiply(fp.add(fp.load(mat->get_elem(j, i)), fp.load(mat->get_elem(i, j))), scale));
        components[k] = fp.store_double(fp.multiply(fp.add(fp.load(mat->get_elem(k, i)), fp.load(mat->get_elem(i, k))), scale));
        x = components[0]; y = components[1]; z = components[2];
    }
    normize_quat();
#else


    IVP_U_Quat *quat = this;
    const IVP_U_Matrix3 &m = *mat;

    IVP_DOUBLE tr = m.get_elem(0, 0) + m.get_elem(1, 1) + m.get_elem(2, 2);

    // check the diagonal

    if (tr > 0.0f)
    {
        IVP_DOUBLE s = IVP_Inline_Math::sqrtd(tr + 1.0f);

        quat->w = 0.5f * s;

        s = 0.5f / s;

        quat->x = (m.get_elem(2, 1) - m.get_elem(1, 2)) * s;
        quat->y = (m.get_elem(0, 2) - m.get_elem(2, 0)) * s;
        quat->z = (m.get_elem(1, 0) - m.get_elem(0, 1)) * s;
    }
    else
    {

        // diagonal is negative
        IVP_DOUBLE q[4];
        int i, j, k;
        int nxt[3] = {1, 2, 0};

        i = 0;

        if (m.get_elem(1, 1) > m.get_elem(0, 0))
            i = 1;
        if (m.get_elem(2, 2) > m.get_elem(i, i))
            i = 2;

        j = nxt[i];
        k = nxt[j];

        IVP_DOUBLE s =
            IVP_Inline_Math::sqrtd(m.get_elem(i, i) - (m.get_elem(j, j) + m.get_elem(k, k)) + 1.0f);

        q[i] = s * 0.5f;

        if (s != 0.0f)
            s = 0.5f / s;  // knappe Abfrage?

        q[3] = (m.get_elem(k, j) - m.get_elem(j, k)) * s;
        q[j] = (m.get_elem(j, i) + m.get_elem(i, j)) * s;
        q[k] = (m.get_elem(k, i) + m.get_elem(i, k)) * s;

        quat->x = q[0];
        quat->y = q[1];
        quat->z = q[2];
        quat->w = q[3];
    }
    quat->normize_quat();
#endif
}

//  Comments: remember matrix (in OGL) is represented in COLUMN major form
void IVP_U_Quat::set_quaternion(const IVP_DOUBLE m[4][4])
{
    IVP_U_Quat *quat = this;
    IVP_DOUBLE tr, s;

    tr = m[0][0] + m[1][1] + m[2][2];

    // check the diagonal

    if (tr > 0.0f)
    {
        s = IVP_Inline_Math::sqrtd(tr + 1.0f);

        quat->w = s * .5f;

        s = 0.5f / s;

        quat->x = (m[1][2] - m[2][1]) * s;
        quat->y = (m[2][0] - m[0][2]) * s;
        quat->z = (m[0][1] - m[1][0]) * s;
    }
    else
    {
        IVP_DOUBLE q[4];
        int i, j, k;

        int nxt[3] = {1, 2, 0};

        // diagonal is negative

        i = 0;

        if (m[1][1] > m[0][0])
            i = 1;
        if (m[2][2] > m[i][i])
            i = 2;

        j = nxt[i];
        k = nxt[j];

        s = IVP_Inline_Math::sqrtd((m[i][i] - (m[j][j] + m[k][k])) + 1.0f);

        q[i] = s * 0.5f;

        if (s != 0.0f)
            s = 0.5f / s;

        q[3] = (m[j][k] - m[k][j]) * s;
        q[j] = (m[i][j] + m[j][i]) * s;
        q[k] = (m[i][k] + m[k][i]) * s;

        quat->x = q[0];
        quat->y = q[1];
        quat->z = q[2];
        quat->w = q[3];
    }
}

// **************************************************************************
//  Action:	Smoothly (spherically, shortest path on a quaternion sphere)
//			interpolates between two UNIT quaternion positions
//
//		slerp(p,q,t) = (p*sin((1-t)*omega) + q*sin(t*omega)) / sin(omega)
//
//***********************************************************************EDOC*/

void IVP_U_Quat::set_interpolate_smoothly(const IVP_U_Quat *from, const IVP_U_Quat *to, IVP_DOUBLE t)
{
    IVP_U_Quat *res = this;

    IVP_DOUBLE cosom;
    IVP_FLOAT sign;
    int spherical=0;
#if IVP_ENABLE_X87_EMULATION
    struct Cosine { IVP_DOUBLE value; IVP_FLOAT sign; int32_t spherical; };
    const Cosine angle = ivp_x87_evaluate_lanes<Cosine>("interpolation cosine",
        IVP_X87_LANES_CALL(ivp_x87_quat_cosine_lanes(&from->x, &to->x, 1.0 - 0.001f, &out.value, &out.sign, &out.spherical)), [&](auto &fp, Cosine &result) {
        auto cosine = fp.add(fp.add(fp.add(
            fp.multiply(fp.load(from->z), fp.load(to->z)),
            fp.multiply(fp.load(from->y), fp.load(to->y))),
            fp.multiply(fp.load(to->w), fp.load(from->w))),
            fp.multiply(fp.load(from->x), fp.load(to->x)));
        result.sign = fp.compare(cosine, fp.load(0.0)) == IVP_X87_Arithmetic::GREATER ? 1.0f : -1.0f;
        if (result.sign < 0.0f) cosine = fp.negate(cosine);
        result.value = fp.store_double(cosine);
        const IVP_X87_Arithmetic::Relation relation = fp.compare(cosine, fp.load(1.0 - 0.001f));
        result.spherical = relation == IVP_X87_Arithmetic::LESS || relation == IVP_X87_Arithmetic::UNORDERED;
    });
    cosom = angle.value;
    sign = angle.sign;
    spherical = angle.spherical;
#else
    cosom=from->z*to->z+from->y*to->y+from->w*to->w+from->x*to->x;
    sign=cosom>0.0 ? 1.0f : -1.0f;
    if(sign<0.0f) cosom=-cosom;
    spherical=cosom<1.0-0.001f;
#endif
    if (spherical)
    {  // 0.033 * 180/PI  degrees
#if IVP_ENABLE_X87_EMULATION
        const IVP_DOUBLE omega = IVP_Inline_Math::acosd(cosom);
        *res = ivp_x87_evaluate<IVP_U_Quat>("interpolation", [&](auto &fp, IVP_U_Quat &out) {
            const auto one = fp.load(1.0);
            const auto inverse = fp.divide(one,
                fp.square_root(fp.subtract(one, ivp_x87_multiply_exactly(fp, fp.load(cosom), fp.load(cosom)))));
            const IVP_DOUBLE inverse_sine = fp.store_double(inverse);
            const auto scale0 = fp.multiply(inverse, fp.sine(
                fp.multiply(fp.subtract(one, fp.load(t)), fp.load(omega))));
            const auto scale1 = fp.multiply(fp.multiply(fp.sine(
                fp.multiply(fp.load(omega), fp.load(t))), fp.load(sign)), fp.load(inverse_sine));
            out.x = fp.store_double(fp.add(fp.multiply(scale0, fp.load(from->x)), fp.multiply(scale1, fp.load(to->x))));
            out.y = fp.store_double(fp.add(fp.multiply(scale0, fp.load(from->y)), fp.multiply(scale1, fp.load(to->y))));
            out.z = fp.store_double(fp.add(fp.multiply(scale0, fp.load(from->z)), fp.multiply(scale1, fp.load(to->z))));
            out.w = fp.store_double(fp.add(fp.multiply(scale1, fp.load(to->w)), fp.multiply(scale0, fp.load(from->w))));
        });
#else
        IVP_DOUBLE scale0, scale1;
        // standard case (slerp)
        IVP_DOUBLE omega = IVP_Inline_Math::acosd(cosom);
        IVP_DOUBLE i_sinom = 1.0f / IVP_Inline_Math::sqrtd(1.0f - cosom * cosom);
        // IVP_DOUBLE i_sinom = 1.0f / IVP_Inline_Math::sind(omega);
        scale0 = IVP_Inline_Math::sind((1.0f - t) * omega) * i_sinom;
        scale1 = IVP_Inline_Math::sind(t * omega) * i_sinom * sign;
        // calculate final values
        res->x = scale0 * from->x + scale1 * to->x;
        res->y = scale0 * from->y + scale1 * to->y;
        res->z = scale0 * from->z + scale1 * to->z;
        res->w = scale0 * from->w + scale1 * to->w;
#endif
#if 0
	IVP_DOUBLE len = res->acos_quat(res);
	printf("angle quat_error: %G %G %G	\n", t,cosom,  1.0f - len);
#endif
    }
    else
    {
#if IVP_ENABLE_X87_EMULATION
        ivp_x87_evaluate_lanes<IVP_Quat_Scaled>("interpolation", IVP_X87_LANES_CALL((out.done = 1, ivp_x87_quat_between_lanes(&from->x, &to->x, t, sign, &out.x))), [&](auto &fp, IVP_Quat_Scaled &result) {
            const auto time = fp.load(t);
            const auto direction = fp.load(sign);
            const auto between = [&](double start, double end) {
                const auto first = fp.load(start);
                return fp.add(fp.multiply(fp.subtract(fp.multiply(direction, fp.load(end)), first), time), first);
            };
            const auto wide_w = between(from->w, to->w);
            IVP_U_Quat linear;
            linear.x = fp.store_double(between(from->x, to->x)); linear.y = fp.store_double(between(from->y, to->y));
            linear.z = fp.store_double(between(from->z, to->z)); linear.w = fp.store_double(wide_w);
            const auto x = fp.load(linear.x), y = fp.load(linear.y), z = fp.load(linear.z);
            const auto half = fp.load(0.5);
            const auto square_half = fp.multiply(fp.add(ivp_x87_dot3(fp, x, x, y, y, z, z), fp.multiply(wide_w, wide_w)), half);
            auto factor = fp.subtract(fp.load(1.5), square_half);
            for (int i = 0; i < 2; ++i)
                factor = fp.add(factor, fp.subtract(half, fp.multiply(fp.multiply(factor, factor), square_half)));
            result.set(fp, linear, factor);
        }).write(res);
#else
        // "from" and "to" quaternions are very close
        //  ... so we can do a linear interpolation
        // calculate final values
        res->x = from->x + t * (sign * to->x - from->x);
        res->y = from->y + t * (sign * to->y - from->y);
        res->z = from->z + t * (sign * to->z - from->z);
        res->w = from->w + t * (sign * to->w - from->w);
        res->normize_correct_step(3);
#endif
    }
}

/*SDOC***********************************************************************

  Name:		set_interpolate_linear

  Action:   Linearly interpolates between two quaternion positions

  Comments: fast but not as nearly as smooth as set_interpolate_smoothly

  ***/

void IVP_U_Quat::set_interpolate_linear(const IVP_U_Quat *from, const IVP_U_Quat *to, IVP_DOUBLE t)
{
    IVP_DOUBLE to1[4];
    IVP_DOUBLE cosom;
    IVP_DOUBLE scale0, scale1;

    IVP_U_Quat *res = this;

    // calc cosine
    cosom = from->x * to->x + from->y * to->y + from->z * to->z + from->w * to->w;

    // adjust signs (if necessary)
    if (cosom < 0.0f)
    {
        to1[0] = -to->x;
        to1[1] = -to->y;
        to1[2] = -to->z;
        to1[3] = -to->w;
    }
    else
    {

        to1[0] = to->x;
        to1[1] = to->y;
        to1[2] = to->z;
        to1[3] = to->w;
    }

    // interpolate linearly
    scale0 = 1.0f - t;
    scale1 = t;

    // calculate final values
    res->x = scale0 * from->x + scale1 * to1[0];
    res->y = scale0 * from->y + scale1 * to1[1];
    res->z = scale0 * from->z + scale1 * to1[2];
    res->w = scale0 * from->w + scale1 * to1[3];
}

/*SDOC***********************************************************************

  Name:		gluQuatNormalize_EXT

  Action:   Normalizes quaternion (i.e. w^2 + x^2 + y^2 + z^2 = 1)

  Params:   GL_QUAT* (quaternion)

***********************************************************************EDOC*/
void IVP_U_Quat::normize_quat()
{
#if IVP_ENABLE_X87_EMULATION
    ivp_x87_evaluate<IVP_Quat_Scaled>("quat normize", [&](auto &fp, IVP_Quat_Scaled &result) {
        const auto square = ivp_quat_square(fp, *this);
        if (fp.compare(square, fp.load(P_DOUBLE_EPS)) == IVP_X87_Arithmetic::GREATER)
            result.set(fp, *this, fp.divide(fp.load(1.0), fp.square_root(square)));
    }).write(this);
#else
    IVP_DOUBLE dist, square;
    IVP_U_Quat *quat = this;
    square = quat->x * quat->x + quat->y * quat->y + quat->z * quat->z + quat->w * quat->w;

    if (square > P_DOUBLE_EPS)
    {
        dist = (IVP_DOUBLE)(1.0f / IVP_Inline_Math::sqrtd(square));
        quat->x *= dist;
        quat->y *= dist;
        quat->z *= dist;
        quat->w *= dist;
    }
#endif
}

void IVP_U_Quat::fast_normize_quat()
{
#if IVP_ENABLE_X87_EMULATION
    ivp_x87_evaluate<IVP_Quat_Scaled>("quat fast normize", [&](auto &fp, IVP_Quat_Scaled &result) {
        const auto square = fp.load(fp.store_double(ivp_quat_square(fp, *this)));
        const auto one = fp.load(1.0), half = fp.load(0.5), tolerance = fp.load(P_DOUBLE_RES);
        if (fp.compare(fp.absolute(fp.subtract(one, square)), tolerance) != IVP_X87_Arithmetic::GREATER)
            return;
        auto factor = fp.subtract(fp.load(1.5), fp.multiply(square, half));
        do
        {
            factor = fp.add(factor, fp.multiply(fp.subtract(one,
                fp.multiply(fp.multiply(factor, factor), square)), half));
        } while (fp.compare(fp.absolute(fp.subtract(one,
            fp.multiply(fp.multiply(factor, factor), square))), tolerance) == IVP_X87_Arithmetic::GREATER);
        result.set(fp, *this, factor);
    }).write(this);
#else
    IVP_DOUBLE square;
    IVP_U_Quat *quat = this;
    square = quat->x * quat->x + quat->y * quat->y + quat->z * quat->z + quat->w * quat->w;
    if (IVP_Inline_Math::fabsd(1.0f - (square)) > P_DOUBLE_RES)
    {
        IVP_DOUBLE factor = 1.5f - 0.5f * square;
        goto loop;
        while (IVP_Inline_Math::fabsd(1.0f - (factor * factor * square)) > P_DOUBLE_RES)
        {
        loop:
            factor += 0.5f * (1.0f - (factor * factor * square));
        }
        quat->x *= factor;
        quat->y *= factor;
        quat->z *= factor;
        quat->w *= factor;
    }
#endif
}

/*SDOC***********************************************************************

  Name:		gluQuatInverse_EXT

  Action:   Inverts quaternion's rotation ( q^(-1) )

  Params:   GL_QUAT* (quaternion)

  Returns:  nothing

  Comments: none
Returns the inverse of the quaternion (1/q).  check conjugate
***********************************************************************EDOC*/
void IVP_U_Quat::invert_quat()
{
    IVP_U_Quat *quat = this;
    IVP_DOUBLE norm, invNorm;

    norm = quat->x * quat->x + quat->y * quat->y + quat->z * quat->z + quat->w * quat->w;

    invNorm = (IVP_DOUBLE)(1.0f / norm);

    quat->x = -quat->x * invNorm;
    quat->y = -quat->y * invNorm;
    quat->z = -quat->z * invNorm;
    quat->w = quat->w * invNorm;
}

void IVP_U_Quat::set_invert_unit_quat(const IVP_U_Quat *q1)
{
    IVP_U_Quat *quat = this;

    quat->x = -q1->x;
    quat->y = -q1->y;
    quat->z = -q1->z;
    quat->w = q1->w;
}

/************************************************************************

  Name:		set_from_rotation_vectors

  Action:   Constructs quaternion to rotate from one direction vector to
            another

  Params:   GLIVP_FLOAT (x1, y1, z1 - from vector),
            GLIVP_FLOAT (x2, y2, z2 - to vector), GL_QUAT* (resulting quaternion)

  Returns:  nothing

  Comments: Two vectors have to be UNIT vectors (so make sure you normalize
            them before calling this function

************************************************************************/
void IVP_U_Quat::set_from_rotation_vectors(IVP_DOUBLE x1, IVP_DOUBLE y1, IVP_DOUBLE z1, IVP_DOUBLE x2, IVP_DOUBLE y2, IVP_DOUBLE z2)
{
    IVP_U_Quat *quat = this;
    IVP_DOUBLE tx, ty, tz, temp, dist;

    IVP_DOUBLE cost, len, ss;

    // get dot product of two vectors
    IVP_DOUBLE s1, s2, s3;
    s2 = y2 * y1;
    s3 = z1 * z2;
    s1 = x1 * x2;
    cost = s1 + s2 + s3;

    // check if parallel
    if (cost > 0.99999f)
    {
        quat->x = quat->y = quat->z = 0.0f;
        quat->w = 1.0f;
        return;
    }
    else if (cost < -0.99999f)
    {  // check if opposite

        // check if we can use cross product of from vector with [1, 0, 0]
        tx = 0.0f;
        ty = x1;
        tz = -y1;

        len = IVP_Inline_Math::sqrtd(ty * ty + tz * tz);

        if (len < IVP_QUAT_DELTA)
        {
            // nope! we need cross product of from vector with [0, 1, 0]
            tx = -z1;
            ty = 0.0f;
            tz = x1;
        }

        // normalize
        temp = tx * tx + ty * ty + tz * tz;

        dist = (IVP_DOUBLE)(1.0f / IVP_Inline_Math::sqrtd(temp));

        tx *= dist;
        ty *= dist;
        tz *= dist;

        quat->x = tx;
        quat->y = ty;
        quat->z = tz;
        quat->w = 0.0f;

        return;
    }

    // ... else we can just cross two vectors

    tx = y1 * z2 - z1 * y2;
    ty = z1 * x2 - x1 * z2;
    tz = x1 * y2 - y1 * x2;

    temp = tx * tx + ty * ty + tz * tz;

    dist = (IVP_DOUBLE)(1.0f / IVP_Inline_Math::sqrtd(temp));

    tx *= dist;
    ty *= dist;
    tz *= dist;

    // we have to use half-angle formulae (sin^2 t = ( 1 - cos (2t) ) /2)

    ss = (IVP_DOUBLE)IVP_Inline_Math::sqrtd(0.5f * (1.0f - cost));

    tx *= ss;
    ty *= ss;
    tz *= ss;

    // scale the axis to get the normalized quaternion
    quat->x = tx;
    quat->y = ty;
    quat->z = tz;

    // cos^2 t = ( 1 + cos (2t) ) / 2
    // w part is cosine of half the rotation angle
    quat->w = IVP_Inline_Math::sqrtd(0.5f * (1.0f + cost));
}

/*SDOC***********************************************************************

  Name:		gluQuatMul_EXT

  Action:   Multiplies two quaternions

  Params:   GL_QUAT ( q1 * q2 = res)

  Returns:  nothing

  Comments: NOTE: multiplication is not commutative

***********************************************************************EDOC*/
void IVP_U_Quat::set_mult_quat(const IVP_U_Quat *q1, const IVP_U_Quat *q2)
{
#if IVP_ENABLE_X87_EMULATION
    ivp_x87_evaluate<IVP_Quat_Scaled>("quat product", [&](auto &fp, IVP_Quat_Scaled &result) {
        const auto x1 = fp.load(q1->x), y1 = fp.load(q1->y), z1 = fp.load(q1->z), w1 = fp.load(q1->w);
        const auto x2 = fp.load(q2->x), y2 = fp.load(q2->y), z2 = fp.load(q2->z), w2 = fp.load(q2->w);
        result.x = fp.store_double(ivp_x87_quat_sum<false>(fp, x1, w2, z2, y1, w1, x2, z1, y2));
        result.y = fp.store_double(ivp_x87_quat_sum<false>(fp, w1, y2, w2, y1, z1, x2, z2, x1));
        result.z = fp.store_double(ivp_x87_quat_sum<false>(fp, w1, z2, x1, y2, z1, w2, x2, y1));
        result.w = fp.store_double(ivp_x87_quat_sum<true>(fp, w1, w2, x1, x2, y1, y2, z1, z2));
        result.done = 1;
    }).write(this);
#else
    this->inline_set_mult_quat(q1, q2);
#endif
}

/*SDOC***********************************************************************

  Name:		gluQuatDiv_EXT

  Action:   Divide two quaternions

  Params:   GL_QUAT* (q1 / q2 = res)

  Returns:  nothing

  Comments: none

***********************************************************************EDOC*/
void IVP_U_Quat::set_div_unit_quat(const IVP_U_Quat *q1, const IVP_U_Quat *q2)
{
    IVP_U_Quat *res = this;
    IVP_U_Quat q;
    q.set_invert_unit_quat(q2);
    res->inline_set_mult_quat(q1, &q);
}

void IVP_U_Quat::set_invert_mult(const IVP_U_Quat *q1, const IVP_U_Quat *q2)
{
    IVP_U_Quat *res = this;
    IVP_U_Quat q;
    q.set_invert_unit_quat(q1);
    // RVA 0x19620 inlines a different accumulation order from the ordinary
    // quaternion multiply at 0x1E7C0. It matters for small relative rotations.
#if IVP_ENABLE_X87_EMULATION
    // Retail 0x19620: every component is summed in ST and rounded once, at its
    // double store (zz, ww through a double temporary, xx, yy straight to res).
    ivp_x87_evaluate<IVP_Quat_Scaled>("quat inverse product", [&](auto &fp, IVP_Quat_Scaled &result) {
        const auto x1 = fp.load(q.x), y1 = fp.load(q.y), z1 = fp.load(q.z), w1 = fp.load(q.w);
        const auto x2 = fp.load(q2->x), y2 = fp.load(q2->y), z2 = fp.load(q2->z), w2 = fp.load(q2->w);
        result.x = fp.store_double(ivp_x87_quat_sum<false>(fp, y1, z2, w1, x2, x1, w2, z1, y2));
        result.y = fp.store_double(ivp_x87_quat_sum<false>(fp, z1, x2, y1, w2, w1, y2, x1, z2));
        result.z = fp.store_double(ivp_x87_quat_sum<false>(fp, w1, z2, z1, w2, x1, y2, y1, x2));
        result.w = fp.store_double(ivp_x87_quat_sum<true>(fp, w1, w2, x1, x2, y1, y2, z1, z2));
        result.done = 1;
    }).write(res);
#else
    const IVP_DOUBLE yy=q.z*q2->x+q.y*q2->w+q.w*q2->y-q.x*q2->z;
    const IVP_DOUBLE zz=q.w*q2->z+q.z*q2->w+q.x*q2->y-q.y*q2->x;
    const IVP_DOUBLE ww=q.w*q2->w-q.x*q2->x-q.y*q2->y-q.z*q2->z;
    const IVP_DOUBLE xx=q.y*q2->z+q.w*q2->x+q.x*q2->w-q.z*q2->y;
    res->x=xx; res->y=yy; res->z=zz; res->w=ww;
#endif
}

#if 0

/*SDOC***********************************************************************

  Name:		gluEulerToQuat_EXT

  Action:   Converts representation of a rotation from Euler angles to
            quaternion representation

  Params:   GLIVP_FLOAT (roll), GLIVP_FLOAT (pitch), GLIVP_FLOAT (yaw), GL_QUAT* (quat)

  Returns:  nothing

  Comments: remember:	roll  - rotation around X axis
                        pitch - rotation around Y axis
                        yaw   - rotation around Z axis

            rotations are performed in the following order:
                    yaw -> pitch -> roll

            Qfinal = Qyaw Qpitch Qroll

***********************************************************************EDOC*/
void APIENTRY gluEulerToQuat_EXT(GLIVP_FLOAT roll, GLIVP_FLOAT pitch, GLIVP_FLOAT yaw, GL_QUAT *quat)
{
    IVP_FLOAT cr, cp, cy, sr, sp, sy, cpcy, spsy;

    cr = ivp_libm::cosf(roll / 2);
    cp = ivp_libm::cosf(pitch / 2);
    cy = ivp_libm::cosf(yaw / 2);

    sr = ivp_libm::sinf(roll / 2);
    sp = ivp_libm::sinf(pitch / 2);
    sy = ivp_libm::sinf(yaw / 2);

    cpcy = cp * cy;
    spsy = sp * sy;

    quat->w = cr * cpcy + sr * spsy;
    quat->x = sr * cpcy - cr * spsy;
    quat->y = cr * sp * cy + sr * cp * sy;
    quat->z = cr * cp * sy - sr * sp * cy;
}

/*SDOC***********************************************************************

  Name:		gluQuatGetValue_EXT

  Action:   Disassembles quaternion to an axis and an angle

  Params:   GL_QUAT* (quaternion), GLIVP_FLOAT* (x, y, z - axis), GLIVP_FLOAT (angle)

  Returns:  nothing

  Comments: NOTE: vector has been split into x, y, z so that you do not have
            to change your vector library (i.e. greater portability)

            NOTE2: angle is in RADIANS

***********************************************************************EDOC*/
void APIENTRY gluQuatGetValue_EXT(GL_QUAT *quat, GLIVP_FLOAT *x, GLIVP_FLOAT *y, GLIVP_FLOAT *z, GLIVP_FLOAT *radians)
{
    GLIVP_FLOAT len;
    GLIVP_FLOAT tx, ty, tz;

    // cache variables
    tx = quat->x;
    ty = quat->y;
    tz = quat->z;

    len = tx * tx + ty * ty + tz * tz;

    if (len > IVP_QUAT_DELTA)
    {
        *x = tx * (1.0f / len);
        *y = ty * (1.0f / len);
        *z = tz * (1.0f / len);
        *radians = (GLIVP_FLOAT)(2.0f * acosf(quat->w));
    }

    else
    {
        *x = 0.0f;
        *y = 0.0f;
        *z = 1.0f;
        *radians = 0.0f;
    }
}

/*SDOC***********************************************************************

  Name:		gluQuatSetValue_EXT

  Action:   Assembles quaternion from an axis and an angle

  Params:   GL_QUAT* (quaternion), GLIVP_FLOAT (x, y, z - axis), GLIVP_FLOAT (angle)

  Returns:  nothing

  Comments: NOTE: vector has been split into x, y, z so that you do not have
            to change your vector library (i.e. greater portability)

            NOTE2: angle has to be in RADIANS

***********************************************************************EDOC*/
void APIENTRY gluQuatSetValue_EXT(GL_QUAT *quat, GLIVP_FLOAT x, GLIVP_FLOAT y, GLIVP_FLOAT z, GLIVP_FLOAT angle)
{
    GLIVP_FLOAT temp, dist;

    // normalize
    temp = x * x + y * y + z * z;

    dist = (GLIVP_FLOAT)(1.0f / IVP_Inline_Math::sqrtd(temp));

    x *= dist;
    y *= dist;
    z *= dist;

    quat->x = x;
    quat->y = y;
    quat->z = z;

    quat->w = (GLIVP_FLOAT)ivp_libm::cos(angle / 2.0f);
}

/*SDOC***********************************************************************

  Name:		gluQuatScaleAngle_EXT

  Action:   Scales the rotation angle of a quaternion

  Params:   GL_QUAT* (quaternion), GLIVP_FLOAT (scale value)

  Returns:  nothing

  Comments: none

***********************************************************************EDOC*/
void APIENTRY gluQuatScaleAngle_EXT(GL_QUAT *quat, GLIVP_FLOAT scale)
{
    GLIVP_FLOAT x, y, z;  // axis
    GLIVP_FLOAT angle;    // and angle

    gluQuatGetValue_EXT(quat, &x, &y, &z, &angle);

    gluQuatSetValue_EXT(quat, x, y, z, (angle * scale));
}

/*SDOC***********************************************************************

  Name:		gluQuatCopy_EXT

  Action:   copies q1 into q2

  Params:   GL_QUAT* (q1 and q2)

  Returns:  nothing

  Comments: none

***********************************************************************EDOC*/
void APIENTRY gluQuatCopy_EXT(GL_QUAT *q1, GL_QUAT *q2)
{
    q2->x = q1->x;
    q2->y = q1->y;
    q2->z = q1->z;
    q2->w = q1->w;
}

/*SDOC***********************************************************************

  Name:		gluQuatSquare_EXT

  Action:   Square quaternion

  Params:   GL_QUAT* (q1 * q1 = res)

  Returns:  nothing

  Comments: none

***********************************************************************EDOC*/
void APIENTRY gluQuatSquare_EXT(GL_QUAT *q1, GL_QUAT *res)
{
    GLIVP_FLOAT tt;

    tt = 2 * q1->w;
    res->x = tt * q1->x;
    res->y = tt * q1->y;
    res->z = tt * q1->z;
    res->w = (q1->w * q1->w - q1->x * q1->x - q1->y * q1->y - q1->z * q1->z);
}

/*SDOC***********************************************************************

  Name:		gluQuatSqrt_EXT

  Action:   Find square root of a quaternion

  Params:   GL_QUAT* (sqrt(q1) = res)

  Returns:  nothing

  Comments: none

***********************************************************************EDOC*/
void APIENTRY gluQuatSqrt_EXT(GL_QUAT *q1, GL_QUAT *res)
{
    GLIVP_FLOAT length, m, r1, r2;
    GL_QUAT r;

    length = IVP_Inline_Math::sqrtd(q1->w * q1->w + q1->x * q1->x + q1->y * q1->y);
    if (length != 0.0f)
        length = 1.0f / length;
    else
        length = 1.0f;

    r.x = q1->x * length;
    r.y = q1->z * length;
    r.z = 0.0f;
    r.w = q1->w * length;

    m = 1.0f / IVP_Inline_Math::sqrtd(r.w * r.w + r.x * r.x);
    r1 = IVP_Inline_Math::sqrtd((1.0f + r.y) * 0.5f);
    r2 = IVP_Inline_Math::sqrtd((1.0f - r.y) * 0.5f);

    res->x = IVP_Inline_Math::sqrtd(length) * r2 * r.x * m;
    res->y = IVP_Inline_Math::sqrtd(length) * r1;
    res->z = q1->z;
    res->w = IVP_Inline_Math::sqrtd(length) * r1 * r.w * m;
}

/*SDOC***********************************************************************

  Name:		gluQuatDot_EXT

  Action:   Computes the dot product of two unit quaternions

  Params:   GL_QUAT (first and second quaternion)

  Returns:  (GLIVP_FLOAT) Dot product

  Comments: Quaternion has to be normalized (i.e. it's a unit quaternion)

***********************************************************************EDOC*/
GLIVP_FLOAT APIENTRY gluQuatDot_EXT(GL_QUAT *q1, GL_QUAT *q2)
{
    return (GLIVP_FLOAT)(q1->w * q2->w + q1->x * q2->x + q1->y * q2->y + q1->z * q2->z);
}

/*SDOC***********************************************************************

  Name:		gluQuatLength_EXT

  Action:   Calculates the length of a quaternion

  Params:   GL_QUAT* (quaternion)

  Returns:  GLIVP_FLOAT (length)

  Comments: none

***********************************************************************EDOC*/
GLIVP_FLOAT APIENTRY gluQuatLength_EXT(GL_QUAT *q1)
{
    return IVP_Inline_Math::sqrtd(q1->w * q1->w + q1->x * q1->x + q1->y * q1->y + q1->z * q1->z);
}

/*SDOC***********************************************************************

  Name:		gluQuatNegate_EXT

  Action:   Negates vector part of a quaternion

  Params:   GL_QUAT (source and destination quaternion)

  Returns:  nothing

  Comments: Source quaternion does NOT have to be normalized

***********************************************************************EDOC*/
void APIENTRY gluQuatNegate_EXT(GL_QUAT *q1, GL_QUAT *q2)
{
    gluQuatCopy_EXT(q1, q2);

    gluQuatNormalize_EXT(q2);
    q2->x = -q2->x;
    q2->y = -q2->y;
    q2->z = -q2->z;
}

/*SDOC***********************************************************************

  Name:		gluQuatExp_EXT

  Action:   Calculates exponent of a quaternion

  Params:   GL_QUAT* (Source and destination quaternion)

  Returns:  nothing

  Comments: none

***********************************************************************EDOC*/
void APIENTRY gluQuatExp_EXT(GL_QUAT *q1, GL_QUAT *q2)
{
    GLIVP_FLOAT len1, len2;

    len1 = (GLIVP_FLOAT)IVP_Inline_Math::sqrtd(q1->x * q1->x + q1->y * q1->y + q1->z * q1->z);
    if (len1 > 0.0f)
        len2 = (GLIVP_FLOAT)ivp_libm::sin(len1) / len1;
    else
        len2 = 1.0f;

    q2->x = q1->x * len2;
    q2->y = q1->y * len2;
    q2->z = q1->z * len2;
    q2->w = ivp_libm::cos(len1);
}

/*SDOC***********************************************************************

  Name:		gluQuatLog_EXT

  Action:   Calculates natural logarithm of a quaternion

  Params:   GL_QUAT* (Source and destination quaternion)

  Returns:  nothing

  Comments: none

***********************************************************************EDOC*/
void APIENTRY gluQuatLog_EXT(GL_QUAT *q1, GL_QUAT *q2)
{
    GLIVP_FLOAT length;

    length = sqrt(q1->x * q1->x + q1->y * q1->y + q1->z * q1->z);

    // make sure we do not divide by 0
    if (q1->w != 0.0f)
        length = ivp_libm::atan(length / q1->w);
    else
        length = (GLIVP_FLOAT)IVP_PI / 2;

    q2->w = 0.0f;
    q2->x = q1->x * length;
    q2->y = q1->y * length;
    q2->z = q1->z * length;
}

/*SDOC***********************************************************************

  Name:		gluQuatLnDif_EXT

  Action:   Computes the "natural log difference" of two quaternions,
            q1 and q2 as  ln(qinv(q1)*q2)

  Params:   GL_QUAT* (Source quaternions  and a destination quaternion)

  Returns:  nothing

  Comments: none

***********************************************************************EDOC*/
void APIENTRY gluQuatLnDif_EXT(GL_QUAT *q1, GL_QUAT *q2, GL_QUAT *res)
{
    GL_QUAT inv, dif, temp;
    GLIVP_FLOAT len, len1, s;

    qt_inverse(a, &inv);
    qt_mul(&inv, b, &dif);
    len = sqrt(dif.x * dif.x + dif.y * dif.y + dif.z * dif.z);
    s = qt_dot(a, b);
    if (s != 0.0f)
        len1 = ivp_libm::atan(len / s);
    else
        len1 = IVP_PI / 2;
    if (len != 0.0f)
        len1 /= len;
    temp.w = 0.0f;
    temp.x = dif.x * len1;
    temp.y = dif.y * len1;
    temp.z = dif.z * len1;
    qt_copy(&temp, out);
}

// cleanup stuff we changed
#if defined(WIN32)
    #pragma warning(default : 4244)  // set it to default again
#endif
#endif

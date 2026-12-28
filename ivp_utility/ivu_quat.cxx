// Copyright (C) Ipion Software GmbH 1999-2000. All rights reserved.

#include <ivu_linear.hxx>
#if IVP_ENABLE_X87_EMULATION
#include <ivu_evaluation.hxx>
#if IVP_X87_CERTIFICATES && (defined(__x86_64__) || defined(_M_X64)) && !defined(IVP_NO_DOUBLE)
#define IVP_ROTATION_LANES 1
#include <ivu_x87_rotations.hxx>
#endif
#endif

#define IVP_QUAT_DELTA 1e-6f  // error tolerance

template <class T>
static inline T ivp_quat_square(const T &x, const T &y, const T &z, const T &w)
{
    return ivp_square3(x, y, z) + w * w;
}

#if IVP_ENABLE_X87_EMULATION
// Interpolation retains W in a register after storing the other components.
template <class T>
static inline IVP_U_Float80 ivp_quat_square(IVP_X87_Arithmetic &fp, const IVP_U_Quat *quat, const T &w)
{
    const IVP_X87_Value x(fp, quat->x), y(fp, quat->y), z(fp, quat->z), last(fp, w);
    return ivp_quat_square(x, y, z, last).value;
}

static void ivp_quat_scale(IVP_X87_Arithmetic &fp, IVP_U_Quat *quat,
    const IVP_U_Float80 &factor)
{
    quat->x = fp.store_double(fp.multiply(factor, fp.load(quat->x)));
    quat->y = fp.store_double(fp.multiply(factor, fp.load(quat->y)));
    quat->z = fp.store_double(fp.multiply(factor, fp.load(quat->z)));
    quat->w = fp.store_double(fp.multiply(factor, fp.load(quat->w)));
}

struct IVP_Quaternion_Normal
{
    const IVP_U_Quat *input;

    template <class Eval>
    void operator()(Eval &fp, IVP_DOUBLE *out) const
    {
        const IVP_DOUBLE v[4] = {input->x, input->y, input->z, input->w};
        const typename Eval::Value square = ivp_quat_square(fp(v[0]), fp(v[1]), fp(v[2]), fp(v[3]));
        if (square > fp(P_DOUBLE_EPS))
        {
            const typename Eval::Value scale = fp(1.0) / fp.square_root(square);
            for (int j = 0; j < 4; ++j) out[j] = fp.store_double(scale * fp(v[j]));
        }
        else
        {
            for (int j = 0; j < 4; ++j) out[j] = v[j];
        }
    }
};

static void ivp_quat_normize(const IVP_X87_Control &control, IVP_U_Quat *quat)
{
    const IVP_Quaternion_Normal normal = {quat};
    IVP_DOUBLE result[4];
    ivp_evaluate_stores<4>("quaternion length", normal, result, control);
    quat->x = result[0]; quat->y = result[1];
    quat->z = result[2]; quat->w = result[3];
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
static const IVP_FLOAT ivp_sixth = 1.0f / 6.0f;

template <class T>
static inline T ivp_very_fast_sin(const T &x, const T &sixth)
{
    return x - x * x * x * sixth;
}

inline IVP_DOUBLE ivp_very_fast_sin(IVP_DOUBLE x)
{
    return ivp_very_fast_sin(x, IVP_DOUBLE(ivp_sixth));
}

#if IVP_ENABLE_X87_EMULATION
struct IVP_Small_Rotation
{
    const float *angles;
    IVP_DOUBLE factor;

    template <class Eval>
    void operator()(Eval &fp, IVP_DOUBLE *out) const
    {
        typedef typename Eval::Value Value;
        const Value half = fp.product(factor, 0.5);
        const Value coefficient = fp(ivp_sixth);
        out[0] = fp.store_double(ivp_very_fast_sin(fp(angles[0]) * half, coefficient));
        out[1] = fp.store_double(ivp_very_fast_sin(fp(angles[1]) * half, coefficient));
        const Value z = ivp_very_fast_sin(half * fp(angles[2]), coefficient);
        out[2] = fp.store_double(z);
        // Z stays in the register when the scalar component is formed.
        const Value square = ivp_square3(z, fp(out[1]), fp(out[0]));
        out[3] = fp.store_double(fp.square_root(fp(1.0) - square));
    }
};
#endif

void IVP_U_Quat::set_very_fast_multiple(const IVP_U_Float_Point *angles, IVP_DOUBLE factor)
{
#if IVP_ENABLE_X87_EMULATION
    const IVP_Small_Rotation step = {angles->k, factor};
    IVP_DOUBLE values[4];
    ivp_evaluate_stores<4>("small rotation", step, values);
    x = values[0];
    y = values[1];
    z = values[2];
    w = values[3];
#else
    IVP_DOUBLE f = factor * .5f;
    x = ivp_very_fast_sin(angles->k[0] * f);
    y = ivp_very_fast_sin(angles->k[1] * f);
    z = ivp_very_fast_sin(angles->k[2] * f);
    w = IVP_Inline_Math::sqrtd(1.0 - ivp_square3(z, y, x));
#endif
}

#if IVP_ENABLE_X87_EMULATION
struct IVP_Clipped_Rotation
{
    const IVP_U_Float_Point *angles;
    IVP_DOUBLE factor;

    template <class Eval>
    typename Eval::Value angle(Eval &fp, int i) const
    {
        return fp(angles->k[i]);
    }
#if IVP_X87_CERTIFICATES
    template <bool Fused>
    typename IVP_Stored_Eval<Fused>::Value angle(IVP_Stored_Eval<Fused> &fp, int i) const
    {
        // Sine consumes a register, not a float store. Every finite
        // float widens exactly. Check the double input range here and
        // the polynomial domain after scaling, even for tiny angles.
        return fp(double(angles->k[i]));
    }
#endif

    template <class Eval>
    void operator()(Eval &fp, IVP_DOUBLE *result) const
    {
        typedef typename Eval::Value Value;
        const Value half = fp.product(factor, 0.5);
        result[0] = fp.store_double(fp.sine(angle(fp, 0) * half));
        result[1] = fp.store_double(fp.sine(angle(fp, 1) * half));
        Value z = fp.sine(half * angle(fp, 2));
        result[2] = fp.store_double(z);
        // Only z retains the sine register. The other products have
        // two stored operands, with no incoming low parts or radii.
        Value square = fp.product(result[0], result[0]) + fp.product(result[1], result[1]) + z * z;
        if (square > fp(1.0))
        {
            const Value scale = fp(1.0 - P_RES_EPS) / fp.square_root(square);
            result[0] = fp.store_double(scale * fp(result[0]));
            result[1] = fp.store_double(scale * fp(result[1]));
            z = scale * fp(result[2]);
            result[2] = fp.store_double(z);
            square = z * z + fp.product(result[1], result[1]) + fp.product(result[0], result[0]);
        }
        result[3] = fp.store_double(fp.square_root(fp(1.0) - square));
    }
};
#endif

void IVP_U_Quat::set_fast_multiple_with_clip(const IVP_U_Float_Point *angles, IVP_DOUBLE factor)
{
#if IVP_ENABLE_X87_EMULATION
    const IVP_Clipped_Rotation operation = {angles, factor};
    IVP_DOUBLE values[4];
#if IVP_X87_ARITHMETIC_TRANSCENDENTAL == IVP_X87_SOFT && !defined(IVP_NO_DOUBLE)
    ivp_evaluate_stores<4>("clipped rotation", operation, values);
#else
    IVP_Eval model;
    operation(model, values);
#endif
    x = values[0];
    y = values[1];
    z = values[2];
    w = values[3];
#else
    IVP_DOUBLE f = factor * .5f;
    x = IVP_Inline_Math::ivp_sinf(angles->k[0] * f);
    y = IVP_Inline_Math::ivp_sinf(angles->k[1] * f);
    z = IVP_Inline_Math::ivp_sinf(angles->k[2] * f);

    IVP_DOUBLE qlen = ivp_square3(x, y, z);
    if (qlen > 1.0f)
    {  // reverse quat needed
        IVP_DOUBLE ilen = (1.0f - P_RES_EPS) / IVP_Inline_Math::sqrtd(qlen);
        x *= ilen;
        y *= ilen;
        z *= ilen;
        qlen = ivp_square3(x, y, z);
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

#if IVP_ENABLE_X87_EMULATION
struct IVP_Quaternion_Matrix
{
    const IVP_U_Quat *q;

    template <class Eval>
    void operator()(Eval &fp, IVP_DOUBLE *m) const
    {
        typedef typename Eval::Value Value;
        const Value x = fp(q->x), y = fp(q->y), z = fp(q->z), w = fp(q->w), one = fp(1.0);
        // Z2 and WZ stay in registers while the other intermediates spill to double.
        const Value x2 = fp.spill_double(fp.twice(x));
        const Value y2 = fp.spill_double(fp.twice(y));
        const Value z2 = fp.twice(z);
        const Value xx = fp.spill_double(x2 * x);
        const Value xy = fp.spill_double(y2 * x);
        const Value xz = fp.spill_double(z2 * x);
        const Value yy = fp.spill_double(y2 * y);
        const Value yz = fp.spill_double(z2 * y);
        const Value zz = fp.spill_double(z2 * z);
        const Value wx = fp.spill_double(x2 * w);
        const Value wy = fp.spill_double(y2 * w);
        const Value wz = z2 * w;
        m[0] = fp.store_double(one - (zz + yy));
        m[1] = fp.store_double(xy - wz);
        m[2] = fp.store_double(wy + xz);
        m[3] = fp.store_double(wz + xy);
        m[4] = fp.store_double(one - (zz + xx));
        m[5] = fp.store_double(yz - wx);
        m[6] = fp.store_double(xz - wy);
        m[7] = fp.store_double(wx + yz);
        m[8] = fp.store_double(one - (yy + xx));
    }
};
#endif

void IVP_U_Quat::set_matrix(IVP_U_Matrix3 *mat) const
{
#if IVP_ENABLE_X87_EMULATION
    const IVP_Quaternion_Matrix rotation = {this};
    IVP_DOUBLE entries[9];
    const IVP_X87_Control control = IVP_X87_Control::current();
#if IVP_ROTATION_LANES
    const double input[4] = {x, y, z, w};
    const bool lanes = ivp_x87_can_certify(control) && IVP_X87_Control::has_lanes();
    if (lanes && ivp_x87_quat_matrix_lanes(input, entries))
    {
#if IVP_X87_CERTIFICATES == 2
        IVP_X87_Arithmetic model(control);
        IVP_Eval::Borrowed check(model);
        IVP_DOUBLE expected[9];
        rotation(check, expected);
        for (int i = 0; i < 9; ++i)
            ivp_x87_check_store("quaternion matrix lanes", entries[i], expected[i]);
#endif
    }
    else if (lanes)
        ivp_evaluate_with<9, IVP_Rounded_Eval>("quaternion matrix", rotation, entries, control);
    else
#endif
        ivp_evaluate_stores<9>("quaternion matrix", rotation, entries, control);
    for (int row = 0; row < 3; ++row)
        for (int col = 0; col < 3; ++col)
            mat->set_elem(row, col, entries[3 * row + col]);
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
    const IVP_X87_Control control = IVP_X87_Control::current();
    IVP_X87_Arithmetic fp(control);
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
    ivp_quat_normize(control, this);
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

#if IVP_ENABLE_X87_EMULATION
struct IVP_Spherical_Step
{
    const IVP_U_Quat *a;
    const IVP_U_Quat *b;
    double t, cosine, omega;
    float sign;

    template <class Eval>
    typename Eval::Value remainder(Eval &fp) const
    {
        return fp(1.0) - fp(cosine) * fp(cosine);
    }

#if IVP_X87_CERTIFICATES && IVP_X87_ARITHMETIC_TRANSCENDENTAL == IVP_X87_SOFT
    template <bool Fused>
    typename IVP_Stored_Eval<Fused>::Value remainder(IVP_Stored_Eval<Fused> &fp) const
    {
        // Near the linear threshold, cancellation amplifies the error of
        // the square. Round the product to the model's grid first.
        const x87_cert_dd_t square = x87_cert_dd_mul_f64_rounded(cosine, cosine);
        const x87_cert_dd_t rest = x87_cert_dd_sub(x87_cert_dd_exact(1.0), square);
        const IVP_X87_Sum value = {rest.hi, rest.lo, rest.err};
        return fp(IVP_X87_Certified::pair(value));
    }
#endif

    template <class Eval>
    void operator()(Eval &fp, double *out) const
    {
        typedef typename Eval::Value Value;
        const Value inverse = fp(1.0) / fp.square_root(remainder(fp));
        const double inverse_sine = fp.store_double(inverse);
        const Value first = inverse * fp.sine((fp(1.0) - fp(t)) * fp(omega));
        const Value last = fp.sine(fp(omega) * fp(t)) * fp(sign) * fp(inverse_sine);
        out[0] = fp.store_double(first * fp(a->x) + last * fp(b->x));
        out[1] = fp.store_double(first * fp(a->y) + last * fp(b->y));
        out[2] = fp.store_double(first * fp(a->z) + last * fp(b->z));
        out[3] = fp.store_double(last * fp(b->w) + first * fp(a->w));
    }
};
#endif

#if IVP_ROTATION_LANES
static bool ivp_rounded_angle(const double *a, const double *b, double &magnitude, float &direction, int32_t &below)
{
    IVP_Rounded_Eval fp;
    const IVP_Rounded_Eval::Value cosine = fp(a[2]) * fp(b[2]) + fp(a[1]) * fp(b[1])
        + fp(b[3]) * fp(a[3]) + fp(a[0]) * fp(b[0]);
    direction = cosine > fp(0.0) ? 1.0f : -1.0f;
    const IVP_Rounded_Eval::Value absolute = direction < 0 ? -cosine : cosine;
    magnitude = fp.store_double(absolute);
    below = absolute < fp(1.0 - 0.001f);
    return fp.decided();
}

static bool ivp_rounded_between(const double *a, const double *b, double time, float direction, double *out)
{
    IVP_Rounded_Eval fp;
    typedef IVP_Rounded_Eval::Value Value;
    Value last = fp(0.0);
    for (int i = 0; i < 4; ++i)
    {
        last = (fp(direction) * fp(b[i]) - fp(a[i])) * fp(time) + fp(a[i]);
        out[i] = fp.store_double(last);
    }
    // Only W remains extended for the length. All four inputs of the
    // final scaling operation have already been written to doubles.
    const Value half = fp(0.5);
    const Value h = ivp_quat_square(fp(out[0]), fp(out[1]), fp(out[2]), last) * half;
    Value scale = fp(1.5) - h;
    for (int j = 0; j < 2; ++j)
        scale = scale + (half - scale * scale * h);
    for (int k = 0; k < 4; ++k) out[k] = fp.store_double(scale * fp(out[k]));
    return fp.decided();
}
#endif

void IVP_U_Quat::set_interpolate_smoothly(const IVP_U_Quat *from, const IVP_U_Quat *to, IVP_DOUBLE t)
{
    IVP_U_Quat *res = this;

    IVP_DOUBLE cosom;
    IVP_FLOAT sign;
    int spherical=0;
#if IVP_ENABLE_X87_EMULATION
    const IVP_X87_Control control = IVP_X87_Control::current();
#if IVP_ROTATION_LANES
    // Only the close case uses two normalization iterations.
    const double a[4] = {from->x, from->y, from->z, from->w};
    const double b[4] = {to->x, to->y, to->z, to->w};
    double candidate[4], magnitude;
    float direction_sign;
    int32_t below;
    const bool known_angle = ivp_x87_can_certify(control) && IVP_X87_Control::has_lanes() &&
        (ivp_x87_quat_cosine_lanes(a, b, 1.0 - 0.001f, &magnitude, &direction_sign, &below) ||
         ivp_rounded_angle(a, b, magnitude, direction_sign, below));
    const bool decided = known_angle && !below &&
        (ivp_x87_quat_between_lanes(a, b, t, direction_sign, candidate) ||
         ivp_rounded_between(a, b, t, direction_sign, candidate));
#if IVP_X87_CERTIFICATES != 2
    if (decided)
    {
        x = candidate[0];
        y = candidate[1];
        z = candidate[2];
        w = candidate[3];
        return;
    }
#endif
#endif
    IVP_X87_Arithmetic fp(control);
#if IVP_ROTATION_LANES && IVP_X87_CERTIFICATES == 1
    if (known_angle)
    {
        cosom = magnitude;
        sign = direction_sign;
        spherical = below;
    }
    else
#endif
    {
        IVP_U_Float80 cosine = fp.add(fp.add(fp.add(
            fp.multiply(fp.load(from->z), fp.load(to->z)),
            fp.multiply(fp.load(from->y), fp.load(to->y))),
            fp.multiply(fp.load(to->w), fp.load(from->w))),
            fp.multiply(fp.load(from->x), fp.load(to->x)));
        sign = fp.compare(cosine, fp.load(0.0)) == IVP_X87_Arithmetic::GREATER ? 1.0f : -1.0f;
        if (sign < 0.0f) cosine = fp.negate(cosine);
        cosom = fp.store_double(cosine);
        const IVP_X87_Arithmetic::Relation relation = fp.compare(cosine, fp.load(1.0 - 0.001f));
        spherical = relation == IVP_X87_Arithmetic::LESS || relation == IVP_X87_Arithmetic::UNORDERED;
    }
#if IVP_ROTATION_LANES && IVP_X87_CERTIFICATES == 2
    if (known_angle)
    {
        ivp_x87_check_store("cosine", magnitude, cosom);
        ivp_x87_check_store("direction", direction_sign, sign);
        ivp_x87_check_store("interpolation", below, spherical);
    }
#endif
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
        const IVP_Spherical_Step step = {from, to, t, cosom, omega, sign};
        double result[4];
#if IVP_X87_CERTIFICATES && IVP_X87_ARITHMETIC_TRANSCENDENTAL == IVP_X87_SOFT
        ivp_evaluate_stores<4>("spherical interpolation", step, result, control);
#else
        IVP_Eval::Borrowed eval(fp);
        step(eval, result);
#endif
        res->x = result[0];
        res->y = result[1];
        res->z = result[2];
        res->w = result[3];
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
        const IVP_U_Float80 time = fp.load(t), direction = fp.load(sign);
        const IVP_U_Float80 values[4] = {
            fp.add(fp.multiply(fp.subtract(fp.multiply(direction, fp.load(to->x)), fp.load(from->x)), time), fp.load(from->x)),
            fp.add(fp.multiply(fp.subtract(fp.multiply(direction, fp.load(to->y)), fp.load(from->y)), time), fp.load(from->y)),
            fp.add(fp.multiply(fp.subtract(fp.multiply(direction, fp.load(to->z)), fp.load(from->z)), time), fp.load(from->z)),
            fp.add(fp.multiply(fp.subtract(fp.multiply(direction, fp.load(to->w)), fp.load(from->w)), time), fp.load(from->w)) };
        res->x = fp.store_double(values[0]); res->y = fp.store_double(values[1]);
        res->z = fp.store_double(values[2]); res->w = fp.store_double(values[3]);
        const IVP_U_Float80 half = fp.load(0.5);
        const IVP_U_Float80 square_half = fp.multiply(ivp_quat_square(fp, res, values[3]), half);
        IVP_U_Float80 factor = fp.subtract(fp.load(1.5), square_half);
        for (int i = 0; i < 2; ++i)
            factor = fp.add(factor, fp.subtract(half, fp.multiply(fp.multiply(factor, factor), square_half)));
        ivp_quat_scale(fp, res, factor);
#if IVP_ROTATION_LANES && IVP_X87_CERTIFICATES == 2
        if (decided)
        {
            const double expected[4] = {x, y, z, w};
            for (int i = 0; i < 4; ++i)
                ivp_x87_check_store("close rotation", candidate[i], expected[i]);
        }
#endif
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
    ivp_quat_normize(IVP_X87_Control::current(), this);
#else
    IVP_DOUBLE dist, square;
    IVP_U_Quat *quat = this;
    square = ivp_quat_square(x, y, z, w);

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
    const IVP_X87_Control control = IVP_X87_Control::current();
#if IVP_X87_CERTIFICATES && !defined(IVP_NO_DOUBLE)
    // A sum of four nonnegative squares close to one has no cancellation.
    // Allow 16 binary64 units for the products, sums and final double store.
    if (ivp_x87_can_certify(control) &&
        fabs(1.0 - ivp_quat_square(x, y, z, w)) + 16.0 / 9007199254740992.0 < P_DOUBLE_RES)
    {
#if IVP_X87_CERTIFICATES == 2
        IVP_X87_Arithmetic check(control);
        const double square = check.store_double(ivp_quat_square(check, this, w));
        ivp_x87_check_store("unit quaternion", true, fabs(1.0 - square) <= P_DOUBLE_RES);
#endif
        return;
    }
#endif
    IVP_X87_Arithmetic fp(control);
    const IVP_DOUBLE stored_square = fp.store_double(ivp_quat_square(fp, this, w));
    const IVP_U_Float80 square = fp.load(stored_square), one = fp.load(1.0), half = fp.load(0.5);
    const IVP_U_Float80 tolerance = fp.load(P_DOUBLE_RES);
    if (fp.compare(fp.absolute(fp.subtract(one, square)), tolerance) != IVP_X87_Arithmetic::GREATER)
        return;
    IVP_U_Float80 factor = fp.subtract(fp.load(1.5), fp.multiply(square, half));
    IVP_U_Float80 previous = factor;
    do
    {
        const IVP_U_Float80 next = fp.add(factor, fp.multiply(fp.subtract(one,
            fp.multiply(fp.multiply(factor, factor), square)), half));
        // At reduced precision the residual may never reach P_DOUBLE_RES.
        // Stop if rounding repeats a factor or alternates between two.
        if (fp.compare(next, factor) == IVP_X87_Arithmetic::EQUAL ||
            fp.compare(next, previous) == IVP_X87_Arithmetic::EQUAL)
            break;
        previous = factor;
        factor = next;
    } while (fp.compare(fp.absolute(fp.subtract(one,
        fp.multiply(fp.multiply(factor, factor), square))), tolerance) == IVP_X87_Arithmetic::GREATER);
    ivp_quat_scale(fp, this, factor);
#else
    IVP_DOUBLE square;
    IVP_U_Quat *quat = this;
    square = ivp_quat_square(x, y, z, w);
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
#if IVP_ENABLE_X87_EMULATION
struct IVP_Quat_Product
{
    const IVP_U_Quat &a, &b;
    bool inverse;

    template <class Eval>
    void operator()(Eval &fp, IVP_DOUBLE *out) const
    {
        // The inverted entry uses a different addition order on each
        // imaginary axis. Its input has already been conjugated.
        typedef typename Eval::Value Value;
        const Value ax = fp(a.x), ay = fp(a.y), az = fp(a.z), aw = fp(a.w);
        const Value bx = fp(b.x), by = fp(b.y), bz = fp(b.z), bw = fp(b.w);
        if (inverse)
        {
            out[0] = fp.store_double(ay * bz + aw * bx + ax * bw - az * by);
            out[1] = fp.store_double(az * bx + ay * bw + aw * by - ax * bz);
            out[2] = fp.store_double(aw * bz + az * bw + ax * by - ay * bx);
        }
        else
        {
            out[0] = fp.store_double(ax * bw + bz * ay + aw * bx - az * by);
            out[1] = fp.store_double(aw * by + bw * ay + az * bx - bz * ax);
            out[2] = fp.store_double(aw * bz + ax * by + az * bw - bx * ay);
        }
        out[3] = fp.store_double(aw * bw - ax * bx - ay * by - az * bz);
    }
};
#endif

void IVP_U_Quat::set_mult_quat(const IVP_U_Quat *q1, const IVP_U_Quat *q2)
{
#if IVP_ENABLE_X87_EMULATION
    const IVP_X87_Control control = IVP_X87_Control::current();
#if IVP_ROTATION_LANES
    const double a[4] = {q1->x, q1->y, q1->z, q1->w};
    const double b[4] = {q2->x, q2->y, q2->z, q2->w};
    double candidate[4];
    const bool decided = ivp_x87_can_certify(control) && IVP_X87_Control::has_lanes() &&
        ivp_quat_product(a, b, candidate);
#if IVP_X87_CERTIFICATES != 2
    if (decided)
    {
        x = candidate[0];
        y = candidate[1];
        z = candidate[2];
        w = candidate[3];
        return;
    }
#endif
#endif
    IVP_DOUBLE result[4];
    const IVP_Quat_Product product = {*q1, *q2, false};
    ivp_evaluate_stores<4>("quaternion product", product, result, control);
    x = result[0]; y = result[1]; z = result[2]; w = result[3];
#if IVP_ROTATION_LANES && IVP_X87_CERTIFICATES == 2
    if (decided)
    {
        const double expected[4] = {x, y, z, w};
        for (int i = 0; i < 4; ++i)
            ivp_x87_check_store("quaternion product", candidate[i], expected[i]);
    }
#endif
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
    IVP_DOUBLE result[4];
    const IVP_Quat_Product product = {q, *q2, true};
    ivp_evaluate_stores<4>("relative quaternion", product, result);
    res->x = result[0]; res->y = result[1]; res->z = result[2]; res->w = result[3];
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

    cr = cosf(roll / 2);
    cp = cosf(pitch / 2);
    cy = cosf(yaw / 2);

    sr = sinf(roll / 2);
    sp = sinf(pitch / 2);
    sy = sinf(yaw / 2);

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

    quat->w = (GLIVP_FLOAT)cos(angle / 2.0f);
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
        len2 = (GLIVP_FLOAT)sin(len1) / len1;
    else
        len2 = 1.0f;

    q2->x = q1->x * len2;
    q2->y = q1->y * len2;
    q2->z = q1->z * len2;
    q2->w = cos(len1);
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
        length = atan(length / q1->w);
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
        len1 = atan(len / s);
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

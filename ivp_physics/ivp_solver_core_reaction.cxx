#include <ivp_physics.hxx>
#include <ivp_solver_core_reaction.hxx>
#if IVP_ENABLE_X87_EMULATION
#include <ivu_x87_certified.hxx>
#endif

// IVP_EXPORT_PRIVATE

#if IVP_ENABLE_X87_EMULATION
struct IVP_Translation_Cross
{
    double inertia_z; // the last component, before its float store, times inverse_inertia_z (RVA 0x3367E: fstp qword)
    float k[4];       // the last unused: no padding
};

static IVP_Translation_Cross ivp_translation_cross(const IVP_U_Matrix *matrix,
    const IVP_U_Float_Point &point, const IVP_U_Float_Point *direction, IVP_FLOAT inverse_inertia_z)
{
    return ivp_x87_evaluate<IVP_Translation_Cross>("translation cross", [&](auto &fp, IVP_Translation_Cross &out) {
        const auto px = fp.load(point.k[0]), py = fp.load(point.k[1]), pz = fp.load(point.k[2]);
        const auto dx = fp.load(direction->k[0]), dy = fp.load(direction->k[1]), dz = fp.load(direction->k[2]);
        const auto x = fp.subtract(fp.multiply(py, dz), fp.multiply(pz, dy));
        const auto y = fp.subtract(fp.multiply(pz, dx), fp.multiply(px, dz));
        const auto z = fp.round_float(fp.subtract(fp.multiply(px, dy), fp.multiply(py, dx)));
        const auto projected = [&](int axis) {
            const auto element = [&](int row) { return fp.load(matrix->get_elem(row, axis)); };
            return fp.add(fp.add(fp.multiply(z, element(2)), fp.multiply(y, element(1))), fp.multiply(x, element(0)));
        };
        const auto last = projected(2);
        out.k[0] = fp.store_float(projected(0));
        out.k[1] = fp.store_float(projected(1));
        out.k[2] = fp.store_float(last);
        out.inertia_z = fp.store_double(fp.multiply(last, fp.load(inverse_inertia_z)));
    });
}

// What one core adds to the velocity along `direction`: speed * direction + rot_speed * cross.
template <class Fp>
static IVP_X87_FORCEINLINE auto ivp_core_velocity(Fp &fp, const IVP_Core *core, const IVP_U_Float_Point *direction, const IVP_U_Point_4 &cross)
{
    const IVP_U_Float_Point &speed = core->speed, &rot_speed = core->rot_speed;
    return fp.add(ivp_x87_dot3(fp, fp.load(speed.k[2]), fp.load(direction->k[2]), fp.load(speed.k[1]), fp.load(direction->k[1]),
                      fp.load(speed.k[0]), fp.load(direction->k[0])),
        ivp_x87_dot3(fp, fp.load(rot_speed.k[2]), fp.load(cross.k[2]), fp.load(rot_speed.k[1]), fp.load(cross.k[1]),
            fp.load(rot_speed.k[0]), fp.load(cross.k[0])));
}
#else
// RVA 0x33560 keeps cross_ws.x/y wide until the inverse rotation; z spills
// to float. Return the last transformed component before its float store.
static IVP_DOUBLE ivp_translation_cross(const IVP_U_Matrix *m,
    const IVP_U_Float_Point &p, const IVP_U_Float_Point *d, IVP_U_Point_4 *out)
{
    const IVP_DOUBLE x=IVP_DOUBLE(p.k[1])*d->k[2]-IVP_DOUBLE(p.k[2])*d->k[1];
    const IVP_DOUBLE y=IVP_DOUBLE(p.k[2])*d->k[0]-IVP_DOUBLE(p.k[0])*d->k[2];
    const IVP_FLOAT z=IVP_DOUBLE(p.k[0])*d->k[1]-IVP_DOUBLE(p.k[1])*d->k[0];
    const IVP_DOUBLE zz=z*m->get_elem(2,2)+y*m->get_elem(1,2)+x*m->get_elem(0,2);
    out->set(z*m->get_elem(2,0)+y*m->get_elem(1,0)+x*m->get_elem(0,0),
        z*m->get_elem(2,1)+y*m->get_elem(1,1)+x*m->get_elem(0,1),zz);
    return zz;
}

#endif

void IVP_Solver_Core_Reaction::init_trans_ws(const IVP_U_Point *pos_ws, IVP_Core *core,
                                             IVP_U_Point_4 cross_direction_position_cs[3],
                                             IVP_U_Point_4 cr_mult_inv[3], IVP_FLOAT sign)
{
    const IVP_U_Matrix *m_world_f_core = core->get_m_world_f_core_PSI();
    m_world_f_core_last_psi[0] = m_world_f_core;

    IVP_U_Float_Point pos_rel_core;
    pos_rel_core.subtract(pos_ws, core->get_position_PSI());

    const IVP_U_Point_4 *im = core->get_inv_masses();

    // direction_ws[0]
    {
#if IVP_ENABLE_X87_EMULATION
        const IVP_Translation_Cross cross = ivp_translation_cross(m_world_f_core, pos_rel_core, direction_ws[0], im->k[2]);
        IVP_U_Point_4 &c0 = cross_direction_position_cs[0], &r0 = cr_mult_inv[0];
        for (int axis = 0; axis < 3; ++axis)
            c0.k[axis] = cross.k[axis];
        c0.hesse_val = 1.0f;
        r0.set_line_wise_mult4(&c0, im);
        struct Values
        {
            double diagonal;
            float inertia_z, delta;
        };
        const Values values = ivp_x87_evaluate<Values>("core reaction 0", [&](auto &fp, Values &out) {
            const auto inertia_z = fp.load(cross.inertia_z);
            out.inertia_z = fp.store_float(inertia_z);
            const auto inertia_y = fp.multiply(fp.multiply(fp.load(c0.k[1]), fp.load(im->k[1])), fp.load(c0.k[1]));
            const auto diagonal = fp.add(fp.add(fp.add(inertia_y, fp.load(im->hesse_val)), fp.multiply(inertia_z, fp.load(c0.k[2]))),
                fp.multiply(fp.load(c0.k[0]), fp.load(r0.k[0])));
            out.diagonal = fp.store_double(fp.add(diagonal, fp.load(m_velocity_ds_f_impulse_ds.get_elem(0, 0))));
            // (speed.dir + rot_speed.cross) * sign + delta, all in ST, one float store.
            out.delta = fp.store_float(fp.add(fp.multiply(ivp_core_velocity(fp, core, direction_ws[0], c0), fp.load(sign)), fp.load(delta_velocity_ds.k[0])));
        });
        r0.k[2] = values.inertia_z;
        const IVP_DOUBLE val = values.diagonal;
#else
        const IVP_DOUBLE raw_z=ivp_translation_cross(m_world_f_core,pos_rel_core,direction_ws[0],&cross_direction_position_cs[0]);
        cross_direction_position_cs[0].hesse_val = 1.0f;

        cr_mult_inv[0].set_line_wise_mult4(&cross_direction_position_cs[0], im);
        // RVA 0x33560 multiplies the retained transformed Z by inverse
        // inertia before narrowing; reusing the stored float rounds twice.
        cr_mult_inv[0].k[2] = raw_z * im->k[2];

        IVP_DOUBLE val = IVP_DOUBLE(cross_direction_position_cs[0].k[1])*im->k[1]*cross_direction_position_cs[0].k[1]
            + im->hesse_val + raw_z*im->k[2]*cross_direction_position_cs[0].k[2]
            + IVP_DOUBLE(cross_direction_position_cs[0].k[0])*cr_mult_inv[0].k[0]
            + m_velocity_ds_f_impulse_ds.get_elem(0,0);
#endif
        m_velocity_ds_f_impulse_ds.set_elem(0, 0, val);

#if IVP_ENABLE_X87_EMULATION
        delta_velocity_ds.k[0] = values.delta;
#else
        IVP_DOUBLE a = core->rot_speed.dot_product(&cross_direction_position_cs[0]) + core->speed.dot_product(direction_ws[0]);
        delta_velocity_ds.k[0] += a * sign;
#endif
    }

    if (direction_ws[1])
    {
#if IVP_ENABLE_X87_EMULATION
        const IVP_Translation_Cross cross = ivp_translation_cross(m_world_f_core, pos_rel_core, direction_ws[1], 1.0f);
        for (int axis = 0; axis < 3; ++axis)
            cross_direction_position_cs[1].k[axis] = cross.k[axis];
#else
        ivp_translation_cross(m_world_f_core, pos_rel_core, direction_ws[1], &cross_direction_position_cs[1]);
#endif
        cross_direction_position_cs[1].hesse_val = 1.0f;

        cr_mult_inv[1].set_line_wise_mult4(&cross_direction_position_cs[1], im);

#if IVP_ENABLE_X87_EMULATION
        // Retail RVA 0x3381E: both dot products and their sums with the matrix
        // elements stay in ST until the double store; dot4 sums w, z, y, x.
        const IVP_U_Point_4 &c0 = cross_direction_position_cs[0], &c1 = cross_direction_position_cs[1], &r1 = cr_mult_inv[1];
        struct Values
        {
            double element11, element01;
            float delta, unused; // no padding
        };
        const Values values = ivp_x87_evaluate<Values>("core reaction 1", [&](auto &fp, Values &out) {
            const auto dot4 = fp.add(fp.add(fp.add(fp.multiply(fp.load(r1.hesse_val), fp.load(c1.hesse_val)),
                                                   fp.multiply(fp.load(r1.k[2]), fp.load(c1.k[2]))),
                                            fp.multiply(fp.load(r1.k[1]), fp.load(c1.k[1]))),
                                     fp.multiply(fp.load(c1.k[0]), fp.load(r1.k[0])));
            out.element11 = fp.store_double(fp.add(dot4, fp.load(m_velocity_ds_f_impulse_ds.get_elem(1, 1))));
            const auto dot01 = ivp_x87_dot3(fp, fp.load(r1.k[2]), fp.load(c0.k[2]), fp.load(r1.k[1]), fp.load(c0.k[1]), fp.load(r1.k[0]), fp.load(c0.k[0]));
            out.element01 = fp.store_double(fp.add(dot01, fp.load(m_velocity_ds_f_impulse_ds.get_elem(0, 1))));
            out.delta = fp.store_float(fp.add(fp.multiply(fp.load(sign), ivp_core_velocity(fp, core, direction_ws[1], c1)), fp.load(delta_velocity_ds.k[1])));
        });
        m_velocity_ds_f_impulse_ds.set_elem(1, 1, values.element11);
        m_velocity_ds_f_impulse_ds.set_elem(0, 1, values.element01);
        delta_velocity_ds.k[1] = values.delta;
#else
        IVP_DOUBLE val = m_velocity_ds_f_impulse_ds.get_elem(1, 1) + cr_mult_inv[1].dot_product4(cross_direction_position_cs[1]);
        m_velocity_ds_f_impulse_ds.set_elem(1, 1, val);

        val = m_velocity_ds_f_impulse_ds.get_elem(0, 1) + cr_mult_inv[1].dot_product(&cross_direction_position_cs[0]);
        m_velocity_ds_f_impulse_ds.set_elem(0, 1, val);

        IVP_DOUBLE a = core->rot_speed.dot_product(&cross_direction_position_cs[1]) + core->speed.dot_product(direction_ws[1]);
        delta_velocity_ds.k[1] += a * sign;
#endif
    }
    else
    {
        return;
    }

    if (direction_ws[2])
    {
        IVP_U_Float_Point cross_ws;
        cross_ws.inline_calc_cross_product(&pos_rel_core, direction_ws[2]);

        m_world_f_core->inline_vimult3(&cross_ws, &cross_direction_position_cs[2]);
        cross_direction_position_cs[2].hesse_val = 1.0f;

        cr_mult_inv[2].set_line_wise_mult4(&cross_direction_position_cs[2], im);

        IVP_DOUBLE val = m_velocity_ds_f_impulse_ds.get_elem(2, 2) + cr_mult_inv[2].dot_product4(cross_direction_position_cs[2]);
        m_velocity_ds_f_impulse_ds.set_elem(2, 2, val);

        val = m_velocity_ds_f_impulse_ds.get_elem(0, 2) + cr_mult_inv[2].dot_product(&cross_direction_position_cs[0]);
        m_velocity_ds_f_impulse_ds.set_elem(0, 2, val);

        val = m_velocity_ds_f_impulse_ds.get_elem(1, 2) + cr_mult_inv[2].dot_product(&cross_direction_position_cs[1]);
        m_velocity_ds_f_impulse_ds.set_elem(1, 2, val);

        IVP_DOUBLE a = core->rot_speed.dot_product(&cross_direction_position_cs[2]) + core->speed.dot_product(direction_ws[2]);
        delta_velocity_ds.k[2] += a * sign;
    }
}

void IVP_Solver_Core_Reaction::init_rot_ws(IVP_Core *core, IVP_U_Point_4 cross_direction_position_cs[3],
                                           IVP_U_Point_4 cr_mult_inv[3], IVP_FLOAT sign)
{
    const IVP_U_Matrix *m_world_f_core = core->get_m_world_f_core_PSI();
    m_world_f_core_last_psi[0] = m_world_f_core;

    const IVP_U_Point_4 *im = core->get_inv_masses();

    // direciton_ws[0]
    {
        m_world_f_core->inline_vimult3(direction_ws[0], &cross_direction_position_cs[0]);
        cross_direction_position_cs[0].hesse_val = 0.0f;

        cr_mult_inv[0].set_line_wise_mult4(&cross_direction_position_cs[0], im);

        IVP_DOUBLE val = m_velocity_ds_f_impulse_ds.get_elem(0, 0) + cr_mult_inv[0].dot_product(&cross_direction_position_cs[0]);
        m_velocity_ds_f_impulse_ds.set_elem(0, 0, val);

        IVP_DOUBLE a = core->rot_speed.dot_product(&cross_direction_position_cs[0]);
        delta_velocity_ds.k[0] += a * sign;
    }

    if (direction_ws[1])
    {
        m_world_f_core->inline_vimult3(direction_ws[1], &cross_direction_position_cs[1]);
        cross_direction_position_cs[1].hesse_val = 0.0f;

        cr_mult_inv[1].set_line_wise_mult4(&cross_direction_position_cs[1], im);

        IVP_DOUBLE val = m_velocity_ds_f_impulse_ds.get_elem(1, 1) + cr_mult_inv[1].dot_product(&cross_direction_position_cs[1]);
        m_velocity_ds_f_impulse_ds.set_elem(1, 1, val);

        val = m_velocity_ds_f_impulse_ds.get_elem(0, 1) + cr_mult_inv[1].dot_product(&cross_direction_position_cs[0]);
        m_velocity_ds_f_impulse_ds.set_elem(0, 1, val);

        IVP_DOUBLE a = core->rot_speed.dot_product(&cross_direction_position_cs[1]);
        delta_velocity_ds.k[1] += a * sign;
    }

    if (direction_ws[2])
    {
        m_world_f_core->vimult3(direction_ws[2], &cross_direction_position_cs[2]);
        cross_direction_position_cs[2].hesse_val = 0.0f;

        cr_mult_inv[2].set_line_wise_mult4(&cross_direction_position_cs[2], im);

        IVP_DOUBLE val = m_velocity_ds_f_impulse_ds.get_elem(2, 2) + cr_mult_inv[2].dot_product(&cross_direction_position_cs[2]);
        m_velocity_ds_f_impulse_ds.set_elem(2, 2, val);

        val = m_velocity_ds_f_impulse_ds.get_elem(0, 2) + cr_mult_inv[2].dot_product(&cross_direction_position_cs[0]);
        m_velocity_ds_f_impulse_ds.set_elem(0, 2, val);

        val = m_velocity_ds_f_impulse_ds.get_elem(1, 2) + cr_mult_inv[2].dot_product(&cross_direction_position_cs[1]);
        m_velocity_ds_f_impulse_ds.set_elem(1, 2, val);

        IVP_DOUBLE a = core->rot_speed.dot_product(&cross_direction_position_cs[2]);
        delta_velocity_ds.k[2] += a * sign;
    }
}

void IVP_Solver_Core_Reaction::init_reaction_solver_translation_ws(IVP_Core *core_0, IVP_Core *core_1, IVP_U_Point &pos_ws,
                                                                   IVP_U_Float_Point *direction_0_ws, // the directions define the d_space (_ds)
                                                                   IVP_U_Float_Point *direction_1_ws,
                                                                   IVP_U_Float_Point *direction_2_ws)
{
    // if <3, m_velocity_ds_f_impulse_ds is not filled completely
    direction_ws[0] = direction_0_ws;
    direction_ws[1] = direction_1_ws;
    direction_ws[2] = direction_2_ws;

    if (direction_1_ws)
    {
        // clear all matrix ???
        P_MEM_CLEAR(&m_velocity_ds_f_impulse_ds);
        delta_velocity_ds.set_to_zero();
    }
    else
    {
        m_velocity_ds_f_impulse_ds.set_elem(0, 0, 0.0f); // just one element
        delta_velocity_ds.k[0] = 0;
    }

    if (core_0)
    {
        init_trans_ws(&pos_ws, core_0, cross_direction_position_cs0, cr_mult_inv0, 1.0f);
    }

    if (core_1)
    {
        init_trans_ws(&pos_ws, core_1, cross_direction_position_cs1, cr_mult_inv1, -1.0f);
    }
}

void IVP_Solver_Core_Reaction::init_reaction_solver_rotation_ws(IVP_Core *core_0, IVP_Core *core_1,
                                                                IVP_U_Float_Point *direction_0_ws, // the directions define the d_space (_ds)
                                                                IVP_U_Float_Point *direction_1_ws,
                                                                IVP_U_Float_Point *direction_2_ws)
{
    // if <3, m_velocity_ds_f_impulse_ds is not filled completely
    direction_ws[0] = direction_0_ws;
    direction_ws[1] = direction_1_ws;
    direction_ws[2] = direction_2_ws;

    P_MEM_CLEAR(&m_velocity_ds_f_impulse_ds);
    P_MEM_CLEAR(&delta_velocity_ds);

    if (core_0)
    {
        init_rot_ws(core_0, cross_direction_position_cs0, cr_mult_inv0, 1.0f);
    }

    if (core_1)
    {
        init_rot_ws(core_1, cross_direction_position_cs1, cr_mult_inv1, -1.0f);
    }
}

void IVP_Solver_Core_Reaction::exert_impulse_dim3(IVP_Core *core_0, IVP_Core *core_1, IVP_U_Float_Point &impulse_ds)
{
    if (core_0)
    {
        IVP_DOUBLE inv_m = core_0->get_inv_mass();
        core_0->speed.add_multiple(direction_ws[0], impulse_ds.k[0] * inv_m);
        core_0->speed.add_multiple(direction_ws[1], impulse_ds.k[1] * inv_m);
        core_0->speed.add_multiple(direction_ws[2], impulse_ds.k[2] * inv_m);
        core_0->rot_speed.add_multiple(&cr_mult_inv0[0], impulse_ds.k[0]);
        core_0->rot_speed.add_multiple(&cr_mult_inv0[1], impulse_ds.k[1]);
        core_0->rot_speed.add_multiple(&cr_mult_inv0[2], impulse_ds.k[2]);
    }

    if (core_1)
    {
        IVP_DOUBLE inv_m = core_1->get_inv_mass();
        core_1->speed.add_multiple(direction_ws[0], -impulse_ds.k[0] * inv_m);
        core_1->speed.add_multiple(direction_ws[1], -impulse_ds.k[1] * inv_m);
        core_1->speed.add_multiple(direction_ws[2], -impulse_ds.k[2] * inv_m);
        core_1->rot_speed.add_multiple(&cr_mult_inv1[0], -impulse_ds.k[0]);
        core_1->rot_speed.add_multiple(&cr_mult_inv1[1], -impulse_ds.k[1]);
        core_1->rot_speed.add_multiple(&cr_mult_inv1[2], -impulse_ds.k[2]);
    }
}

#if IVP_ENABLE_X87_EMULATION
// target += v * f with the product and sum in ST. Components whose bit is set
// in float_direct are stored straight as floats; the others are spilled as
// doubles first (retail's register allocation, per site).
template <class Fp, class V>
static IVP_X87_FORCEINLINE void ivp_reaction_add_multiple(Fp &fp, IVP_FLOAT *target, const IVP_U_Float_Point *v, const V &f, int float_direct)
{
    for (int i = 0; i < 3; ++i)
    {
        const auto sum = fp.add(fp.multiply(fp.load(v->k[i]), f), fp.load(target[i]));
        target[i] = (float_direct >> i & 1) ? fp.store_float(sum) : fp.store_float(ivp_x87_within_double(fp, sum));
    }
}
struct IVP_Reaction_Speeds
{
    IVP_FLOAT speed[3], rot_speed[3];
};
// core's speeds after `push`, a function of (auto &fp, IVP_Reaction_Speeds &speeds) that changes them
template <class Push>
static IVP_X87_FORCEINLINE void ivp_reaction_push_core(IVP_Core *core, const Push &push)
{
    const IVP_Reaction_Speeds speeds = ivp_x87_evaluate<IVP_Reaction_Speeds>("reaction push", [&](auto &fp, IVP_Reaction_Speeds &out) {
        for (int i = 0; i < 3; ++i) out.speed[i] = core->speed.k[i], out.rot_speed[i] = core->rot_speed.k[i];
        push(fp, out);
    });
    for (int i = 0; i < 3; ++i) core->speed.k[i] = speeds.speed[i], core->rot_speed.k[i] = speeds.rot_speed[i];
}
#endif

void IVP_Solver_Core_Reaction::exert_impulse_dim2(IVP_Core *core_0, IVP_Core *core_1, IVP_U_Float_Point &impulse_ds)
{
#if IVP_ENABLE_X87_EMULATION
    // Retail RVA 0x33AD0. core_0's speed goes through the non-inline
    // IVP_U_Float_Point::add_multiple (0x10290: x and y direct, z spilled)
    // with the factor passed as a double; everything else is inlined with x
    // direct and y, z spilled. core_1's factor stays extended.
    if (core_0)
        ivp_reaction_push_core(core_0, [&](auto &fp, IVP_Reaction_Speeds &out) {
            const auto inv_m = fp.load(core_0->get_inv_mass());
            for (int d = 0; d < 2; ++d)
                ivp_reaction_add_multiple(fp, out.speed, direction_ws[d],
                                          fp.round_double(fp.multiply(fp.load(impulse_ds.k[d]), inv_m)), 3);
            for (int d = 0; d < 2; ++d)
                ivp_reaction_add_multiple(fp, out.rot_speed, &cr_mult_inv0[d], fp.load(impulse_ds.k[d]), 1);
        });
    if (core_1)
        ivp_reaction_push_core(core_1, [&](auto &fp, IVP_Reaction_Speeds &out) {
            const auto inv_m = fp.load(core_1->get_inv_mass());
            for (int d = 0; d < 2; ++d)
                ivp_reaction_add_multiple(fp, out.speed, direction_ws[d],
                                          fp.multiply(fp.negate(fp.load(impulse_ds.k[d])), inv_m), 1);
            for (int d = 0; d < 2; ++d)
                ivp_reaction_add_multiple(fp, out.rot_speed, &cr_mult_inv1[d], fp.negate(fp.load(impulse_ds.k[d])), 1);
        });
#else
    if (core_0)
    {
        IVP_DOUBLE inv_m = core_0->get_inv_mass();
        core_0->speed.add_multiple(direction_ws[0], impulse_ds.k[0] * inv_m);
        core_0->speed.add_multiple(direction_ws[1], impulse_ds.k[1] * inv_m);
        core_0->rot_speed.add_multiple(&cr_mult_inv0[0], impulse_ds.k[0]);
        core_0->rot_speed.add_multiple(&cr_mult_inv0[1], impulse_ds.k[1]);
    }

    if (core_1)
    {
        IVP_DOUBLE inv_m = core_1->get_inv_mass();
        core_1->speed.add_multiple(direction_ws[0], -impulse_ds.k[0] * inv_m);
        core_1->speed.add_multiple(direction_ws[1], -impulse_ds.k[1] * inv_m);
        core_1->rot_speed.add_multiple(&cr_mult_inv1[0], -impulse_ds.k[0]);
        core_1->rot_speed.add_multiple(&cr_mult_inv1[1], -impulse_ds.k[1]);
    }
#endif
}

void IVP_Solver_Core_Reaction::exert_impulse_dim1(IVP_Core *core_0, IVP_Core *core_1, IVP_U_Float_Point &impulse_ds)
{
    if (core_0)
    {
        core_0->speed.add_multiple(direction_ws[0], impulse_ds.k[0] * core_0->get_inv_mass());
        core_0->rot_speed.add_multiple(&cr_mult_inv0[0], impulse_ds.k[0]);
    }

    if (core_1)
    {
        core_1->speed.add_multiple(direction_ws[0], -impulse_ds.k[0] * core_1->get_inv_mass());
        core_1->rot_speed.add_multiple(&cr_mult_inv1[0], -impulse_ds.k[0]);
    }
}

void IVP_Solver_Core_Reaction::exert_angular_impulse_dim3(IVP_Core *core_0, IVP_Core *core_1, IVP_U_Float_Point &impulse_ds)
{
    if (core_0)
    {
        core_0->rot_speed.add_multiple(&cr_mult_inv0[0], impulse_ds.k[0]);
        core_0->rot_speed.add_multiple(&cr_mult_inv0[1], impulse_ds.k[1]);
        core_0->rot_speed.add_multiple(&cr_mult_inv0[2], impulse_ds.k[2]);
    }

    if (core_1)
    {
        core_1->rot_speed.add_multiple(&cr_mult_inv1[0], -impulse_ds.k[0]);
        core_1->rot_speed.add_multiple(&cr_mult_inv1[1], -impulse_ds.k[1]);
        core_1->rot_speed.add_multiple(&cr_mult_inv1[2], -impulse_ds.k[2]);
    }
}

void IVP_Solver_Core_Reaction::exert_angular_impulse_dim2(IVP_Core *core_0, IVP_Core *core_1, IVP_U_Float_Point &impulse_ds)
{
    if (core_0)
    {
        core_0->rot_speed.add_multiple(&cr_mult_inv0[0], impulse_ds.k[0]);
        core_0->rot_speed.add_multiple(&cr_mult_inv0[1], impulse_ds.k[1]);
    }

    if (core_1)
    {
        core_1->rot_speed.add_multiple(&cr_mult_inv1[0], -impulse_ds.k[0]);
        core_1->rot_speed.add_multiple(&cr_mult_inv1[1], -impulse_ds.k[1]);
    }
}

void IVP_Solver_Core_Reaction::exert_angular_impulse_dim1(IVP_Core *core_0, IVP_Core *core_1, IVP_U_Float_Point &impulse_ds)
{
    if (core_0)
    {
        core_0->rot_speed.add_multiple(&cr_mult_inv0[0], impulse_ds.k[0]);
    }

    if (core_1)
    {
        core_1->rot_speed.add_multiple(&cr_mult_inv1[0], -impulse_ds.k[0]);
    }
}

IVP_RETURN_TYPE IVP_Solver_Core_Reaction::invert_3x3_matrix()
{
    m_velocity_ds_f_impulse_ds.set_elem(1, 0, m_velocity_ds_f_impulse_ds.get_elem(0, 1));
    m_velocity_ds_f_impulse_ds.set_elem(2, 0, m_velocity_ds_f_impulse_ds.get_elem(0, 2));
    m_velocity_ds_f_impulse_ds.set_elem(2, 1, m_velocity_ds_f_impulse_ds.get_elem(1, 2));
    return m_velocity_ds_f_impulse_ds.real_invert();
}

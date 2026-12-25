// Copyright (C) Ipion Software GmbH 1999-2000. All rights reserved.

#ifndef IVP_FRICTION_SOLVER_INCLUDED
#define IVP_FRICTION_SOLVER_INCLUDED

#if IVP_ENABLE_X87_EMULATION
#include <ivu_x87.hxx>
#endif

#define IVP_DESCENDING_SPEEDUP 20.0f

class IVP_U_Memory;

class IVP_Vector_of_Contact_Info_512 : public IVP_U_Vector<IVP_Impact_Solver_Long_Term>
{
    IVP_Impact_Solver_Long_Term *elem_buffer[512];

public:
    IVP_Vector_of_Contact_Info_512() : IVP_U_Vector<IVP_Impact_Solver_Long_Term>((void **)&elem_buffer[0], 512) { ; };
};

// temporarily used class, no long term values
class IVP_Friction_Solver
{
public:
    // IVP_U_Memory mem_friction;
    IVP_Great_Matrix_Many_Zero dist_change_mat; /* matrix of how change of one dist inflicts others. Matrix line i, column j means:
                                                 * how is velocity of distance i changed, when j is changed
                                                 */
    IVP_DOUBLE correct_x_factor;
    IVP_Environment *l_environment;
    const IVP_Event_Sim *es;

    IVP_Vector_of_Contact_Info_512 contact_info_vector;

    int gauss_succed; // for perf test

    // some simple functions (super fast and inline)
    static inline IVP_DOUBLE get_closing_speed_core_i(const IVP_Impact_Solver_Long_Term *, int core_index, const IVP_U_Float_Point *rot_sped_cs, IVP_U_Float_Point *speed_ws); // based on current core speed
    static inline IVP_DOUBLE get_inv_virtual_mass(const IVP_Impact_Solver_Long_Term *i) { return i->inv_virtual_mass; };                                                       // based on core
    static inline void apply_impulse(const IVP_Impact_Solver_Long_Term *, IVP_DOUBLE impulse);
    static inline void async_apply_impulse(const IVP_Impact_Solver_Long_Term *, IVP_DOUBLE impulse);
    static inline void test_push_core_i(const IVP_Impact_Solver_Long_Term *, int core_index, IVP_U_Float_Point *rot_change, IVP_U_Float_Point *speed_change, IVP_FLOAT factor);

    // easing
    static void ease_friction_pair(IVP_Friction_Core_Pair *my_pair, IVP_U_Memory *my_mem);
    static void ease_test_two_mindists(IVP_Contact_Point *dist0, IVP_Contact_Point *dist1, IVP_U_Float_Point *world_surf_normal);
    static void ease_two_mindists(IVP_Contact_Point *dist0, IVP_Contact_Point *dist1, IVP_U_Float_Point *diff_vec0, IVP_U_Float_Point *diff_vec1, IVP_DOUBLE ease_factor);

    // setup
    static inline IVP_DOUBLE calc_desired_gap_speed(IVP_DOUBLE closing_speed, IVP_DOUBLE gap_diff, IVP_FLOAT speedup_factor);
    void setup_coords_mindists(IVP_Friction_System *fs);
    inline void calc_distance_matrix_column(int current_contact_point_index, IVP_Core *core_to_test, IVP_Friction_Info_For_Core *fr_info, IVP_U_Float_Point *rotation_vec, IVP_U_Float_Point *translation_vec, bool spill_rotation_dot = false);
    int calc_solver_PSI(IVP_Friction_System *fs, int *original_pos_of_active);

    // gauss
    IVP_RETURN_TYPE test_gauss_solution_suggestion(IVP_DOUBLE *push_results, int *active_is_at_pos, int total_actives, IVP_U_Memory *my_mem);

    // penalty method
    IVP_FLOAT do_penalty_step(IVP_FLOAT *impulses, IVP_FLOAT *pretension, IVP_FLOAT force_factor, IVP_FLOAT damp_factor); // returns quad_sum_desired_speed
    void do_penalty_method(IVP_Friction_System *fs);

    // barraf
    void solve_linear_equation_and_push(IVP_Friction_System *fs, int *active_is_at_pos, int total_actives, IVP_U_Memory *my_mem);
    void complex_failed(IVP_Friction_System *fs);
    int do_resulting_pushes(IVP_Friction_System *my_friction_system);
    void normize_constraint_equ();
    void factor_result_vec();

    // debug
    void debug_distance_after_push(int counter);
    void print_dist_velocity(IVP_Friction_System *fs);

    // etc
    void do_inactives_pushes(IVP_Friction_System *fs);

    IVP_Friction_Solver(IVP_Friction_System *fs, const IVP_Event_Sim *);
};

IVP_DOUBLE IVP_Friction_Solver::get_closing_speed_core_i(const IVP_Impact_Solver_Long_Term *info,
                                                         int core_index_i,
                                                         const IVP_U_Float_Point *rot_sped_cs, IVP_U_Float_Point *speed_ws)
{
    IVP_DOUBLE result = speed_ws->dot_product(&info->surf_normal) +
                        rot_sped_cs->dot_product(&info->contact_cross_nomal_cs[core_index_i]);
    return result;
}

void IVP_Friction_Solver::apply_impulse(const IVP_Impact_Solver_Long_Term *info, IVP_DOUBLE impulse)
{
#if IVP_ENABLE_X87_EMULATION
    // Retail inlines this (e.g. RVA 0x1AF45): both rotations and the first
    // core's speed go through add_multiple (0x10290), the first core's factor
    // -(inv_mass*impulse) passed as a double; the second core's speed is
    // inlined with its factor extended, x stored straight, y and z spilled.
    IVP_Core *c0;
    if ((c0 = info->contact_core[0]))
    {
        IVP_U_Float_Point hp;
        hp.set_pairwise_mult(&info->contact_cross_nomal_cs[0], c0->get_inv_rot_inertia());
        c0->rot_speed.add_multiple(&hp, -impulse);
        c0->speed.add_multiple(&info->surf_normal, ivp_x87_evaluate<double>("negative push", [&](auto &fp, double &out) {
            out = fp.store_double(fp.negate(fp.multiply(fp.load(c0->get_inv_mass()), fp.load(impulse))));
        }));
    }
    IVP_Core *c1;
    if ((c1 = info->contact_core[1]))
    {
        IVP_U_Float_Point hp;
        hp.set_pairwise_mult(&info->contact_cross_nomal_cs[1], c1->get_inv_rot_inertia());
        c1->rot_speed.add_multiple(&hp, impulse);
        const IVP_X87_Vector<float> speed = ivp_x87_evaluate<IVP_X87_Vector<float> >("pushed speed", [&](auto &fp, IVP_X87_Vector<float> &out) {
            const auto f = fp.multiply(fp.load(c1->get_inv_mass()), fp.load(impulse));
            for (int i = 0; i < 3; ++i)
            {
                const auto sum = fp.add(fp.multiply(fp.load(info->surf_normal.k[i]), f), fp.load(c1->speed.k[i]));
                out.k[i] = i == 0 ? fp.store_float(sum) : fp.store_float(ivp_x87_within_double(fp, sum));
            }
        });
        for (int i = 0; i < 3; ++i)
            c1->speed.k[i] = speed.k[i];
    }
#else
    IVP_Core *c0;
    if ((c0 = info->contact_core[0]))
    {
        IVP_U_Float_Point hp;
        hp.set_pairwise_mult(&info->contact_cross_nomal_cs[0], c0->get_inv_rot_inertia());
        c0->rot_speed.add_multiple(&hp, -impulse);
        // RVA 0x1AE40 passes the first core's linear factor through the
        // double argument of add_multiple. Keeping it in x87 instead can
        // change a small residual when pressure cancels vertical velocity.
        const volatile IVP_DOUBLE translation_impulse = -impulse * c0->get_inv_mass();
        c0->speed.add_multiple(&info->surf_normal, translation_impulse);
    }

    IVP_Core *c1;
    if ((c1 = info->contact_core[1]))
    {
        IVP_U_Float_Point hp;
        hp.set_pairwise_mult(&info->contact_cross_nomal_cs[1], c1->get_inv_rot_inertia());
        c1->rot_speed.add_multiple(&hp, impulse);
        c1->speed.add_multiple(&info->surf_normal, impulse * c1->get_inv_mass());
    }
#endif
}

void IVP_Friction_Solver::async_apply_impulse(const IVP_Impact_Solver_Long_Term *info, IVP_DOUBLE impulse)
{
    IVP_Core *c0;
    if ((c0 = info->contact_core[0]))
    {
        IVP_U_Float_Point hp;
        hp.set_pairwise_mult(&info->contact_cross_nomal_cs[0], c0->get_inv_rot_inertia());
        c0->rot_speed_change.add_multiple(&hp, -impulse);
#if IVP_ENABLE_X87_EMULATION
        // RVA 0x3659B (inline in do_resulting_pushes): fld inv_mass; fmul
        // impulse; fchs; fstp qword - the product rounds in ST, then to double.
        c0->speed_change.add_multiple(&info->surf_normal, ivp_x87_evaluate<double>("negative push, later", [&](auto &fp, double &out) {
            out = fp.store_double(fp.negate(fp.multiply(fp.load(c0->get_inv_mass()), fp.load(impulse))));
        }));
#else
        c0->speed_change.add_multiple(&info->surf_normal, -impulse * c0->get_inv_mass());
#endif
    }

    IVP_Core *c1;
    if ((c1 = info->contact_core[1]))
    {
        IVP_U_Float_Point hp;
        hp.set_pairwise_mult(&info->contact_cross_nomal_cs[1], c1->get_inv_rot_inertia());
#if IVP_ENABLE_X87_EMULATION
        // RVA 0x3660F: inv_mass*impulse stays in ST; y and z are spilled as
        // doubles before the float stores, x goes straight to float.
        struct Changed { float rot[3], speed[3]; };
        const Changed changed = ivp_x87_evaluate<Changed>("pushed speed, later", [&](auto &fp, Changed &out) {
            const auto push = fp.load(impulse);
            const auto mass_impulse = fp.multiply(fp.load(c1->get_inv_mass()), push);
            for (int axis = 0; axis < 3; ++axis)
            {
                const auto before = fp.load(c1->rot_speed_change.k[axis]);
                out.rot[axis] = axis == 0 ? fp.store_float(fp.add(before, fp.multiply(fp.multiply(fp.load(info->contact_cross_nomal_cs[1].k[0]),
                    fp.load(c1->get_inv_rot_inertia()->k[0])), push))) : fp.store_float(fp.add(before, fp.multiply(fp.load(hp.k[axis]), push)));
                const auto speed = fp.add(fp.multiply(fp.load(info->surf_normal.k[axis]), mass_impulse), fp.load(c1->speed_change.k[axis]));
                out.speed[axis] = axis == 0 ? fp.store_float(speed) : fp.store_float(ivp_x87_within_double(fp, speed));
            }
        });
        for (int axis = 0; axis < 3; ++axis)
        {
            c1->rot_speed_change.k[axis] = changed.rot[axis];
            c1->speed_change.k[axis] = changed.speed[axis];
        }
#else
        // RVA 0x364C0 retains the second core's X inertia product in x87;
        // only Y/Z pass through the float hp spills before the impulse.
        c1->rot_speed_change.k[0] += (IVP_DOUBLE(info->contact_cross_nomal_cs[1].k[0])
            * c1->get_inv_rot_inertia()->k[0]) * impulse;
        c1->rot_speed_change.k[1] += IVP_DOUBLE(hp.k[1]) * impulse;
        c1->rot_speed_change.k[2] += IVP_DOUBLE(hp.k[2]) * impulse;
        c1->speed_change.add_multiple(&info->surf_normal, impulse * c1->get_inv_mass());
#endif
    }
}

void IVP_Friction_Solver::test_push_core_i(const IVP_Impact_Solver_Long_Term *info, int core_index,
                                           IVP_U_Float_Point *rot_change, IVP_U_Float_Point *speed_change, IVP_FLOAT factor)
{
    IVP_Core *c0 = info->contact_core[core_index];
    rot_change->set_pairwise_mult(&info->contact_cross_nomal_cs[core_index], c0->get_inv_rot_inertia());
    if (factor < 0.0f)
    {
        rot_change->set_negative(rot_change);
    }
    speed_change->set_multiple(&info->surf_normal, c0->get_inv_mass() * factor);
}

IVP_DOUBLE IVP_Friction_Solver::calc_desired_gap_speed(IVP_DOUBLE closing_speed, IVP_DOUBLE gap_diff, IVP_FLOAT speedup_factor)
{
    IVP_DOUBLE use_delay = speedup_factor;
    if (gap_diff < 0.0f)
    {
        use_delay *= IVP_DESCENDING_SPEEDUP;
    }
    return gap_diff * use_delay + closing_speed;
};

#endif // IVP_FRICTION_SOLVER_INCLUDED
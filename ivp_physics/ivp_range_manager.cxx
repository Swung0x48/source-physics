// Copyright (C) Ipion Software GmbH 1999-2000. All rights reserved.

#include <ivp_physics.hxx>
#if IVP_ENABLE_X87_EMULATION
#include <ivu_x87.hxx>
#endif
#include <ivp_range_manager.hxx>

IVP_Range_Manager::IVP_Range_Manager(IVP_Environment *env, IVP_BOOL delete_this_on_env_delete)
{
    bound_to_environment = delete_this_on_env_delete;
    environment = env;
    look_ahead_time_world = 1.0f;          // seconds
    look_ahead_max_radius_world = 5.0f;    // factor of object radius
    look_ahead_min_distance_world = 0.5f;  // [m]
    look_ahead_max_distance_world = 15.0f; // [m]
    look_ahead_min_seconds_world = 0.1f;   // [s] this is real min assert(look_ahead_min_seconds > 2*environment->get_delta_PSI_time())

    look_ahead_time_intra = 0.5f;          // seconds
    look_ahead_max_radius_intra = 0.9f;    // additional radius as factor of object radius
    look_ahead_min_distance_intra = 0.8f;  // [m]
    look_ahead_max_distance_intra = 10.0f; // [m]
    look_ahead_min_seconds_intra = 0.1f;   // [s] this is real min assert(look_ahead_min_seconds > 2*environment->get_delta_PSI_time())
}

void IVP_Range_Manager::environment_will_be_deleted(IVP_Environment *)
{
    if (bound_to_environment)
    {
        P_DELETE_THIS(this);
    }
}

IVP_Range_Manager::~IVP_Range_Manager() {}

void IVP_Range_Manager::get_coll_range_intra_objects(const IVP_Real_Object *obj0, const IVP_Real_Object *obj1, IVP_DOUBLE *range0, IVP_DOUBLE *range1)
{
    IVP_Core *core0 = obj0->get_core();
    IVP_Core *core1 = obj1->get_core();

#if IVP_ENABLE_X87_EMULATION
    struct Ranges { double range0, range1; };
    const Ranges ranges = ivp_x87_evaluate<Ranges>("collision ranges", [&](auto &fp, Ranges &out) {
        const auto initial0 = fp.add(fp.add(fp.load(core0->max_surface_rot_speed), fp.load(core0->current_speed)), fp.load(P_DOUBLE_EPS));
        const auto initial1 = fp.add(fp.add(fp.load(core1->max_surface_rot_speed), fp.load(core1->current_speed)), fp.load(P_DOUBLE_EPS));
        const auto speed0 = fp.round_double(initial0), speed1 = fp.round_double(initial1);
        const auto sum = fp.add(initial0, initial1);
        const auto stored_sum = fp.round_double(sum);
        auto distance = ivp_x87_wide(fp, fp.multiply(sum, fp.load(look_ahead_time_intra)));
        const IVP_DOUBLE radius = core0->upper_limit_radius < core1->upper_limit_radius ? core0->upper_limit_radius : core1->upper_limit_radius;
        const auto radius_limit = fp.multiply(fp.load(radius), fp.load(look_ahead_max_radius_intra));
        const auto stored_radius = fp.round_double(radius_limit);
        if (ivp_x87_below(fp, radius_limit, distance)) distance = ivp_x87_wide(fp, stored_radius);
        if (ivp_x87_below(fp, distance, fp.load(look_ahead_min_distance_intra))) distance = ivp_x87_wide(fp, fp.load(look_ahead_min_distance_intra));
        if (fp.compare(distance, fp.load(look_ahead_max_distance_intra)) == IVP_X87_Arithmetic::GREATER)
            distance = ivp_x87_wide(fp, fp.load(look_ahead_max_distance_intra));
        distance = fp.subtract(distance, fp.multiply(sum, fp.load(environment->get_delta_PSI_time())));
        const auto minimum = fp.round_double(fp.multiply(stored_sum, fp.load(look_ahead_min_seconds_intra)));
        if (ivp_x87_below(fp, distance, minimum)) distance = ivp_x87_wide(fp, minimum);
        const auto adjusted0 = fp.add(fp.multiply(speed1, fp.load(0.2f)), speed0);
        const auto adjusted1 = fp.add(fp.multiply(adjusted0, fp.load(0.18f)), speed1);
        const auto factor = fp.multiply(distance, fp.divide(fp.load(1.0), fp.add(adjusted0, adjusted1)));
        out.range0 = fp.store_double(fp.multiply(factor, fp.round_double(adjusted0)));
        out.range1 = fp.store_double(fp.multiply(factor, fp.round_double(adjusted1)));
    });
    *range0 = ranges.range0;
    *range1 = ranges.range1;
#else
    // split max_dist to both hull_managers
    IVP_DOUBLE speed0 = core0->current_speed + core0->max_surface_rot_speed + P_DOUBLE_EPS; //
    IVP_DOUBLE speed1 = core1->current_speed + core1->max_surface_rot_speed + P_DOUBLE_EPS;

    IVP_DOUBLE sum_speed = speed0 + speed1;

    IVP_DOUBLE min_rad;
    if (core0->upper_limit_radius < core1->upper_limit_radius)
    {
        min_rad = core0->upper_limit_radius;
    }
    else
    {
        min_rad = core1->upper_limit_radius;
    }
    IVP_DOUBLE max_dist = sum_speed * look_ahead_time_intra;

    // take minimul of range and radius
    if (min_rad * look_ahead_max_radius_intra < max_dist)
    {
        max_dist = min_rad * look_ahead_max_radius_intra;
    }
    if (max_dist < look_ahead_min_distance_intra)
    {
        max_dist = look_ahead_min_distance_intra;
    }

    if (max_dist > look_ahead_max_distance_intra)
    {
        max_dist = look_ahead_max_distance_intra;
    }

    max_dist -= sum_speed * environment->get_delta_PSI_time();

    if (max_dist < look_ahead_min_seconds_intra * sum_speed)
    {
        max_dist = look_ahead_min_seconds_intra * sum_speed;
    }

    speed0 += 0.2f * speed1;
    speed1 += 0.18f * speed0;

    IVP_DOUBLE sum = speed0 + speed1;
    IVP_DOUBLE inv_sum = 1.0f / sum;

    *range0 = max_dist * speed0 * inv_sum;
    *range1 = max_dist * speed1 * inv_sum;
#endif
}

IVP_DOUBLE IVP_Range_Manager::get_coll_range_in_world(const IVP_Real_Object *obj0)
{
    IVP_Core *core0 = obj0->get_core();

    // split max_dist to both hull_managers
    IVP_DOUBLE speed0 = core0->current_speed + core0->max_surface_rot_speed + P_DOUBLE_EPS; //

    IVP_DOUBLE min_rad = core0->upper_limit_radius;

    IVP_DOUBLE max_dist = speed0 * look_ahead_time_world;

    // take minimul of range and radius
    if (min_rad * look_ahead_max_radius_world < max_dist)
    {
        max_dist = min_rad * look_ahead_max_radius_world;
    }
    if (max_dist < look_ahead_min_distance_world)
    {
        max_dist = look_ahead_min_distance_world;
    }

    if (max_dist > look_ahead_max_distance_world)
    {
        max_dist = look_ahead_max_distance_world;
    }

    max_dist -= speed0 * environment->get_delta_PSI_time();

    if (max_dist < core0->upper_limit_radius + look_ahead_min_seconds_world * speed0)
    {
        max_dist = look_ahead_min_seconds_world * speed0 + core0->upper_limit_radius;
    }

    return max_dist;
}

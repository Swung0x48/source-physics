#include <ivp_physics.hxx>
#include <ivp_cache_object.hxx>
#include <ivp_3d_solver.hxx>
#include <ivp_anomaly_manager.hxx>
#include <ivp_cache_ledge_point.hxx>
#include <ivp_mindist.hxx>
#include <ivp_mindist_event.hxx>
#include <ivp_edge_ascent.hxx>
#include <ivp_range_manager.hxx>
#include <ivp_contact_speed.hxx>
#include <ivp_mindist_minimize.hxx>
#include <ivp_ball.hxx>
#include <ivp_clustering_longrange.hxx>
#include <ivp_compact_ledge_solver.hxx>
#include <ivp_compact_surface.hxx>
#include <ivp_constraint_car.hxx>
#include <ivp_environment.hxx>
#include <ivp_friction.hxx>
#include <ivp_great_matrix.hxx>
#include <ivp_core_macros.hxx>
#include <ivp_friction_solver.hxx>
#include <ivp_gridbuild_array.hxx>
#include <ivp_hull_manager.hxx>
#include <ivp_hull_manager_macros.hxx>
#include <ivp_material.hxx>
#include <ivp_merge_core.hxx>
#include <ivp_object_attach.hxx>
#include <ivp_sphere_solver.hxx>
#include <ivp_solver_core_reaction.hxx>
#include <ivp_surman_grid.hxx>
#include <ivp_surman_polygon.hxx>
#include <ivp_surbuild_ledge_soup.hxx>
#include <ivp_surbuild_pointsoup.hxx>
#include <ivp_templates.hxx>
#include <ivp_time.hxx>
#include <ivu_memory.hxx>
#include <ivu_fpu.hxx>
#include <ivu_region.hxx>

#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "check failed at line %d: %s\n", __LINE__, #condition); \
    return 1; } } while (0)

static IVP_Environment *make_environment(const char *name)
{
    IVP_Application_Environment application_environment;
    return IVP_Environment_Manager::get_environment_manager()->create_environment(
        &application_environment, name, 0);
}

static IVP_Ball *make_ball(IVP_Environment *environment,
                           IVP_Material *material,
                           IVP_DOUBLE x,
                           IVP_DOUBLE y,
                           IVP_DOUBLE z,
                           IVP_BOOL simulated,
                           const IVP_U_Float_Point *rot_inertia = 0)
{
    IVP_Template_Ball ball_template;
    ball_template.radius = 0.5f;

    IVP_Template_Real_Object object_template;
    object_template.material = material;
    object_template.mass = 1.0;
    object_template.rot_inertia_is_factor = IVP_FALSE;
    if (rot_inertia)
        object_template.rot_inertia.set(rot_inertia);
    else
        object_template.rot_inertia.set(0.1f, 0.1f, 0.1f);

    IVP_U_Quat rotation;
    rotation.init();
    IVP_U_Point position(x, y, z);
    IVP_Ball *ball = environment->create_ball(
        &ball_template, &object_template, &rotation, &position);
    if (simulated)
    {
        ball->ensure_in_simulation_now();
    }
    return ball;
}

class Recording_Time_Event : public IVP_Time_Event
{
public:
    int fired;
    IVP_DOUBLE fired_at;

    Recording_Time_Event() : fired(0), fired_at(-1.0) {}

    virtual void simulate_time_event(IVP_Environment *environment)
    {
        ++fired;
        fired_at = environment->get_current_time().get_time();
    }
};

static int test_contact_speed()
{
#if IVP_ENABLE_X87_EMULATION
    {
        IVP_FPU_Precision_Scope precision(64);
        IVP_U_Float_Point normal, a, b;
        normal.set(1, 0, 0);
        a.set(1, 1, 1);
        b.set(3, 1, 1);
        IVP_Eased_Pair pair = {normal, a, b, 1, 0.5};
        float change[6];
        ivp_evaluate_floats<6>("tangent pair", pair, change);
        CHECK(change[0] == 0.5f && change[3] == -0.5f && change[5] == 0);
        IVP_Delayed_Turn turn = {a.k, b.k, 2, 4, -0.5};
        ivp_evaluate_floats<3>("delayed turn", turn, change);
        CHECK(change[0] == -3 && change[1] == 0.5f && change[2] == 0.5f);
    }
#endif
#if IVP_ENABLE_X87_EMULATION && !defined(IVP_NO_DOUBLE)
    {
        IVP_FPU_Precision_Scope precision(64);
        const float span[] = {3, 4}, velocity[] = {0, 0};
        IVP_Tangential_Impulse solve = {span, velocity, 1, 1, 0, 1, 2.5};
        IVP_Tangential_Impulse::Result result;
        ivp_evaluate_stores<1>("tangent limit", solve, &result);
        CHECK(result.square == 25 && result.x == 1.5f && result.y == 2.0f);
        solve.m01 = 1;
        ivp_evaluate_stores<1>("singular tangent", solve, &result);
        CHECK(result.square < 0);
    }
#endif
#if IVP_ENABLE_X87_EMULATION
    IVP_FPU_Precision_Scope precision(64);
    const IVP_X87_Control control = IVP_X87_Control::current();
    IVP_U_Float_Point spin, arm, speed, normal;
    const float tiny = 1.0f / (1u << 27) / (1u << 28);
    spin.set(tiny, 0, 1);
    arm.set(1, 0, 1);
    speed.set(0, 0, -1);
    normal.set(0, 0, 1);
    IVP_Contact_Speed change = {&spin, &arm, &speed, &normal, true};
    CHECK(change.update(control, IVP_Contact_Speed::INITIAL, 0) == 0);
    change.spill_rotation = false;
    CHECK(change.update(control, IVP_Contact_Speed::INITIAL, 0) == tiny);
    CHECK(change.update(control, IVP_Contact_Speed::ADD, tiny) == 2 * tiny);
    CHECK(change.update(control, IVP_Contact_Speed::SUBTRACT, tiny) == 0);
#if IVP_X87_CERTIFICATES
    const IVP_Contact_Speed::Column column(control);
    spin.set(1.e-38f, 0, 1);
    arm.set(1.e-38f, 0, 1);
    CHECK(change.update(column, IVP_Contact_Speed::INITIAL, 0) == 0);
    speed.set(0, 0, 0);
    spin.set(1.e-38f, 0, 0);
    CHECK(change.update(column, IVP_Contact_Speed::INITIAL, 0) == double(spin.k[0]) * arm.k[0]);
    const uint32_t infinity = 0x7f800000u;
    memcpy(&spin.k[0], &infinity, sizeof(infinity));
    IVP_X87_Certified trial;
    change.candidate(trial, IVP_Contact_Speed::INITIAL, 0);
    CHECK(!trial.decided());
#endif
#endif
    return 0;
}

static int test_edge_ascent()
{
#if IVP_ENABLE_X87_EMULATION
    IVP_FPU_Precision_Scope precision(64);
    IVP_X87_Arithmetic model(IVP_X87_Control::current());
    IVP_Eval::Borrowed fp(model);
    const IVP_DOUBLE offset[3] = {1, -1, 0};
    const float origin[3] = {0, 0, 0};
    float next[3] = {1, 0, 0};
    const IVP_DOUBLE wide[3] = {1.0, 1.0 / (1u << 27) / (1u << 28), -1.0};
    const float ones[3] = {1, 1, 1};
    const IVP_Edge_Origin projection = {wide, ones};
    IVP_DOUBLE distance;
    ivp_evaluate_stores<1>("edge origin", projection, &distance);
    CHECK(distance == wide[1]);
    double precise;
    ivp_evaluate_with<1, IVP_Rounded_Eval>("canceling projection", projection, &precise);
    CHECK(precise == wide[1]);
    const double outside[] = {1e150, 2.0, -1e150};
    const IVP_Edge_Origin rejected = {outside, ones};
    ivp_evaluate_with<1, IVP_Rounded_Eval>("large projection", rejected, &precise);
    CHECK(precise == 0);
    IVP_Edge_Ascent edge = {offset, origin, next, 0, 0};
    IVP_DOUBLE stored;
    bool enabled = false;
#if IVP_X87_CERTIFICATES
    enabled = ivp_x87_can_certify(IVP_X87_Control::current());
#endif
    CHECK(edge.better(fp, stored, enabled));
    CHECK(stored == 1);
    edge.best = stored;
    CHECK(!edge.better(fp, stored, enabled));
    next[1] = 1;
    CHECK(!edge.better(fp, stored, enabled));
    next[1] = 2;
    CHECK(!edge.better(fp, stored, enabled));
    const IVP_DOUBLE direction[3] = {1, 0, 0};
#if IVP_X87_CERTIFICATES
    // A square at a float midpoint needs the full decision.
    const float midpoint[] = {1, 1.0f / 4096, 0};
    const IVP_Edge_Ascent tie = {offset, origin, midpoint, 0, 0};
    float quick;
    CHECK(!ivp_edge_square_store(1, 1.0 / 4096, 0, quick));
    CHECK(!ivp_edge_square_store(1e-200, 0, 0, quick));
    CHECK(ivp_edge_square_store(3, 4, 0, quick) && quick == 25);
    IVP_Certified_Eval trial;
    const float squared = tie.length(trial);
    CHECK(!trial.decided() || squared == tie.length(fp));
    const double canceled[] = {1, 1, 1};
    const IVP_Edge_Gradient small = {canceled, wide, 0};
    bool positive = false;
    double candidate;
    const IVP_Edge_Gradient::Candidate<IVP_Edge_Gradient::MAXIMUM> maximum = {small};
    const bool known = ivp_edge_decide(maximum, candidate, positive);
    if (known)
    {
        double expected;
        CHECK(positive == small.evaluate<IVP_Edge_Gradient::MAXIMUM>(fp, expected));
        CHECK(!positive || candidate == expected);
    }
    CHECK(!small.wrong_sign<IVP_Edge_Gradient::MINIMUM>());
    CHECK(!small.wrong_sign<IVP_Edge_Gradient::MAXIMUM>());
#endif
    IVP_Edge_Gradient gradient = {direction, offset, 0};
    CHECK(gradient.select<IVP_Edge_Gradient::MAXIMUM>(stored) && stored == 1);
    CHECK(!gradient.select<IVP_Edge_Gradient::MINIMUM>(stored) && stored == 1);
    const IVP_DOUBLE reverse[3] = {-1, 0, 0};
    gradient.normal = reverse;
    CHECK(gradient.select<IVP_Edge_Gradient::MINIMUM>(stored) && stored == -1);
    CHECK(gradient.select<IVP_Edge_Gradient::TWO_EDGES>(stored) && stored == -1);
    gradient.limit = -1;
    CHECK(!gradient.select<IVP_Edge_Gradient::TWO_EDGES>(stored));
    // A low bit retained by the dot product decides whether to replace
    // the edge even when storing the new value gives the old limit.
    const IVP_DOUBLE close[3] = {1, wide[1], 0};
    const IVP_DOUBLE diagonal[3] = {1, 1, 0};
    IVP_Edge_Gradient near_tie = {close, diagonal, 1};
    CHECK(near_tie.select<IVP_Edge_Gradient::MAXIMUM>(stored));
    CHECK(stored == 1);
    edge.best = 0;
    for (int i = 1; i < 1000; ++i)
    {
        next[0] = i / 257.0f;
        next[1] = 1;
        CHECK(edge.better(fp, stored, enabled) == (i > 257));
    }
#endif
    return 0;
}

static int test_surface_speed()
{
    IVP_Material_Simple material(0.5, 0.0);
    IVP_Environment *environment = make_environment("surface-speed");
    IVP_Ball *ball = make_ball(environment, &material, 0, 0, 0, IVP_TRUE);
    IVP_Core *core = ball->get_core();
    IVP_U_Float_Point point, spin, center;
    IVP_FPU_Precision_Scope precision(64);
    IVP_Ball *other = make_ball(environment, &material, 5, 0, 0, IVP_TRUE);
    IVP_DOUBLE first, second;
    environment->get_range_manager()->get_coll_range_intra_objects(ball, other, &first, &second);
    CHECK(first > 0 && second > first);
    CHECK(fabs(first + second - environment->get_range_manager()->look_ahead_min_distance_intra) < 1e-5);
    point.set(1, 2, 3);
    spin.set(-1, 4, 2);
    center.set(0, 1, 2);
    core->get_surface_speed_on_test(&point, &center, &spin, &point);
    CHECK(point.k[0] == 8 && point.k[1] == 6 && point.k[2] == -4);
    point.set(1, 2, 3);
    IVP_U_Float_Point linear, angular;
    core->test_push_core(&point, &spin, &spin, &linear, &angular);
    CHECK(linear.k[0] == -core->get_inv_mass());
    CHECK(angular.k[0] == -8 * core->get_inv_rot_inertia()->k[0]);
    CHECK(angular.k[2] == 6 * core->get_inv_rot_inertia()->k[2]);
    core->test_push_core(&point, &spin, &spin, &spin, &point);
    for (int i = 0; i < 3; ++i)
        CHECK(spin.k[i] == linear.k[i] && point.k[i] == angular.k[i]);
    IVP_U_Point center_of_mass(0, 0, 0);
    IVP_U_Float_Point force;
    force.set(1, 0, 0);
    core->speed_change.set_to_zero();
    core->rot_speed_change.set_to_zero();
    core->async_push_core_ws(&center_of_mass, &force);
    CHECK(core->speed_change.k[0] == core->get_inv_mass());
    CHECK(core->rot_speed_change.quad_length() == 0);
    IVP_U_Float_Point zero, axis;
    zero.set_to_zero();
    axis.set(1, 0, 0);
    CHECK(core->calc_correct_virt_mass(&zero, &axis, &axis) == 1);
    CHECK(core->calc_virt_mass_worst_case(&zero) == 1);
    delete environment;
    return 0;
}

static int test_movement_check_seed()
{
    // First draws of the original generator, starting at 1.
    const unsigned seeds[] = {75, 5625, 421875, 31640625, 0x8d71d25bU, 0x7058a0a9U};
    int seed = 1;
    for (unsigned i = 0; i < sizeof(seeds) / sizeof(seeds[0]); ++i)
    {
        CHECK(ivp_rand(seed) == (seeds[i] & 0xffff) / 65536.0f);
        CHECK((unsigned)seed == seeds[i]);
    }

    // One slow ball advances the movement check countdown once per step.
    IVP_Material_Simple material(0.5, 0.0);
    IVP_U_Point gravity(0, 0, 0);
    IVP_Environment *first = make_environment("movement-check-first");
    IVP_Environment *second = make_environment("movement-check-second");
    first->set_gravity(&gravity);
    second->set_gravity(&gravity);
    make_ball(first, &material, 0, 0, 0, IVP_TRUE)->get_core()->speed.set(0.5f, 0, 0);
    make_ball(second, &material, 0, 0, 0, IVP_TRUE)->get_core()->speed.set(0.5f, 0, 0);

    const int intervals[] = {10, 15, 15, 17, 18, 19};
    unsigned previous = 1;
    for (unsigned i = 0; i < sizeof(seeds) / sizeof(seeds[0]); ++i)
    {
        for (int step = 0; step < intervals[i]; ++step)
        {
            CHECK((unsigned)first->get_movement_check_seed() == previous);
            CHECK((unsigned)second->get_movement_check_seed() == previous);
            first->simulate_variable_time_step(0.01f);
            CHECK((unsigned)second->get_movement_check_seed() == previous);
            second->simulate_variable_time_step(0.01f);
        }
        CHECK((unsigned)first->get_movement_check_seed() == seeds[i]);
        CHECK((unsigned)second->get_movement_check_seed() == seeds[i]);
        previous = seeds[i];
    }
    delete second;
    delete first;
    return 0;
}

static int test_time_event()
{
    IVP_Environment *environment = make_environment("legacy-time-event-test");
    environment->simulate_until(IVP_Time(3.0 / 66.0));

    Recording_Time_Event event;
    IVP_Time due = environment->get_current_time() + 0.1;
    environment->get_time_manager()->insert_event(&event, due);
    environment->simulate_until(due + 0.05);

    CHECK(event.fired == 1);
    CHECK(std::fabs(event.fired_at - due.get_time()) < 1e-6);
    delete environment;
    return 0;
}

class Recording_Hull_Event : public IVP_Listener_Hull
{
public:
    Recording_Hull_Event() : fired(false) {}

    IVP_HULL_ELEM_TYPE get_type() override { return IVP_HULL_ELEM_POLYGON; }

    void hull_limit_exceeded_event(IVP_Hull_Manager *manager, IVP_HTIME) override
    {
        fired = true;
        manager->remove_synapse(this);
    }

    void hull_manager_is_going_to_be_deleted_event(IVP_Hull_Manager *manager) override
    {
        manager->remove_synapse(this);
    }

    bool fired;
};

static int test_hull_check_budget()
{
    const IVP_Hull_Deadline<true> deadline = {{1, 0, 1, 0, 1.0 / (1u << 24)}, -1};
    IVP_FLOAT result[2];
    ivp_evaluate_floats<2>("hull deadline test", deadline, result);
    CHECK(result[0] == 0 && result[1] == 1);

    // The retail check decrements its counter after dispatching each synapse.
    const int expected_first_pass[] = {102, 7};
    for (int scenario = 0; scenario < 2; ++scenario)
    {
        Recording_Hull_Event events[105];
        IVP_Environment *environment = make_environment("hull-check-budget-test");
        if (scenario == 1)
            environment->get_anomaly_limits()->max_collision_checks_per_psi = 5;

        IVP_Material_Simple material(0.5, 0.0);
        IVP_Hull_Manager *manager =
            make_ball(environment, &material, 0.0, 0.0, 0.0, IVP_FALSE)->get_hull_manager();
        const IVP_Time now = environment->get_current_time();
        const int event_count = expected_first_pass[scenario] + 3;

        manager->increase_hull_by_x(now, 1.0f, 1.0f, 1.0f);
        for (int i = 0; i < event_count; ++i)
            manager->insert_synapse(&events[i], now, 0.5);

        manager->check_hull_synapses(environment);
        bool first_pass_matches = true;
        for (int i = 0; i < event_count; ++i)
        {
            // Equal keys are dispatched in reverse insertion order.
            if (events[i].fired != (i >= 3))
                first_pass_matches = false;
        }

        manager->increase_hull_by_x(now + 1.0, 1.0f, 1.0f, 1.0f);
        manager->check_hull_synapses(environment);
        const bool queue_empty = !manager->get_sorted_synapses()->has_elements();
        const bool deferred_events_fired = events[0].fired && events[1].fired && events[2].fired;

        delete environment;
        CHECK(first_pass_matches);
        CHECK(queue_empty);
        CHECK(deferred_events_fired);
    }
#if IVP_ENABLE_X87_EMULATION
    {
        // Keep gradient * dt unrounded before accumulating into hull_value_last_vpsi.
        const IVP_FLOAT base_hull = 3.36657453f;
        const IVP_FLOAT dt = 0.0151515156f;
        const IVP_FLOAT grad_in = 3.3984127044677734f;
        const IVP_FLOAT center_grad = 3.398446798324585f;
        for (int pass = 0; pass < 2; ++pass)
        {
            IVP_Environment *environment = make_environment("hull-precision-test");
            IVP_Material_Simple material(0.5, 0.0);
            IVP_Hull_Manager *manager =
                make_ball(environment, &material, 0.0, 0.0, 0.0, IVP_FALSE)->get_hull_manager();
            const IVP_Time now = environment->get_current_time();
            manager->jump_add_hull(base_hull, base_hull);
            manager->increase_hull_by_x(now, dt, grad_in, center_grad);
            if (pass == 0)
            {
                manager->increase_hull_by_x(now + dt, dt, 0.0f, 0.0f);
            }
            else
            {
                IVP_FPU_Precision_Scope scope(24);
                manager->increase_hull_by_x(now + dt, dt, 0.0f, 0.0f);
            }
            const IVP_FLOAT hull = manager->get_current_hull_time();
            const IVP_FLOAT center = manager->get_current_center_hull_time();
            delete environment;
            const IVP_FLOAT expected = pass == 0 ? 3.4180662631988525f : 3.4180660247802734f;
            CHECK(hull == expected);
            CHECK(center == expected);
        }
    }
#endif
    return 0;
}

static int test_car_builder()
{
    IVP_Environment *environment = make_environment("legacy-car-builder-test");
    IVP_Material_Simple material(0.5, 0.0);
    IVP_Real_Object *body = make_ball(environment, &material, 0.0, 0.0, 0.0, IVP_FALSE);

    IVP_U_Vector<IVP_Real_Object> wheels;
    IVP_U_Vector<IVP_U_Float_Point> hardpoints;
    IVP_U_Float_Point hardpoint_storage[4];
    const IVP_DOUBLE positions[4][3] = {
        {-1.0, 0.5, 1.0},
        { 1.0, 0.5, 1.0},
        {-1.0, 0.5, -1.0},
        { 1.0, 0.5, -1.0}
    };
    for (int i = 0; i < 4; ++i)
    {
        wheels.add(make_ball(environment, &material,
                             positions[i][0], positions[i][1], positions[i][2],
                             IVP_FALSE));
        hardpoint_storage[i].set(
            (IVP_FLOAT)positions[i][0],
            (IVP_FLOAT)positions[i][1],
            (IVP_FLOAT)positions[i][2]);
        hardpoints.add(&hardpoint_storage[i]);
    }

    int result = 1;
    {
        IVP_Constraint_Solver_Car solver(
            IVP_INDEX_X, IVP_INDEX_Y, IVP_INDEX_Z, IVP_FALSE);
        result = solver.init_constraint_system(
            environment, body, wheels, hardpoints) == IVP_OK ? 0 : 1;
    }
    delete environment;
    CHECK(result == 0);
    return 0;
}

static int test_merge_duplicate()
{
    IVP_Environment *environment = make_environment("legacy-merge-test");
    IVP_Material_Simple material(0.5, 0.0);

    IVP_U_Vector<IVP_Real_Object> empty;
    environment->merge_objects(&empty);

    IVP_Real_Object *object = make_ball(
        environment, &material, 0.0, 0.0, 0.0, IVP_FALSE);
    IVP_Core *original_core = object->get_core();

    IVP_U_Vector<IVP_Real_Object> objects;
    objects.add(object);
    objects.add(object);
    environment->merge_objects(&objects);

    CHECK(object->get_core() == original_core);
    CHECK(original_core->objects.len() == 1);

    IVP_Real_Object *moving = make_ball(
        environment, &material, 2.0, 0.0, 0.0, IVP_TRUE);
    IVP_Core *moving_core = moving->get_core();
    IVP_U_Vector<IVP_Real_Object> moving_objects;
    moving_objects.add(moving);
    environment->merge_objects(&moving_objects);
    CHECK(moving->get_core() == moving_core);
    CHECK(moving_core->objects.len() == 1);

    IVP_Real_Object *shared_first = make_ball(
        environment, &material, 4.0, 0.0, 0.0, IVP_FALSE);
    IVP_Real_Object *shared_second = make_ball(
        environment, &material, 6.0, 0.0, 0.0, IVP_FALSE);
    IVP_U_Vector<IVP_Real_Object> pair;
    pair.add(shared_first);
    pair.add(shared_second);
    environment->merge_objects(&pair);
    IVP_Core *shared_core = shared_first->get_core();
    CHECK(shared_second->get_core() == shared_core);
    CHECK(shared_core->objects.len() == 2);

    IVP_U_Vector<IVP_Real_Object> shared_objects;
    shared_objects.add(shared_first);
    environment->merge_objects(&shared_objects);
    CHECK(shared_first->get_core() == shared_core);
    CHECK(shared_second->get_core() == shared_core);
    CHECK(shared_core->objects.len() == 2);

    IVP_U_Vector<IVP_Real_Object> many_objects;
    for (int i = 0; i < 7; ++i)
    {
        many_objects.add(make_ball(
            environment, &material, 10.0 + i * 2.0, 0.0, 0.0, IVP_FALSE));
    }
    environment->merge_objects(&many_objects);
    IVP_Core *many_core = many_objects.element_at(0)->get_core();
    CHECK(many_core->objects.len() == 7);
    for (int i = 1; i < many_objects.len(); ++i)
    {
        CHECK(many_objects.element_at(i)->get_core() == many_core);
    }

    delete environment;
    return 0;
}

static int test_attach_self()
{
    IVP_Environment *environment = make_environment("legacy-attach-test");
    IVP_Material_Simple material(0.5, 0.0);
    IVP_Real_Object *object = make_ball(
        environment, &material, 0.0, 0.0, 0.0, IVP_FALSE);
    IVP_Core *original_core = object->get_core();

    IVP_Object_Attach::attach_object(object, object, -1.0);

    CHECK(object->get_core() == original_core);
    CHECK(original_core->objects.len() == 1);
    delete environment;
    return 0;
}

class Collision_Sample : public IVP_3D_Solver
{
public:
    using IVP_3D_Solver::calc_nullstelle;
    IVP_U_Matrix *sample;
    IVP_DOUBLE get_value(IVP_U_Matrix *a, IVP_U_Matrix *)
    {
        sample = a;
        return 0.01;
    }
};

static int test_collision_candidates()
{
    IVP_Environment *environment = make_environment("collision-candidates");
    IVP_Material_Simple material(0.5, 0.0);
    IVP_Ball *first = make_ball(environment, &material, 0, 0, 0, IVP_FALSE);
    IVP_Ball *second = make_ball(environment, &material, 3, 0, 0, IVP_FALSE);
    first->enable_collision_detection();
    second->enable_collision_detection();
    IVP_OV_Element *a = first->get_ov_element(), *b = second->get_ov_element();
    IVP_OV_Tree_Manager *tree = environment->get_ov_tree_manager();
    tree->remove_ov_element(a);
    tree->remove_ov_element(b);

    // Exercise both ancestor and subbox searches at the same boundary.
    IVP_FPU_Precision_Scope precision(64);
    const float offset = 1.0f / 67108864.0f;
    for (int order = 0; order < 2; ++order)
    {
        for (int step = 0; step <= 4; ++step)
        {
            a->center.set(-step * offset, 0, 0);
            b->center.set(0.625f, step == 1 ? 1.0f / 131072.0f : 0, 0);
            const float radius = 0.125f + 2 * offset;
            IVP_U_Vector<IVP_OV_Element> candidates;
            const float r0 = order ? radius : 0.5f, r1 = order ? 0.5f : radius;
            tree->insert_ov_element(order ? b : a, r0, r0, NULL);
            tree->insert_ov_element(order ? a : b, r1, r1, &candidates);
            CHECK((candidates.index_of(order ? b : a) >= 0) == (step <= 2));
            tree->remove_ov_element(a);
            tree->remove_ov_element(b);
        }
    }
    delete environment;
    return 0;
}

#if IVP_ENABLE_X87_EMULATION
class Grid_Contact : public IVP_Listener_Collision
{
public:
    double time;
    Grid_Contact() : IVP_Listener_Collision(IVP_LISTENER_COLLISION_CALLBACK_PRE_COLLISION), time(-1.0) {}
    void event_pre_collision(IVP_Event_Collision *event) override
    {
        if (time < 0.0) time = event->environment->get_current_time().get_time();
    }
};
#endif

static int test_collision_steps()
{
#ifndef IVP_NO_DOUBLE
    IVP_Environment *environment = make_environment("collision-step-test");
    IVP_Material_Simple material(0.5, 0.0);
    IVP_Cache_Object *object = make_ball(environment, &material, 0, 0, 0, IVP_FALSE)->get_cache_object();
    IVP_U_Matrix_Cache cache(object);
    cache.m_world_f_object[1] = &cache.matrizes[1];
    cache.m_world_f_object[2] = &cache.matrizes[2];
    Collision_Sample solver;
    solver.set_max_deviation(1.0);
    IVP_FPU_Precision_Scope precision(64);
    IVP_DOUBLE start = 0.01;
    IVP_Time now = cache.base_time, result;
    const IVP_Time middle = solver.calc_nullstelle(now, now + start, 0.01, 0.02, 0, cache.object, cache.object);
    CHECK(fabs(middle.get_seconds() - (now.get_seconds() + 0.005)) < 1e-12);
    solver.sample = NULL;
    // The first possible crossing is just past the end of this interval.
    CHECK(!solver.find_first_t_for_value_max_dev(-std::ldexp(1.0, -65), now, now + start,
                                                0, &cache, &cache, &start, &result));
    CHECK(!solver.sample);
    // In contact, the step is just below two cache slots before truncation.
    CHECK(solver.find_first_t_for_value_coll(0.02, std::ldexp(1.0, -62), now, now + 0.02,
                                             &cache, &cache, &start, &result));
    CHECK(solver.sample == &cache.matrizes[1]);
    CHECK(result - now == 0.0);
    CHECK(solver.find_first_t_for_value_coll(0.02, 0.0, now, now + 0.02,
                                             &cache, &cache, &start, &result));
    CHECK(solver.sample == &cache.matrizes[2]);
    object->remove_reference();
    delete environment;

#if IVP_ENABLE_X87_EMULATION
    // Edge-edge (KK) collision timing far from the origin suffers catastrophic
    // cancellation in H.dot(k_point) - H.dot(l_point) if evaluated in binary64.
    {
        IVP_Environment *kk_env = make_environment("kk-collision-precision-test");
        IVP_U_Point zero_gravity(0, 0, 0);
        kk_env->set_gravity(&zero_gravity);
        IVP_Material_Simple kk_mat(0.5, 0.0);

        IVP_U_Point a0(-1.0, 0.0, 0.0), a1(1.0, 0.0, 0.0), a2(0.0, -1.0, 0.0);
        IVP_U_Point b0(0.0, 0.0, -1.0), b1(0.0, 0.0, 1.0), b2(0.0, 1.0, 0.0);
        IVP_SurfaceBuilder_Ledge_Soup soup_a, soup_b;
        soup_a.insert_ledge(IVP_SurfaceBuilder_Pointsoup::convert_triangle_to_compace_ledge(&a0, &a1, &a2));
        soup_b.insert_ledge(IVP_SurfaceBuilder_Pointsoup::convert_triangle_to_compace_ledge(&b0, &b1, &b2));
        IVP_Compact_Surface *surf_a = soup_a.compile();
        IVP_Compact_Surface *surf_b = soup_b.compile();
        CHECK(surf_a && surf_b);

        IVP_SurfaceManager_Polygon sm_a(surf_a), sm_b(surf_b);
        IVP_Template_Real_Object tmpl;
        tmpl.material = &kk_mat;
        tmpl.mass = 1.0;
        tmpl.rot_inertia_is_factor = IVP_FALSE;
        tmpl.rot_inertia.set(0.1f, 0.1f, 0.1f);
        tmpl.physical_unmoveable = IVP_TRUE;

        IVP_U_Quat rot_a, rot_b;
        rot_a.x = 0.05; rot_a.y = 0.1; rot_a.z = 0.15; rot_a.w = 1.0;
        rot_a.normize_quat();
        rot_b.x = -0.07; rot_b.y = 0.12; rot_b.z = -0.03; rot_b.w = 1.0;
        rot_b.normize_quat();
        IVP_U_Point pos_a(65536.125, -17.375, -16384.625);
        IVP_U_Point pos_b(65536.125, -17.375 + 0.01055, -16384.625);

        IVP_Polygon *poly_a = kk_env->create_polygon(&sm_a, &tmpl, &rot_a, &pos_a);
        tmpl.physical_unmoveable = IVP_FALSE;
        IVP_Polygon *poly_b = kk_env->create_polygon(&sm_b, &tmpl, &rot_b, &pos_b);
        poly_b->ensure_in_simulation_now();
        poly_b->get_core()->speed_damp_factor = 0.0f;
        poly_b->get_core()->rot_speed_damp_factor.set_to_zero();
        poly_b->get_core()->speed.set(0.0f, -2.0f, 0.0f);

        Grid_Contact kk_contact;
        kk_env->add_listener_collision_global(&kk_contact);
        poly_a->enable_collision_detection();
        poly_b->enable_collision_detection();
        kk_env->simulate_dtime(0.02);
        kk_env->remove_listener_collision_global(&kk_contact);
        CHECK(kk_contact.time == 3.4543202218628721e-06);

        delete kk_env;
        ivp_free_aligned(surf_a);
        ivp_free_aligned(surf_b);
    }
#endif
#endif
    return 0;
}

static int test_matrix_cache()
{
    IVP_Environment *environment = make_environment("legacy-cache-test");
    IVP_Material_Simple material(0.5, 0.0);
    IVP_Real_Object *object = make_ball(
        environment, &material, 0.0, 0.0, 0.0, IVP_FALSE);
    IVP_Cache_Object *cache_object = object->get_cache_object();
    IVP_U_Matrix_Cache cache(cache_object);
    IVP_U_Matrix *matrix = cache.calc_matrix_at(
        environment->get_current_time() + 1.0,
        IVP_3D_SOLVER_MAX_STEPS_PER_PSI + 1);
    CHECK(matrix != NULL);
    matrix = cache.calc_matrix_at(environment->get_current_time() - 1.0, -1);
    CHECK(matrix != NULL);
    cache_object->remove_reference();
    delete environment;
    return 0;
}

static int test_sphere_grid(bool anisotropic)
{
    IVP_Environment *environment = make_environment("legacy-sphere-grid-test");
    IVP_Material_Simple material(0.5, 0.0);
    IVP_U_Memory memory;
    memory.init_mem();

    IVP_FLOAT heights[100];
    for (int i = 0; i < 100; ++i)
    {
        heights[i] = 0.0f;
    }
    IVP_Template_Compact_Grid grid_template;
    grid_template.row_info.n_points = 10;
    grid_template.row_info.maps_to = IVP_INDEX_X;
    grid_template.row_info.invert_axis = IVP_FALSE;
    grid_template.column_info.n_points = 10;
    grid_template.column_info.maps_to = IVP_INDEX_Z;
    grid_template.column_info.invert_axis = IVP_FALSE;
    grid_template.height_maps_to = IVP_INDEX_Y;
    grid_template.height_invert_axis = IVP_TRUE;
    grid_template.grid_field_size = 1.0f;
    grid_template.position_origin_os.set(0.0f, 0.0f, 0.0f);

    IVP_Compact_Grid *grid = IVP_GridBuilder_Array::convert_array_to_compact_grid(
        &memory, &grid_template, heights);
    CHECK(grid != NULL);

    IVP_Template_Real_Object object_template;
    object_template.material = &material;
    object_template.physical_unmoveable = IVP_TRUE;
    object_template.rot_inertia_is_factor = IVP_FALSE;
    object_template.rot_inertia.set(1.0f, 1.0f, 1.0f);
    IVP_U_Quat rotation;
    rotation.init();
    IVP_U_Point position(0.0, 0.0, 0.0);
    IVP_Real_Object *object = environment->create_polygon(
        new IVP_SurfaceManager_Grid(grid), &object_template, &rotation, &position);

    IVP_Sphere_Solver_Template sphere_template;
    sphere_template.center.set(4.5, 0.0, 4.5);
    sphere_template.radius = 0.75;
    sphere_template.max_traversal_depth = 2;
    IVP_Sphere_Solver solver;
    CHECK(solver.check_sphere_against_object(&sphere_template, object));

    sphere_template.center.set(20.0, 0.0, 20.0);
    CHECK(!solver.check_sphere_against_object(&sphere_template, object));

#if IVP_ENABLE_X87_EMULATION
    IVP_U_Point gravity(0, 0, 0);
    environment->set_gravity(&gravity);
    // Adding the radius in single precision loses the low bits of this gap.
    const float gap = 0.02167917f;
    material.elasticity = 0.3f;
    if (anisotropic)
    {
        material.second_friction_x_enabled = IVP_TRUE;
        material.second_friction_x = 0.25;
    }
    IVP_Ball *ball = make_ball(environment, &material, 4.25, 0.5 + gap, 4.375, IVP_TRUE);
    ball->get_core()->speed_damp_factor = 0.0f;
    if (anisotropic)
        ball->get_core()->speed.set(1.25f, -2, 1.75f);
    else
        ball->get_core()->speed.set(0, -2, 0);
    Grid_Contact contact;
    environment->add_listener_collision_global(&contact);
    object->enable_collision_detection();
    ball->enable_collision_detection();
    environment->simulate_dtime(0.02);
    environment->remove_listener_collision_global(&contact);
    // With no acceleration the ball reaches the default contact distance at a constant speed.
    const float expected = (gap - 0.01f) / 2.0f;
    CHECK(contact.time == expected);
    // Both surfaces have the same elasticity. Rounding the energy loss to
    // float before subtracting it from one changes the rebound speed.
    CHECK(ball->get_core()->speed.k[1] == 2.0f * material.elasticity);
    if (anisotropic)
    {
        // Win32 oblique impact with two friction coefficients. Intermediate
        // float products in the ellipse change both sliding and spin.
        CHECK(ball->get_core()->speed.k[0] == 0.8757896423339844f);
        CHECK(ball->get_core()->speed.k[2] == 1.2261052131652832f);
        CHECK(ball->get_core()->rot_speed.k[0] == 2.619075298309326f);
        CHECK(ball->get_core()->rot_speed.k[2] == -1.870768427848816f);
    }
#endif

    delete environment;
    ivp_free_aligned(grid);
    return 0;
}

static int test_merged_core()
{
    IVP_Environment *environment = make_environment("legacy-merged-core-test");
    IVP_Material_Simple material(0.5, 0.0);
    IVP_Real_Object *first = make_ball(
        environment, &material, -1.0, 0.0, 0.0, IVP_FALSE);
    IVP_Real_Object *second = make_ball(
        environment, &material, 1.0, 0.0, 0.0, IVP_FALSE);

    IVP_Core_Merged *merged = new IVP_Core_Merged(
        first->get_core(), second->get_core());
    CHECK(std::fabs(merged->q_world_f_core_next_psi.w) > 0.5);
    delete merged;
    delete environment;
    return 0;
}

static int test_surface_deviation()
{
    IVP_FPU_Precision_Scope precision(64);
    IVP_Compact_Surface *surface = static_cast<IVP_Compact_Surface *>(
        ivp_malloc_aligned(sizeof(IVP_Compact_Surface), 16));
    CHECK(surface);
    surface->mass_center.k[0] = surface->mass_center.k[1] = surface->mass_center.k[2] = 0.0f;
    surface->upper_limit_radius = 2.1144819259643555f;
    surface->max_factor_surface_deviation = 99;
    IVP_U_Float_Point center;
    center.set(0.01203924925f, 0, 0);
    IVP_FLOAT radius, deviation;
    IVP_SurfaceManager_Polygon(surface).get_radius_and_radius_dev_to_given_center(
        &center, &radius, &deviation);
    CHECK(radius == 2.126521110534668f);
    CHECK(deviation == 0.84937411546707153f);
#if IVP_ENABLE_X87_EMULATION
    // Rounding the Y difference to float before squaring lowers the radius by one ULP.
    surface->mass_center.k[0] = -0.0019309795461595058f;
    surface->mass_center.k[1] = -1.859112024307251f;
    surface->mass_center.k[2] = -0.10032609105110168f;
    surface->upper_limit_radius = 7.816598415374756f;
    center.set(0.0f, 4.0f, 0.0f);
    IVP_SurfaceManager_Polygon(surface).get_radius_and_radius_dev_to_given_center(
        &center, &radius, &deviation);
    CHECK(radius == 13.676569938659668f);
#endif
    ivp_free_aligned(surface);
    return 0;
}

static int test_collision_speed()
{
    IVP_Environment *environment = make_environment("collision-speed-test");
    IVP_U_Point gravity(0, 0, 0);
    environment->set_gravity(&gravity);
    IVP_Material_Simple material(0.5, 0.0);
    IVP_Core *core = make_ball(environment, &material, 0.0, 0.0, 0.0, IVP_TRUE)->get_core();
    core->speed_damp_factor = 0.0f;
    core->speed.set(-1.210710394e-7f, -0.006914272904f, 0.3357878029f);
    environment->simulate_dtime(0.02);
    // Rounding the squared speed before the root delays or advances queued impacts.
    CHECK(core->current_speed == 0.33585897088050842f);
#if IVP_ENABLE_X87_EMULATION && !defined(IVP_NO_DOUBLE)
    IVP_FPU_Precision_Scope precision(64);
    IVP_Core *other = make_ball(environment, &material, 3, 0, 0, IVP_FALSE)->get_core();
    core->current_speed = 1;
    other->current_speed = 0;
    core->max_surface_rot_speed = 1.0f / (1u << 24);
    other->max_surface_rot_speed = 1.0f / (1u << 24);
    IVP_Mindist_Event_Solver solver;
    solver.calculate_speed_bounds(core, other);
    CHECK(solver.sum_max_surface_rot_speed == 1.0 / (1u << 23));
    CHECK(solver.worst_case_speed == 1.0 + 1.0 / (1u << 23));
#endif
    delete environment;
    return 0;
}

static int test_gyroscopic_step()
{
    IVP_Environment *environment = make_environment("gyroscopic-step-test");
    IVP_U_Point gravity(0, 0, 0);
    environment->set_gravity(&gravity);
    IVP_Material_Simple material(0.5, 0.0);
    IVP_U_Float_Point inertia;
    inertia.set(0.08f, 0.11f, 0.145f);
    IVP_Core *core = make_ball(environment, &material, 0, 0, 0, IVP_TRUE, &inertia)->get_core();
    CHECK(!core->rot_inertias_are_equal);
    core->rot_speed.set(12.73f, -8.153f, 15.19f);
    environment->simulate_dtime(1.0 / 66.0);
    // The third substep loses one ULP in Y if the inertia products are float.
    CHECK(core->rot_speed.k[1] == -6.366503238678f);
    CHECK(std::fabs(core->q_world_f_core_next_psi.y + 0.05660331308179824) < 1e-14);
    CHECK(core->abs_omega == 21.4585781097f);
    delete environment;
    return 0;
}

static int test_slow_damping()
{
#if IVP_ENABLE_X87_EMULATION
    {
        IVP_FPU_Precision_Scope precision(64);
        const IVP_Damped_Energy damping = {1.0 + 1.0 / (1u << 27), 1.0f};
        IVP_Damped_Energy::Result result;
        ivp_evaluate_stores<1>("energy cache", damping, &result);
        CHECK(result.positive && result.cached == 1 && result.amount > result.cached);
    }
#endif
    IVP_Environment *environment = make_environment("slow-damping-test");
    IVP_Material_Simple material(0.5, 0.0);
    IVP_Core *core = make_ball(environment, &material, 0.0, 0.0, 0.0, IVP_FALSE)->get_core();
    IVP_FPU_Precision_Scope precision(64);
    const IVP_Movement_Type state = core->movement_state;
    core->movement_state = IVP_MT_SLOW;
    core->speed_damp_factor = 0.6f;
    core->speed.set(0, 0, 0.06461827457f);
    core->global_damp_core(1.0 / 66.0);
    core->movement_state = state;
    // A float spill of the slow damping sum lowers the result by one ULP.
    CHECK(core->speed.k[2] == 0.06393293291f);

#if IVP_ENABLE_X87_EMULATION
    // Near-unity quaternion dot products keep extended bits before squaring in calc_movement_state.
    core->pos_world_f_core_last_psi.set_to_zero();
    core->position_world_f_core_calm_reference[0].set_to_zero();
    core->position_world_f_core_calm_reference[1].set_to_zero();
    core->q_world_f_core_calm_reference[0].x = 0.5f;
    core->q_world_f_core_calm_reference[0].y = 0.0f;
    core->q_world_f_core_calm_reference[0].z = 0.0f;
    core->q_world_f_core_calm_reference[0].w = 1.0f;
    core->q_world_f_core_calm_reference[1] = core->q_world_f_core_calm_reference[0];
    core->q_world_f_core_next_psi.x = 1.1102230246251565e-16;
    core->q_world_f_core_next_psi.y = 0.0;
    core->q_world_f_core_next_psi.z = 0.0;
    core->q_world_f_core_next_psi.w = 0.9999749996886097;
    core->q_world_f_core_last_psi.x = 0.5;
    core->q_world_f_core_last_psi.y = 0.0;
    core->q_world_f_core_last_psi.z = 0.0;
    core->q_world_f_core_last_psi.w = 1.0;
    core->time_of_calm_reference[0] = 0.0f;
    core->time_of_calm_reference[1] = 0.0f;
    CHECK(core->calc_movement_state(IVP_Time(0.0)) == IVP_MT_MOVING);
    {
        IVP_FPU_Precision_Scope narrow(53);
        core->q_world_f_core_calm_reference[0] = core->q_world_f_core_calm_reference[1];
        core->time_of_calm_reference[0] = 0.0f;
        CHECK(core->calc_movement_state(IVP_Time(0.0)) == IVP_MT_SLOW);
    }
#endif
    delete environment;
    return 0;
}

static int test_friction_pressure()
{
#if IVP_ENABLE_X87_EMULATION && IVP_VECFPU_SIZE == 1
    IVP_FPU_Precision_Scope precision(64);
    IVP_Environment *environment = make_environment("friction-pressure");
    IVP_U_Point gravity(0, -9.81f, 0);
    environment->set_gravity(&gravity);
    IVP_Material_Simple material(0.5, 0.0);
    IVP_Core *core = make_ball(environment, &material, 0, 0, 0, IVP_FALSE)->get_core();
    core->speed.set(-0.25f, 0, 0);
    IVP_U_Memory *memory = environment->get_memory_manager();
    memory->start_memory_transaction();
    {
        IVP_Friction_System system(environment);
        system.reorder_mindists_for_complex();
        IVP_Event_Sim event(environment, 1.0 / 66.0);
        IVP_Friction_Solver solver(&system, &event);
        IVP_Friction_Info_For_Core springs;
        IVP_Impact_Solver_Long_Term info;
        info.contact_core[0] = core;
        info.contact_cross_nomal_cs[0].set_to_zero();
        info.surf_normal.set(1, 0, 0);
        info.friction.friction_infos[0] = &springs;
        info.friction.has_negative_pull_since = -1;
        info.friction.dist_len = -0.0125f;
        info.virtual_mass = 0.625f;
        info.inv_virtual_mass = 1.6f;
        solver.contact_info_vector.add(&info);

        IVP_Great_Matrix_Many_Zero &matrix = solver.dist_change_mat;
        IVP_DOUBLE row[4], desired[2], result[2];
        matrix.matrix_values = row;
        matrix.desired_vector = desired;
        matrix.result_vector = result;
        matrix.columns = matrix.aligned_row_len = 1;
        int active = -1;
        CHECK(solver.calc_solver_PSI(&system, &active) == 1 && active == 0);
        CHECK(desired[0] == -0.21750000026077032);

        // These pushes straddle the adhesion threshold at the given gravity.
        solver.correct_x_factor = 0.375;
        IVP_DOUBLE push = 0.1635000007;
        CHECK(solver.test_gauss_solution_suggestion(&push, &active, 1, memory) == IVP_FAULT);
        push = 0.163500001;
        CHECK(solver.test_gauss_solution_suggestion(&push, &active, 1, memory) == IVP_OK);

        // An inactive row with a tiny negative residual must fail the trial.
        const IVP_DOUBLE small = 1.0 / 134217728.0;
        matrix.columns = matrix.aligned_row_len = 2;
        row[0] = 1 + small;
        row[1] = -1;
        result[0] = 1 - small;
        result[1] = 1;
        desired[0] = 0;
        CHECK(matrix.matrix_check_unequation_line(0) == IVP_FAULT);
        row[0] = 4;
        row[1] = -2;
        row[2] = -2;
        row[3] = 1;
        desired[0] = 8;
        desired[1] = -2;
        solver.normize_constraint_equ();
        CHECK(solver.correct_x_factor == 2 && row[1] == -0.5);
        CHECK(desired[0] == 1 && desired[1] == -0.25);

        IVP_FLOAT impulse = 0.75f, tension = 0.4f;
        const volatile IVP_FLOAT residual = solver.do_penalty_step(&impulse, &tension, 0.41f, 0.87f);
        CHECK(impulse == 0.6458125114440918f && tension == 0.037625014781951904f);
        CHECK(residual == 0.0014156417455524206f);

        // Single-contact static friction keeps closing speed extended until storing the impulse.
        core->speed.set(-2.904355525970459f, -0.30303075909614563f, 0.35578626394271851f);
        core->rot_speed.set(-0.7480238676071167f, -1.1665287017822266f, 0.65889191627502441f);
        info.surf_normal.set(0.0f, -1.0f, 0.0f);
        info.contact_cross_nomal_cs[0].set(0.0f, 1.6476011666100021e-08f, -8.9255207669225456e-09f);
        info.virtual_mass = 1.8999999761581421f;
        const IVP_FLOAT desired_gap = 0.019999999552965164f;
        const IVP_FLOAT gap_len = 0.019999980926513672f;
        const IVP_Static_Impulse single = {&info, desired_gap, gap_len, 1.0f};
        IVP_DOUBLE stored;
        ivp_evaluate_stores<1>("static friction", single, &stored);
        CHECK(stored == 0.57575842275679978);
        {
            IVP_Eval fp;
            const IVP_Eval::Value cs = info.get_closing_speed(fp);
            const IVP_Eval::Value gdiff = fp(desired_gap) - fp(gap_len);
            const IVP_Eval::Value a = IVP_Friction_Solver::calc_desired_gap_speed(fp, cs, gdiff, 1.0f);
            CHECK(fp.store_double(a * fp(info.virtual_mass)) == 0.57575842275679978);
        }
        {
            IVP_FPU_Precision_Scope narrow(53);
            IVP_Eval fp;
            const IVP_Eval::Value cs = info.get_closing_speed(fp);
            const IVP_Eval::Value gdiff = fp(desired_gap) - fp(gap_len);
            const IVP_Eval::Value a = IVP_Friction_Solver::calc_desired_gap_speed(fp, cs, gdiff, 1.0f);
            CHECK(fp.store_double(a * fp(info.virtual_mass)) == 0.57575842275679989);
        }
    }
    memory->end_memory_transaction();
    delete environment;
#endif
    return 0;
}

static int test_constraint_solve()
{
#if IVP_ENABLE_X87_EMULATION && IVP_VECFPU_SIZE == 1
    IVP_FPU_Precision_Scope precision(64);
    const IVP_DOUBLE small = 1.0 / 134217728.0;
    IVP_DOUBLE a[4] = {1, 1 + small, 0, 1};
    IVP_DOUBLE b[2] = {1, 1 - small}, x[2];
    IVP_Great_Matrix_Many_Zero matrix;
    matrix.columns = matrix.aligned_row_len = 2;
    matrix.matrix_values = a;
    matrix.desired_vector = b;
    matrix.result_vector = x;
    CHECK(matrix.solve_great_matrix_many_zero() == IVP_OK);
    CHECK(x[0] == small * small && x[1] == 1 - small);

    // A zero pivot permits a redundant equation but rejects an inconsistent one.
    a[3] = 0;
    b[1] = 1;
    CHECK(matrix.solve_lower_null_matrix() == IVP_FAULT);
    CHECK(x[0] == 0 && x[1] == 0);
    b[1] = 0;
    CHECK(matrix.solve_lower_null_matrix() == IVP_OK);

    // Start with three active constraints. Removing the first two requires
    // rescaling L before the next solve.
    IVP_U_Memory memory;
    memory.init_mem();
    IVP_Linear_Constraint_Solver solver;
    IVP_DOUBLE rows[16] = {7, 1, -2, 0, 1, 7, -1, 2, -2, -1, 7, -1, 0, 2, -1, 7};
    IVP_DOUBLE desired[4] = {-2, 0, 3, 5}, result[4];
    CHECK(solver.init_and_solve_lc(rows, desired, result, 4, 3, &memory) == IVP_OK);
    CHECK(result[0] == 0 && result[1] == 0);
    CHECK(result[2] == 0.5416666666666665 && result[3] == 0.7916666666666666);

    // A limiting step whose x87 quotient rounds differently from direct binary64 division.
    IVP_DOUBLE ring[16] = {7, -1, 0, -1, -1, 7, -1, 0, 0, -1, 7, -1, -1, 0, -1, 7};
    IVP_DOUBLE load[4] = {-2, 1, 0, 0};
    CHECK(solver.init_and_solve_lc(ring, load, result, 4, 2, &memory) == IVP_OK);
    CHECK(result[2] == 0.021276595744680854 && result[3] == 0.0030395136778115506);
#endif
    return 0;
}

static int test_constraint_rows()
{
#if IVP_ENABLE_X87_EMULATION && IVP_VECFPU_SIZE == 1
    IVP_FPU_Precision_Scope precision(64);
    const IVP_DOUBLE large = 9007199254740992.0;
    const IVP_DOUBLE small = 1.0 / 134217728.0;
    IVP_DOUBLE lower[9] = {-large, 1, large, 0, 1, 0, 0, 0, 1};
    IVP_DOUBLE upper[9] = {1, 1, large, 0, 1, 0, 0, 0, 1};
    IVP_DOUBLE input[3] = {1, 1, 1}, temp[3], output[3];
    IVP_Incr_L_U_Matrix matrix;
    matrix.n_sub = matrix.aligned_row_len = 3;
    matrix.L_matrix = lower;
    matrix.U_matrix = upper;
    matrix.mult_vec = input;
    matrix.temp_vec = temp;
    matrix.out_vec = output;
    matrix.mult_vec_with_L();
    CHECK(temp[0] == 1 && temp[1] == 1 && temp[2] == 1);
    temp[0] = large;
    matrix.solve_vec_with_U();
    CHECK(output[0] == -1 && output[1] == 1 && output[2] == 1);

    // The product rounds to one in binary64 before subtraction.
    lower[1] = 1 + small;
    matrix.add_neg_row_to_row_l_u(0, 1, 1 - small);
    CHECK(lower[4] == small * small);
    {
        IVP_FPU_Precision_Scope reduced(53);
        matrix.mult_vec_with_L();
        CHECK(temp[0] == 2);
        lower[4] = 1;
        matrix.add_neg_row_to_row_l_u(0, 1, 1 - small);
        CHECK(lower[4] == 0);
    }
#endif
    return 0;
}

static int test_contact_reaction()
{
    IVP_Environment *environment = make_environment("contact-reaction-test");
    IVP_Material_Simple material(0.5, 0.0);
    IVP_Core *core = make_ball(environment, &material, 0, 0, 0, IVP_FALSE)->get_core();
    IVP_U_Point point(0.5, 0.25, 0.125);
    IVP_U_Float_Point x, y;
    x.set(1, 0, 0);
    y.set(0, 1, 0);
    IVP_Solver_Core_Reaction reaction;
    reaction.init_reaction_solver_translation_ws(core, 0, point, &x, &y, 0);
    // Unit mass, inverse inertia 10. The solver fills the upper triangle.
    const IVP_U_Matrix3 &matrix = reaction.m_velocity_ds_f_impulse_ds;
    CHECK(matrix.get_elem(0, 0) == 1.78125);
    CHECK(matrix.get_elem(0, 1) == -1.25);
    CHECK(matrix.get_elem(1, 1) == 3.65625);
    reaction.init_reaction_solver_translation_ws(core, core, point, &y, 0, 0);
    CHECK(matrix.get_elem(0, 0) == 7.3125);
    reaction.init_reaction_solver_translation_ws(core, 0, point, &y, &x, 0);
    CHECK(matrix.get_elem(1, 1) == 1.78125);
    CHECK(matrix.get_elem(0, 1) == -1.25);
    delete environment;

    CHECK(IVP_Mutual_Energizer::calc_energy_potential(-4, 1, 1, 1, 1) == 4);
    CHECK(IVP_Mutual_Energizer::calc_energy_potential(0, 1, 2, 1, 0.5) == 0);
    CHECK(IVP_Mutual_Energizer::calc_energy_potential(3, 1, 2, 1, 0.5) == 3);
#if IVP_ENABLE_X87_EMULATION && !defined(IVP_NO_DOUBLE)
    IVP_FPU_Precision_Scope precision(64);
    // The second body's energy is stored as binary64 before subtraction.
    const volatile double energy = IVP_Mutual_Energizer::calc_energy_potential(1.2345, 2.5, 7.0, 0.4, 1.0 / 7.0);
    CHECK(energy == 1.4036752302631577);
#endif
    return 0;
}

#if IVP_ENABLE_X87_EMULATION
class Test_Penetration_Manager : public IVP_Anomaly_Manager
{
public:
    IVP_FLOAT get_push_speed_penetration(IVP_Real_Object *, IVP_Real_Object *) { return 0.375f; }
};
#endif

static int test_virtual_mass()
{
    IVP_Environment *environment = make_environment("legacy-virtual-mass-test");
    IVP_Material_Simple material(0.5, 0.0);
    IVP_Ball *ball = make_ball(environment, &material, 0.0, 0.0, 0.0, IVP_FALSE);
    IVP_U_Float_Point center, direction;
    center.set_to_zero();
    direction.set(0.6f, 0.8f, 0.0f);

    // At the center of a unit mass the test push produces the input velocity.
    // Squaring and adding in single precision would round its length to one.
    IVP_FPU_Precision_Scope precision(64);
    const double x = direction.k[0], y = direction.k[1];
    const double expected = 1.0 / std::sqrt(x * x + y * y);
    const double mass = ball->get_core()->calc_correct_virt_mass(&center, &direction, &direction);
#if IVP_ENABLE_X87_EMULATION
    IVP_U_Float_Point offset;
    offset.set(1, 0, 0);
    IVP_X87_Arithmetic fp(IVP_X87_Arithmetic::PRECISION_64);
    const IVP_U_Float80 wide = ball->get_core()->calc_virt_mass_worst_case_extended(fp, &offset);
    const IVP_U_Float80 reference = fp.divide(fp.load(1.0), fp.load(11.0));
    CHECK(fp.compare(wide, reference) == IVP_X87_Arithmetic::EQUAL);
    CHECK(fp.compare(wide, fp.load(fp.store_double(wide))) != IVP_X87_Arithmetic::EQUAL);
    // Force the public result to binary64 even when Win32 returns it in ST(0).
    const volatile IVP_DOUBLE stored = ball->get_core()->calc_virt_mass_worst_case(&offset);
    CHECK(stored == fp.store_double(reference));
    const IVP_FLOAT masses[4] = {2, 3, 4, 5};
    offset.set(1, 2, 3);
    CHECK(ivp_contact_inverse_mass(&offset, masses, 0.5f) == 55.5f);
    // Preserve the previous contact's contribution through cancellation.
    offset.set(1, 0, 0);
    const float edge_masses[4] = {1, 0, 0, 1.0f / (1u << 25)};
    CHECK(ivp_contact_inverse_mass(&offset, edge_masses, -1) == edge_masses[3]);
    Test_Penetration_Manager custom;
    CHECK(fp.store_float(custom.get_push_speed_penetration_extended(fp, ball, 0)) == 0.375f);
#endif
    delete environment;
    CHECK(std::fabs(mass - expected) < 1e-15);
    return 0;
}

static int test_zero_inertia()
{
    IVP_Environment *environment = make_environment("legacy-zero-inertia-test");
    IVP_Material_Simple material(0.5, 0.0);
    IVP_Template_Ball ball_template;
    ball_template.radius = 0.5f;
    IVP_Template_Real_Object object_template;
    object_template.material = &material;
    object_template.mass = 1.0;
    object_template.rot_inertia_is_factor = IVP_FALSE;
    object_template.rot_inertia.set_to_zero();
    IVP_U_Quat rotation;
    rotation.init();
    IVP_U_Point position(0.0, 0.0, 0.0);

    IVP_Real_Object *object = environment->create_ball(
        &ball_template, &object_template, &rotation, &position);
    const IVP_U_Float_Point *inertia = object->get_core()->get_rot_inertia();
    CHECK(inertia->k[0] > 0.0f);
    CHECK(inertia->k[1] > 0.0f);
    CHECK(inertia->k[2] > 0.0f);
    delete environment;
    return 0;
}

struct Stable_Client { int id; };
static IVP_BOOL compare_clients(const void *a, const void *b)
{
    return static_cast<const Stable_Client *>(a)->id < static_cast<const Stable_Client *>(b)->id ? IVP_TRUE : IVP_FALSE;
}

class Ordered_Contact : public IVP_Listener_Collision
{
public:
    int first = 0, second = 0;
    Ordered_Contact() : IVP_Listener_Collision(IVP_LISTENER_COLLISION_CALLBACK_PRE_COLLISION) {}
    void event_pre_collision(IVP_Event_Collision *event) override
    {
        if (first) return;
        first = static_cast<Stable_Client *>(event->contact_situation->objects[0]->client_data)->id;
        second = static_cast<Stable_Client *>(event->contact_situation->objects[1]->client_data)->id;
    }
};

static int test_client_data_order()
{
    for (int policy = 0; policy < 2; ++policy)
    for (int swapped = 0; swapped < 2; ++swapped)
    {
        Stable_Client clients[2];
        clients[swapped].id = 10;
        clients[1 - swapped].id = 20;
        IVP_Environment *environment = make_environment("client_data_order");
        if (policy) environment->set_client_data_compare(compare_clients);
        IVP_U_Point gravity(0, 0, 0);
        environment->set_gravity(&gravity);
        IVP_Material_Simple material(0.4, 0.3);
        IVP_Real_Object *objects[2];
        for (int i = 0; i < 2; ++i)
        {
            IVP_Template_Ball ball;
            ball.radius = 0.5f;
            IVP_Template_Real_Object object;
            object.material = &material;
            object.mass = 1;
            IVP_U_Quat rotation;
            rotation.init();
            IVP_U_Point position(i ? 1.0 : -1.0, i ? 0.1 : 0.0, 0);
            objects[i] = environment->create_ball(&ball, &object, &rotation, &position);
            objects[i]->client_data = &clients[i ? 1 - swapped : swapped];
            objects[i]->ensure_in_simulation_now();
            objects[i]->get_core()->speed.set(i ? -1.0f : 1.0f, 0, 0);
            objects[i]->enable_collision_detection();
        }
        Ordered_Contact contact;
        environment->add_listener_collision_global(&contact);
        environment->simulate_dtime(1.0);
        const int expected = policy ? 20 : clients[1].id;
        CHECK(contact.first == expected);
        CHECK(contact.second == 30 - expected);
        environment->remove_listener_collision_global(&contact);
        delete environment;
    }
    return 0;
}

// Counts the pushes of the first impact system that runs into its limit.
class Push_Limit : public IVP_Listener_Collision
{
public:
    int pushes, deleted;
    Push_Limit() : IVP_Listener_Collision(IVP_LISTENER_COLLISION_CALLBACK_PRE_COLLISION |
        IVP_LISTENER_COLLISION_CALLBACK_POST_COLLISION), pushes(0), deleted(0) {}
    void event_pre_collision(IVP_Event_Collision *event) override
    {
        sum_before = event->environment->get_statistic_manager()->impact_sum_sys;
        deleted_before = event->environment->get_statistic_manager()->mindists_deleted;
    }
    void event_post_collision(IVP_Event_Collision *event) override
    {
        // The statistics count one for the system itself.
        const int count = event->environment->get_statistic_manager()->impact_sum_sys - sum_before - 1;
        if (pushes || count < 1000) return;
        pushes = count;
        deleted = event->environment->get_statistic_manager()->mindists_deleted - deleted_before;
    }
private:
    int sum_before, deleted_before;
};

// A ball that bounces without loss between two fixed ones is pushed to and fro inside one impact system. The 2002
// physics_RT.dll stops that after push 5001 and deletes the mindist that started the system.
static int test_impact_push_limit()
{
    IVP_Environment *environment = make_environment("legacy-impact-push-limit-test");
    IVP_U_Point gravity(0.0, 0.0, 0.0);
    environment->set_gravity(&gravity);
    IVP_Material_Simple material(0.0, 1.0);
    Push_Limit listener;
    environment->add_listener_collision_global(&listener);

    IVP_Template_Ball ball_template;
    ball_template.radius = 0.5f;
    IVP_Template_Real_Object object_template;
    object_template.material = &material;
    object_template.mass = 1.0;
    object_template.rot_inertia_is_factor = IVP_FALSE;
    object_template.rot_inertia.set(0.1f, 0.1f, 0.1f);
    IVP_U_Quat rotation;
    rotation.init();
    IVP_Ball *ball = NULL;
    const double x[3] = {-1.01, 1.01, 0.0};
    for (int i = 0; i < 3; ++i)
    {
        object_template.physical_unmoveable = i < 2 ? IVP_TRUE : IVP_FALSE;
        IVP_U_Point position(x[i], 0.0, 0.0);
        ball = environment->create_ball(&ball_template, &object_template, &rotation, &position);
        ball->enable_collision_detection();
    }
    ball->ensure_in_simulation_now();
    ball->get_core()->speed_damp_factor = 0.0f;
    ball->get_core()->speed.set(0.1f, 0.0f, 0.0f);
    environment->simulate_dtime(1.0 / 66.0);

    CHECK(listener.pushes == 5001);
    CHECK(listener.deleted == 1);
    environment->remove_listener_collision_global(&listener);
    delete environment;
    return 0;
}

class Projection_Test : public IVP_Mindist_Minimize_Solver
{
public:
    static int run()
    {
        IVP_U_Point first, second;
        IVP_U_Float_Point normal;
        first.set(5, 4, 3);
        second.set(1, 2, 3);
        normal.set(2, -1, 7);
        if (calc_contact_center_projection(&first, &second, &normal) != 6) return 1;

        // The Y and Z products must cancel before adding X.
        first.set(1, 1e30, -1e30);
        second.set_to_zero();
        normal.set(1, 1, 1);
        if (calc_contact_center_projection(&first, &second, &normal) != 1) return 1;
        first.set(2, 3, 4);
        second.set(1, 2, 3);
        first.calc_cross_product(&first, &second);
        return first.k[0] == 1 && first.k[1] == -2 && first.k[2] == 1 ? 0 : 1;
    }
};

class Ball_Face : public IVP_Mindist_Minimize_Solver
{
public:
    explicit Ball_Face(IVP_Mindist *md) : IVP_Mindist_Minimize_Solver(md) {}
    IVP_MRC_TYPE minimize(IVP_Cache_Ball *ball, IVP_Cache_Ledge_Point *face)
    {
        return p_minimize_BF(ball, mindist->get_synapse(1)->edge, face);
    }
};

class Contact_Info : public IVP_Contact_Point_Fast
{
public:
    static IVP_Impact_Solver_Long_Term *of(IVP_Contact_Point *contact)
    {
        return contact->*(&Contact_Info::tmp_contact_info);
    }
};

// The 2002 physics_RT.dll tests C0 alone after these compares, so an unordered one decides like "less".
static int test_unordered_compares()
{
    const IVP_DOUBLE nan = std::numeric_limits<IVP_DOUBLE>::quiet_NaN();
    IVP_U_Point a(-1.0, 0.0, -1.0), b(1.0, 0.0, -1.0), c(0.0, 0.0, 1.0);
    IVP_SurfaceBuilder_Ledge_Soup soup;
    soup.insert_ledge(IVP_SurfaceBuilder_Pointsoup::convert_triangle_to_compace_ledge(&a, &b, &c));
    IVP_Compact_Surface *surface = soup.compile();
    CHECK(surface);
    IVP_SurfaceManager_Polygon manager(surface);
    IVP_Material_Simple material(0.5, 0.0);

    IVP_Environment *environment = make_environment("unordered-compares");
    IVP_Template_Real_Object object_template;
    object_template.material = &material;
    object_template.physical_unmoveable = IVP_TRUE;
    IVP_U_Quat rotation;
    rotation.init();
    IVP_U_Point position(0, 0, 0);
    IVP_Polygon *polygon = environment->create_polygon(&manager, &object_template, &rotation, &position);
    polygon->enable_collision_detection();
    IVP_Ball *over_face = make_ball(environment, &material, 0.0, 0.51, 0.0, IVP_TRUE);
    IVP_Ball *at_edge = make_ball(environment, &material, 0.0, 0.0, -1.51, IVP_TRUE);

    over_face->enable_collision_detection();
    CHECK(over_face->get_first_exact_synapse());
    IVP_Mindist *mindist = over_face->get_first_exact_synapse()->get_mindist();
    CHECK(mindist->get_synapse(1)->get_status() == IVP_ST_TRIANGLE);
    IVP_Cache_Object *cache = over_face->get_cache_object();
    {
        IVP_Synapse_Real *face = mindist->get_synapse(1);
        IVP_Cache_Ledge_Point cache_face(polygon, face->edge->get_compact_ledge());
        cache_face.tmp.synapse = face;
        IVP_Cache_Ball cache_ball;
        cache_ball.object = over_face;
        cache_ball.cache_object = cache;
        cache_ball.tmp.synapse = mindist->get_synapse(0);
        CHECK(Ball_Face(mindist).minimize(&cache_ball, &cache_face) == IVP_MRC_OK);
        cache->m_world_f_object.vv.set(nan, nan, nan);
        CHECK(Ball_Face(mindist).minimize(&cache_ball, &cache_face) == IVP_MRC_BACKSIDE);
        cache_face.remove_reference();
    }
    cache->remove_reference();

    at_edge->enable_collision_detection();
    IVP_Synapse_Real *synapse = at_edge->get_first_exact_synapse();
    while (synapse && synapse->get_mindist()->get_synapse(1)->get_status() != IVP_ST_EDGE) synapse = synapse->get_next();
    CHECK(synapse);
    mindist = synapse->get_mindist();
    IVP_Contact_Point *contact = new IVP_Contact_Point(mindist);
    cache = at_edge->get_cache_object();
    environment->get_sim_unit_mem()->start_memory_transaction();
    contact->recalc_friction_s_vals();
    CHECK(!Contact_Info::of(contact)->friction_is_broken);
    cache->m_world_f_object.vv.set(nan, nan, nan);
    contact->recalc_friction_s_vals();
    CHECK(Contact_Info::of(contact)->friction_is_broken);
    environment->get_sim_unit_mem()->end_memory_transaction();
    cache->remove_reference();
    // The environment holds positions that are not numbers now: it is not taken down.
    return 0;
}

static int check_triangle_normal(IVP_Compact_Ledge *ledge, unsigned bits)
{
    const IVP_Compact_Edge *edge = ledge->get_first_triangle()->get_first_edge();
    IVP_Compact_Poly_Point *array = ledge->get_point_array();
    IVP_Compact_Poly_Point &p0 = array[edge->get_start_point_index()];
    IVP_Compact_Poly_Point &p1 = array[edge->get_next()->get_start_point_index()];
    IVP_Compact_Poly_Point &p2 = array[edge->get_prev()->get_start_point_index()];
    IVP_U_Point normal;
    IVP_U_Float_Point normal_float;

    // Twice the signed area, including reversed winding and collinear points.
    p0.set(0, 0, 0);
    p1.set(2, 0, 0);
    for (int y = -3; y <= 3; y += 3)
    {
        p2.set(1, y, 0);
        IVP_CLS.calc_hesse_vec_object_not_normized(edge, ledge, &normal);
        IVP_CLS.calc_hesse_vec_object_not_normized(edge, ledge, &normal_float);
        CHECK(normal.k[0] == 0 && normal.k[1] == 0 && normal.k[2] == 2 * y);
        CHECK(normal_float.k[0] == 0 && normal_float.k[1] == 0 && normal_float.k[2] == 2 * y);
    }

    // Only the previous edge loses 2^-55 at 64-bit precision.
    const float tiny = 1.0f / (1u << 27) / (1u << 28);
    const float residual = bits == 64 ? -tiny : 0.0f;
    for (int x = 0; x < 3; ++x)
    {
        const int y = (x + 1) % 3;
        const int z = (x + 2) % 3;
        p0.set(0, 0, 0);
        p0.k[x] = tiny;
        p1.set(1, 1, 1);
        p1.k[z] = 0;
        p2.set(1, 1, 1);
        IVP_CLS.calc_hesse_vec_object_not_normized(edge, ledge, &normal);
        IVP_CLS.calc_hesse_vec_object_not_normized(edge, ledge, &normal_float);
        CHECK(normal.k[x] == 1 && normal.k[y] == -1 && normal.k[z] == residual);
        CHECK(normal_float.k[x] == 1 && normal_float.k[y] == -1 && normal_float.k[z] == residual);
    }

    // At PC64, 1 + 2^-24 + 2^-55 rounds up in float but to the midpoint in double.
    const float half_ulp = 1.0f / (1u << 24);
    p0.set(0, -tiny, 0);
    p1.set(half_ulp, 1, 0);
    p2.set(-1, 1, 0);
    IVP_CLS.calc_hesse_vec_object_not_normized(edge, ledge, &normal);
    IVP_CLS.calc_hesse_vec_object_not_normized(edge, ledge, &normal_float);
    CHECK(normal.k[2] == (bits == 24 ? 1.0 : 1.0 + half_ulp));
    CHECK(normal_float.k[2] == (bits == 64 ? 1.0f + 2 * half_ulp : 1.0f));

    // The cross product may write over one of its operands.
    p0.set(0.5f, 0, 0);
    p1.set(1, 1, 0);
    p2.set(1, 1, 1);
    IVP_CLS.calc_hesse_vec_object_not_normized(edge, ledge, &normal);
    CHECK(normal.k[0] == 1 && normal.k[1] == -0.5 && normal.k[2] == 0);
    IVP_U_Point v;
    v.set(0.5, 1, 1);
    normal.calc_cross_product(&normal, &v);
    CHECK(normal.k[0] == -0.5 && normal.k[1] == -1 && normal.k[2] == 1.25);
    return 0;
}

static int test_triangle_normal()
{
    IVP_U_Point a(0, 0, 0), b(1, 0, 0), c(0, 1, 0);
    IVP_Compact_Ledge *ledge = IVP_SurfaceBuilder_Pointsoup::convert_triangle_to_compace_ledge(&a, &b, &c);
    CHECK(ledge);
    int result = 0;
#if IVP_ENABLE_X87_EMULATION && !defined(IVP_NO_DOUBLE)
    const unsigned bits[] = {24, 53, 64};
    for (int i = 0; i < 3; ++i)
    {
        IVP_FPU_Precision_Scope precision(bits[i]);
        result |= check_triangle_normal(ledge, bits[i]);
    }
#else
    result = check_triangle_normal(ledge, sizeof(IVP_DOUBLE) == sizeof(float) ? 24 : 53);
#endif
    ivp_free_aligned(ledge);
    return result;
}

int main(int argc, char **argv)
{
    IVP_Region region;
    IVP_Region_Scope scope(&region);
    if (argc != 2)
    {
        std::fprintf(stderr, "usage: %s <defect>\n", argv[0]);
        return 2;
    }
    if (std::strcmp(argv[1], "contact_projection") == 0) return Projection_Test::run();
    if (std::strcmp(argv[1], "contact_speed") == 0) return test_contact_speed();
    if (std::strcmp(argv[1], "edge_ascent") == 0) return test_edge_ascent();
    if (std::strcmp(argv[1], "surface_speed") == 0) return test_surface_speed();
    if (std::strcmp(argv[1], "triangle_normal") == 0) return test_triangle_normal();
    if (std::strcmp(argv[1], "movement_check_seed") == 0) return test_movement_check_seed();
    if (std::strcmp(argv[1], "time_event") == 0) return test_time_event();
    if (std::strcmp(argv[1], "hull_check_budget") == 0) return test_hull_check_budget();
    if (std::strcmp(argv[1], "car_builder") == 0) return test_car_builder();
    if (std::strcmp(argv[1], "merge_duplicate") == 0) return test_merge_duplicate();
    if (std::strcmp(argv[1], "attach_self") == 0) return test_attach_self();
    if (std::strcmp(argv[1], "collision_candidates") == 0) return test_collision_candidates();
    if (std::strcmp(argv[1], "collision_steps") == 0) return test_collision_steps();
    if (std::strcmp(argv[1], "matrix_cache") == 0) return test_matrix_cache();
    if (std::strcmp(argv[1], "sphere_grid") == 0) return test_sphere_grid(false);
    if (std::strcmp(argv[1], "anisotropic_friction") == 0) return test_sphere_grid(true);
    if (std::strcmp(argv[1], "merged_core") == 0) return test_merged_core();
    if (std::strcmp(argv[1], "surface_deviation") == 0) return test_surface_deviation();
    if (std::strcmp(argv[1], "collision_speed") == 0) return test_collision_speed();
    if (std::strcmp(argv[1], "slow_damping") == 0) return test_slow_damping();
    if (std::strcmp(argv[1], "gyroscopic_step") == 0) return test_gyroscopic_step();
    if (std::strcmp(argv[1], "virtual_mass") == 0) return test_virtual_mass();
    if (std::strcmp(argv[1], "friction_pressure") == 0) return test_friction_pressure();
    if (std::strcmp(argv[1], "constraint_solve") == 0) return test_constraint_solve();
    if (std::strcmp(argv[1], "constraint_rows") == 0) return test_constraint_rows();
    if (std::strcmp(argv[1], "contact_reaction") == 0) return test_contact_reaction();
    if (std::strcmp(argv[1], "zero_inertia") == 0) return test_zero_inertia();
    if (std::strcmp(argv[1], "impact_push_limit") == 0) return test_impact_push_limit();
    if (std::strcmp(argv[1], "unordered_compares") == 0) return test_unordered_compares();
    if (std::strcmp(argv[1], "client_data_order") == 0) return test_client_data_order();
    std::fprintf(stderr, "unknown defect: %s\n", argv[1]);
    return 2;
}

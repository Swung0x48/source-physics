#include <clocale>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#if defined(_WIN32)
#include <process.h>
#else
#include <spawn.h>
#include <sys/wait.h>
#include <cerrno>
extern char **environ;
#endif

#include "ref_runner.hxx"
#include <ivu_region.hxx>

namespace {

const char *scenario_name(ref_runner::Scenario scenario) {
    switch (scenario) {
        case ref_runner::SCENARIO_FREEFALL: return "freefall";
        case ref_runner::SCENARIO_TWO_BALLS: return "two_balls";
        case ref_runner::SCENARIO_SLOPE_FRICTION: return "slope_friction";
        case ref_runner::SCENARIO_SPRINGS: return "springs";
        case ref_runner::SCENARIO_ROPE: return "rope";
        case ref_runner::SCENARIO_MOTOR: return "motor";
        case ref_runner::SCENARIO_BUOYANCY: return "buoyancy";
        case ref_runner::SCENARIO_CUBES: return "cubes";
        case ref_runner::SCENARIO_FORCE_ACTUATOR: return "force_actuator";
        case ref_runner::SCENARIO_FORCEFIELD: return "forcefield";
        case ref_runner::SCENARIO_STIFF_SPRING: return "stiff_spring";
        case ref_runner::SCENARIO_CHECK_DISTANCE: return "check_distance";
        case ref_runner::SCENARIO_COLLISION_FILTER: return "collision_filter";
        case ref_runner::SCENARIO_MOTION_CONTROLLER: return "motion_controller";
        case ref_runner::SCENARIO_PHANTOM: return "phantom";
        case ref_runner::SCENARIO_VEHICLE: return "vehicle";
        case ref_runner::SCENARIO_CAR_REAL_WHEELS: return "car_real_wheels";
        case ref_runner::SCENARIO_CONCAVE_STATIC: return "concave_static";
        case ref_runner::SCENARIO_COMPOUND_DYNAMIC: return "compound_dynamic";
        case ref_runner::SCENARIO_CONVEX_HULLS: return "convex_hulls";
        case ref_runner::SCENARIO_GRID_TERRAIN: return "grid_terrain";
        case ref_runner::SCENARIO_HULL_PILE: return "hull_pile";
        case ref_runner::SCENARIO_GALTON: return "galton";
        case ref_runner::SCENARIO_FAST_IMPACTS: return "fast_impacts";
        case ref_runner::SCENARIO_SPAWN_REMOVE: return "spawn_remove";
        case ref_runner::SCENARIO_LONG_RANGE: return "long_range";
        case ref_runner::SCENARIO_HULL_BUDGET: return "hull_budget";
        case ref_runner::SCENARIO_TORQUE: return "torque";
        case ref_runner::SCENARIO_STABILIZER: return "stabilizer";
        case ref_runner::SCENARIO_FLOATING: return "floating";
        case ref_runner::SCENARIO_WORLD_FRICTION: return "world_friction";
        case ref_runner::SCENARIO_GOLEM: return "golem";
        case ref_runner::SCENARIO_FIXED_KEYED: return "fixed_keyed";
        case ref_runner::SCENARIO_HINGE_LIMITS: return "hinge_limits";
        case ref_runner::SCENARIO_CARDAN_TENSE: return "cardan_tense";
        case ref_runner::SCENARIO_SLIDER_LIMITS: return "slider_limits";
        case ref_runner::SCENARIO_CONSTRAINT_BREAK: return "constraint_break";
        case ref_runner::SCENARIO_ATTACHER: return "attacher";
        case ref_runner::SCENARIO_ACTUATOR_EXTRA: return "actuator_extra";
        case ref_runner::SCENARIO_AIRBOAT: return "airboat";
        case ref_runner::SCENARIO_FAKE_JETSKI: return "fake_jetski";
        case ref_runner::SCENARIO_RAYCAST_CAR_DRIVE: return "raycast_car_drive";
        case ref_runner::SCENARIO_CHECK_DIST_EVENTS: return "check_dist_events";
        case ref_runner::SCENARIO_GOLEM_BEAM: return "golem_beam";
        case ref_runner::SCENARIO_UNIVERSE_EVICT: return "universe_evict";
        case ref_runner::SCENARIO_MERGE_OBJECTS: return "merge_objects";
        case ref_runner::SCENARIO_OBJECT_ATTACH: return "object_attach";
        case ref_runner::SCENARIO_MERGE_BUOYANCY: return "merge_buoyancy";
        case ref_runner::SCENARIO_ANCHOR_FOLLOW: return "anchor_follow";
        default: return 0;
    }
}

// This reference tool is also built outside the engine, without VxMath.
template<size_t N>
bool sibling_path(char (&path)[N], const char *argv0, const char *file) {
    const char *exe = argv0 ? argv0 : "";
    const char *base = exe;
    for (const char *p = exe; *p; ++p) {
        if (*p == '/' || *p == '\\') base = p + 1;
    }
    const size_t prefix = static_cast<size_t>(base - exe);
    if (prefix >= N || strlen(file) >= N - prefix) return false;
    memcpy(path, exe, prefix);
    strcpy(path + prefix, file);
    return true;
}

bool file_exists(const char *path) {
    std::FILE *fp = std::fopen(path, "rb");
    if (!fp) {
        return false;
    }
    std::fclose(fp);
    return true;
}

struct BenchmarkTimes {
    long long simulate_ns;
    long long total_ns;
    BenchmarkTimes() : simulate_ns(0), total_ns(0) {}
};

long long steady_now_ns() {
    return std::chrono::duration_cast<std::chrono::nanoseconds>(
               std::chrono::steady_clock::now().time_since_epoch()).count();
}

bool run_benchmark_world(const ref_runner::RunnerConfig &cfg, BenchmarkTimes *times) {
    const long long total_start = steady_now_ns();
    IVP_Application_Environment appl_env;
    IVP_Environment_Manager *mgr = IVP_Environment_Manager::get_environment_manager();
    IVP_Environment *env = mgr->create_environment(&appl_env, "ivp_reference_runner", 0);
    env->reset_time();
    env->set_delta_PSI_time(cfg.dt);

    ref_runner::SceneObjects scene;
    ref_runner::ScenarioResources resources;
    if (!ref_runner::setup_scenario(cfg.scenario, env, &scene, &resources)) {
        resources.cleanup();
        delete env;
        return false;
    }

    long long simulate_ns = 0;
    for (int step = 1; step <= cfg.steps; ++step) {
        if (resources.step_hook) resources.step_hook(step, env, &resources);
        IVP_Time target = env->get_current_time() + cfg.dt;
        const long long start = steady_now_ns();
        env->simulate_until(target);
        simulate_ns += steady_now_ns() - start;
    }
    resources.cleanup();
    delete env;
    times->simulate_ns += simulate_ns;
    times->total_ns += steady_now_ns() - total_start;
    return true;
}

int run_benchmark(const ref_runner::RunnerConfig &cfg) {
    for (int i = 0; i < cfg.warmup; ++i) {
        BenchmarkTimes ignored;
        if (!run_benchmark_world(cfg, &ignored)) return 2;
    }
    const long long minimum_ns = (long long)(cfg.min_sample_ms * 1000000.0);
    for (int sample = 0; sample < cfg.samples; ++sample) {
        BenchmarkTimes aggregate;
        int worlds = 0;
        do {
            if (!run_benchmark_world(cfg, &aggregate)) return 2;
            ++worlds;
        } while (aggregate.simulate_ns < minimum_ns);
        std::printf(
            "{\"schema\":\"libivp-benchmark-v1\",\"kind\":\"scenario\","
            "\"implementation\":\"reference\",\"scenario\":\"%s\","
            "\"sample\":%d,\"worlds\":%d,\"steps_per_world\":%d,"
            "\"dt\":%.17g,\"simulate_ns\":%lld,\"total_ns\":%lld}\n",
            scenario_name(cfg.scenario), sample, worlds, cfg.steps, cfg.dt,
            aggregate.simulate_ns, aggregate.total_ns);
    }
    return 0;
}

int run_c17_test_scenarios(const char *argv0, const ref_runner::RunnerConfig &cfg) {
    const char *name = scenario_name(cfg.scenario);
    if (!name) {
        return -1;
    }

#if defined(_WIN32)
    const char *exe_name = "test_scenarios.exe";
    const char *nested_name = "ivp-c17\\test_scenarios.exe";
#else
    const char *exe_name = "test_scenarios";
    const char *nested_name = "ivp-c17/test_scenarios";
#endif
    char test_scenarios_path[32768], temp_output_path[32768];
    if (!sibling_path(test_scenarios_path, argv0, exe_name)) return -1;
    if (!file_exists(test_scenarios_path) &&
        (!sibling_path(test_scenarios_path, argv0, nested_name) || !file_exists(test_scenarios_path)))
        return -1;
    if (!sibling_path(temp_output_path, argv0, "ivp_reference_runner_delegate.jsonl")) return -1;

    char dt_str[64], steps_str[32];
    std::snprintf(dt_str, sizeof(dt_str), "%.17g", cfg.dt);
    std::snprintf(steps_str, sizeof(steps_str), "%lld", static_cast<long long>(cfg.steps));
    const char *args[] = {test_scenarios_path, "--scenario", name, "--steps", steps_str,
                          "--dt", dt_str, "--output", temp_output_path, nullptr};
#if defined(_WIN32)
    int rc = static_cast<int>(_spawnv(_P_WAIT, test_scenarios_path, args));
#else
    pid_t child;
    int rc = posix_spawn(&child, test_scenarios_path, nullptr, nullptr, const_cast<char **>(args), environ);
    if (!rc) {
        int status;
        pid_t result;
        do {
            result = waitpid(child, &status, 0);
        } while (result < 0 && errno == EINTR);
        rc = result < 0 || !WIFEXITED(status) || WEXITSTATUS(status);
    }
#endif
    if (rc != 0) {
        std::remove(temp_output_path);
        return -1;
    }

    std::FILE *in = std::fopen(temp_output_path, "rb");
    if (!in) {
        return -1;
    }

    char buf[8192];
    while (true) {
        std::size_t n = std::fread(buf, 1, sizeof(buf), in);
        if (n > 0) {
            std::fwrite(buf, 1, n, stdout);
        }
        if (n < sizeof(buf)) {
            if (std::feof(in)) {
                break;
            }
            std::fclose(in);
            std::remove(temp_output_path);
            return -1;
        }
    }

    std::fclose(in);
    std::remove(temp_output_path);
    return 0;
}

} // namespace

int main(int argc, char **argv) {
    IVP_Region region;
    IVP_Region_Scope scope(&region);
    std::setlocale(LC_NUMERIC, "C");

    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--help") == 0 || std::strcmp(argv[i], "-h") == 0) {
            ref_runner::print_usage(argv[0]);
            return 0;
        }
    }

    ref_runner::RunnerConfig cfg;
    if (!ref_runner::parse_args(argc, argv, &cfg)) {
        return 2;
    }

    if (!cfg.benchmark) {
        int delegated_rc = run_c17_test_scenarios(argv[0], cfg);
        if (delegated_rc == 0) {
            return 0;
        }
    }

    if (cfg.benchmark) return run_benchmark(cfg);

    IVP_Application_Environment appl_env;
    IVP_Environment_Manager *mgr = IVP_Environment_Manager::get_environment_manager();
    IVP_Environment *env = mgr->create_environment(&appl_env, "ivp_reference_runner", 0);
    env->reset_time();
    env->set_delta_PSI_time(cfg.dt);

    ref_runner::SceneObjects scene;
    ref_runner::ScenarioResources resources;

    if (!ref_runner::setup_scenario(cfg.scenario, env, &scene, &resources)) {
        std::fprintf(stderr, "Scenario not implemented: %d\n", (int)cfg.scenario);
        resources.cleanup();
        delete env;
        return 2;
    }

    ref_runner::snapshot_frame(cfg.scenario, 0, cfg.dt, env, &scene);
    for (int step = 1; step <= cfg.steps; ++step) {
        if (resources.step_hook) {
            resources.step_hook(step, env, &resources);
        }
        IVP_Time target = env->get_current_time() + cfg.dt;
        env->simulate_until(target);
        ref_runner::snapshot_frame(cfg.scenario, step, cfg.dt, env, &scene);
    }

    resources.cleanup();
    delete env;
    return 0;
}

# IVP for reCK2

`reck2/pending` supports reCK2 collision replay and physics snapshots. It holds all of doyaGu/ivp `master` up to [`8d3b2f8`](https://github.com/doyaGu/ivp/commit/8d3b2f8) (2026-12-31) and the changes below. We understand that upstream aims to reproduce the original game's behavior, so we keep extra host interfaces here.

| Change | Use and effect on game results | Upstream status |
| --- | --- | --- |
| Software x87 | On 64-bit builds, `IVP_X87_CERTIFICATES` speeds up motion, collision and solver math when it can establish the same stored bits or decision. Uncertain cases use emulation. The default is off. `CHECK` compares both paths. | [#7](https://github.com/doyaGu/ivp/pull/7) is under review upstream. Triangle normals use upstream's expression when the certified path leaves a case open. |
| Cached hulls | `select_conversion_precision()` lets a cache hit select the same 64-bit precision as building a hull, so later calculations round the same way. | Upstream made this internal on 2026-12-29 when it removed the hull provider from [physics_RT #4](https://github.com/doyaGu/physics_RT/pull/4). |
| Snapshot access | The friend class `IVP_PhysicsRT_Snapshot` can restore private solver state and link watchers without creating duplicate children. Normal simulation still finds children immediately. | Restoring the solver is new functionality absent from the original game. |
| Contact ordering | A host can check whether its identity comparator is installed before starting playback. The query leaves contact order unchanged. | Downstream diagnostic. |
| Performance counter | The timers around the parts of a step are compiled in only when the build defines `IVP_ENABLE_PERFORMANCE_COUNTER`. They read the clock several times a step, and nothing read them. Results do not change. | Local change. |
| Several environments | Environments can be simulated on threads of their own, and may change threads between steps. The running impact, the objects waiting for deletion, the change counter and the bundled Qhull's state are kept per thread, and the list of environments is guarded. An environment alone gives the same results. | Kept here for reCK2. |
| Memory of a world | `IVP_Region` holds all memory of one environment in chunks that never move. A host copies its bytes out and back to restore the solver, with no contact or pair rebuilt. `p_malloc` and the classes with the line `IVP_POOLED` take from the region that an `IVP_Region_Scope` names for the thread, and a block knows its own region when it is freed. **Every caller must open a scope**: an allocation without one ends the program. Blocks carry 8 bytes more. Results do not change. | Restoring the solver is new functionality absent from the original game. |

## Upstream changes missing here

Upstream made the precision selection internal to hull conversion in `0e81694`. The public function is back as a revert of that commit. Nothing else is missing.

# IVP for reCK2

`reck2/pending` supports reCK2 collision replay and physics snapshots. We compared it with doyaGu/ivp `master` at [`bb6df90aedba`](https://github.com/doyaGu/ivp/commit/bb6df90aedba70f69c2aaf006cab4f7b25de7310) on 2026-12-30. We understand that upstream aims to reproduce the original game's behavior, so we keep extra host interfaces here.

| Change | Use and effect on game results | Upstream status |
| --- | --- | --- |
| Triangle normals | In x87 mode, keep one edge and the cross products in extended precision until the double result is stored. This aims to match the game's rounding and can change contact timing and replay outcomes. | [#6](https://github.com/doyaGu/ivp/pull/6) is under review upstream. |
| Software x87 | On 64-bit builds, `IVP_X87_CERTIFICATES` speeds up motion, collision and solver math when it can establish the same stored bits or decision. Uncertain cases use emulation. The default is off. `CHECK` compares both paths. | [#7](https://github.com/doyaGu/ivp/pull/7) includes the normal fix and is under review upstream. The optimization itself should preserve results. |
| Cached hulls | `select_conversion_precision()` lets a cache hit select the same 64-bit precision as building a hull, so later calculations round the same way. | Upstream made this internal on 2026-12-29 when it removed the hull provider from [physics_RT #4](https://github.com/doyaGu/physics_RT/pull/4). |
| Snapshot access | The friend class `IVP_PhysicsRT_Snapshot` can restore private solver state and link watchers without creating duplicate children. Normal simulation still finds children immediately. | Restoring the solver is new functionality absent from the original game. |
| Contact ordering | A host can check whether its identity comparator is installed before starting playback. The query leaves contact order unchanged. | Downstream diagnostic. |
| Performance counter | The timers around the parts of a step are compiled in only when the build defines `IVP_ENABLE_PERFORMANCE_COUNTER`. They read the clock several times a step, and nothing read them. Results do not change. | Local change. |
| Several environments | Environments can be simulated on threads of their own, and may change threads between steps. The running impact, the objects waiting for deletion, the change counter and the bundled Qhull's state are kept per thread, and the list of environments is guarded. An environment alone gives the same results. | Kept here for reCK2. |

## Upstream changes missing here

Besides moving precision selection into hull conversion, upstream updated libx87 from `2092cb0` to `acc56a0` for 24-bit and 53-bit arithmetic and adjusted indentation in the impact solver's push limit code.

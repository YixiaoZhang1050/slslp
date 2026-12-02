# Research data

| Directory | Contents |
| --- | --- |
| `cases/` | D1–D4, A1, A2 and R1 Hops requests and available responses/metrics |
| `resolution/inputs/` | Five D2 target areas: 2.5, 5, 7.5, 10 and 15 m²; requests and candidate pools |
| `resolution/runs/` | Ten MIP runs per target area |
| `scaling/` | Ten runs per method (MIP, GA, SA) at 2, 4, 8, 16 and 32 strips |
| `scaling/pools/` | Discrete candidate pools for the five scaling settings |

Case requests use the Hops JSON schema. `values` contains named `InnerTree` branches; each item contains JSON-encoded `data`. Geometry can be decoded with `rhino3dm.CommonObject.Decode`. Lengths are in metres and areas in square metres. A2 contains its request and metrics with selected dwelling geometry; a separate Hops response was not retained. Its captured request also omits the endpoint and wire type tags, which `run_case.py` restores from the case mapping and live handler schema without changing the data values.

In pools, `strips` stores discretized cells and their geometry. `groups` stores candidates per strip. Candidate `ids` are local cell indices; `type`, `area` and `value` describe the unit. MIP `selected` values index the flattened candidate groups. The saved scaling `trace` contains workflow-time/objective pairs, and `metrics_by_run.csv` contains the derived 60-second checkpoint and 95%-threshold metrics.

Resolution workflow time is one shared preprocessing measurement plus the arithmetic mean model/solve time over ten runs. Scaling stage times are ten-run means. Scaling quality gaps and threshold times use medians; runs not reaching 95% by 60 seconds are right-censored, not zero-valued. Diagnostic charts use hollow markers for censored medians and leave their measured lines disconnected.

## Timing entries to reconcile with the manuscript

`Other` is computed from unrounded values: shared preprocessing minus generation for resolution; mean total minus mean generation and mean model/solve for scaling. Independent rounding gives these differences from the current manuscript. Other displayed stage and total times agree.

| Table | Setting | Manuscript Other (s) | Recomputed Other (s) |
| --- | --- | --- | --- |
| A.1 | 2.5 m² | 0.042 | 0.043 |
| A.1 | 7.5 m² | 0.019 | 0.020 |
| A.1 | 15 m² | 0.014 | 0.013 |
| A.2 | 2 strips | 0.021 | 0.020 |
| A.2 | 8 strips | 0.085 | 0.086 |
| A.2 | 32 strips | 0.369 | 0.368 |

The analysis script reports these differences without changing the archived records.

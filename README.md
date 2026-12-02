# Segmented Linear Spatial Layout

Code and research data for **From Corridor to Street: A Unified Optimization Framework for Segmented Linear Spatial Layouts in Adaptive Reuse and Urban Retail**, by Yixiao Zhang and Zhao Ma.

The framework discretizes linear or cyclic spatial strips, enumerates feasible contiguous units, and selects a layout using mixed-integer linear programming. Applications include interior partitioning, housing conversion and street retail.

## Contents

```text
src/         Python solver and four Hops endpoints
scripts/     Case execution, benchmark execution, result analysis and plotting
gh_files/    Rhino model and Grasshopper definition
data/        Seven case inputs and outputs; archived resolution/scaling experiments
```

New runs write to `outputs/`. Analysis and plotting write to `results/`. Both directories are excluded from version control.

## Installation

Use Python 3.10–3.12. The commands below assume a terminal in the repository root.

Windows PowerShell:

```powershell
py -3.10 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
```

macOS/Linux, for the Python scripts:

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

The dependency list pins the versions used by the solver. Rhino is needed for the interactive Grasshopper workflow; the command-line case and benchmark scripts use `rhino3dm` and do not need a running Rhino session.

### Gurobi license

MIP optimization requires a valid Gurobi license compatible with Gurobi 12.0.1 and the model size. Installing `gurobipy` does not provide an unrestricted license. The included size-limited license cannot solve every case or benchmark in this repository. See [Gurobi installation](https://support.gurobi.com/hc/en-us/articles/360044290292-How-do-I-install-Gurobi-for-Python) and [model-size limits and license setup](https://support.gurobi.com/hc/en-us/articles/360051597492-How-do-I-resolve-a-Model-too-large-for-size-limited-Gurobi-license-error).

Configure your own license through Gurobi's supported setup. If using a license file in a custom location, set `GRB_LICENSE_FILE` to its full path before starting Python. License files and credentials are not included.

Analyzing archived results, generating benchmark candidate pools, and running the GA/SA searches do not start Gurobi optimization. The solver environment still imports the `gurobipy` module.

## Connect Grasshopper through Hops

The interactive examples were developed with Rhino 8 on Windows.

1. In Rhino, run `PackageManager`, install **Hops**, and restart Rhino if prompted. See [McNeel's Hops guide](https://developer.rhino3d.com/guides/compute/hops-component/).
2. Activate the Python environment and start the service:

   ```sh
   python src/app.py
   ```

3. Keep that terminal running. Open `gh_files/Core_Applications.3dm` in Rhino, then open `gh_files/Core_Applications.gh` in Grasshopper. The model uses metres.
4. Right-click the intended Hops component, choose **Path…**, and set the matching URL below. Enable its Run/Enabled input when ready.

| Case | Application | Hops URL |
| --- | --- | --- |
| D1–D4 | Interior partitioning | `http://127.0.0.1:5000/strip_solver` |
| A1 | Single-floor housing conversion | `http://127.0.0.1:5000/adaptive_reuse_solver` |
| A2 | Housing conversion with duplexes | `http://127.0.0.1:5000/adaptive_reuse_multifloor` |
| R1 | Street retail | `http://127.0.0.1:5000/street_retail_solver` |

A connection error usually means the Python service is stopped or the component Path does not match. License errors appear in the Python terminal. Recomputing a Hops component can reuse its cache; disable **Cache In Memory** when a new solve is intended.

The editable Grasshopper examples may contain different slider settings from the recorded paper cases. Use the JSON case requests below to reproduce the manuscript's saved inputs.

## Run a paper case without the Rhino interface

```sh
python scripts/run_case.py D2
```

Replace `D2` with `D1`, `D3`, `D4`, `A1`, `A2`, or `R1`. This calls the same Hops handler locally using `data/cases/<case>/request.json`. It saves the response, selected geometry and metrics under a new timestamped directory in `outputs/cases/`.

Reference results include 43 beds for D2, 38 dwellings for A1, 100 dwellings including seven duplexes for A2, and 67 shops for R1. R1's recorded objective is 6322.577 with a 1.203% MIP gap. Time-limited cases may return another feasible solution; equal objectives can also have different optimal layouts.

## Rerun the D2 benchmarks

Check discretization and candidate generation first; this does not optimize:

```sh
python scripts/run_benchmarks.py --suite scaling --scales 1 2 4 8 16 --prepare-only
python scripts/run_benchmarks.py --suite resolution --prepare-only
```

The generated candidate domains are compared with the archived pools. A mismatch stops the run.

A small optimization run:

```sh
python scripts/run_benchmarks.py --suite scaling --scales 1 --methods MIP --seeds 2001 --budget 60
```

All scaling settings and methods, with the paper's ten seeds:

```sh
python scripts/run_benchmarks.py --suite scaling --scales 1 2 4 8 16 --methods MIP GA SA --seeds 2001 2002 2003 2004 2005 2006 2007 2008 2009 2010 --budget 60
```

This schedules 150 runs. The GA/SA searches alone take roughly 100 minutes at the specified budget. Each seed block is shuffled; a short unscored warm-up precedes the measured runs.

The five resolution settings, with the archived ten seeds:

```sh
python scripts/run_benchmarks.py --suite resolution --methods MIP --seeds 101 113 127 139 151 163 179 193 211 227 --budget 60
```

New outputs include settings, source hashes, candidate pools, objective traces and discrete feasibility checks. MIP workflow time includes shared preprocessing, candidate generation, and model construction/solving. GA/SA workflow time includes shared preprocessing and search; candidate generation used to check their discrete domain is excluded. Verification and file writing are excluded from reported timings.

## Recompute archived results

Only the Python standard library is needed for the summary:

```sh
python scripts/analyze_results.py
```

This reads the 50 resolution runs and 150 scaling runs in `data/`, recomputes paper quantities, and writes CSV/JSON summaries to `results/`. It retains time-limit censoring and reports manuscript discrepancies. See [data definitions](data/README.md).

To generate diagnostic charts from these records:

```sh
python -m pip install -r requirements-analysis.txt
python scripts/plot_benchmarks.py
```

## Reproduction scope

Archived data preserve the reported measurements. The release provides a reorganized solver and executable rerun scripts; it is not a byte-identical snapshot of every historical experiment script. The original scaling protocol, software and hardware information remain in `data/scaling/protocol.json`.

Compare candidate domains, constraint feasibility and objectives when rerunning. Exact timings and time-limited GA/SA outcomes can vary with hardware, operating system, package versions and execution order. The original benchmark ran on Windows with one Gurobi thread and a fixed logical CPU; the portable runner does not set CPU affinity.

## Citation and reuse

Author and citation metadata are provided in `CITATION.cff`. No public reuse license has been selected yet. Rhino, Gurobi and Python dependencies retain their respective licenses.

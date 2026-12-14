# Extended Local Sensitivity Analysis

Local sensitivity analysis repeated at many points of the parameter space, followed by the selection of
the parameters that can be identified from the data. The method follows Goshtasbi et al. (2020).

## Overview

A **local sensitivity** measures how much the simulated voltage changes when one parameter is slightly
modified (normalised finite differences). Because it depends on where the other parameters are, it is
evaluated at many candidate parameter sets drawn with a Sobol sequence, and for a library of operating
conditions drawn with a second Sobol sequence (64 cases by default).

**What it computes:**
- Sensitivities of the voltage to every parameter, for every candidate and operating condition.
- Their magnitude (how much a parameter matters) and their collinearity (whether two parameters have
  the same effect and cannot be told apart).
- A reduced set of parameters to calibrate.

The analysis is **practical**, not structural: its conclusions depend on the model, the parameter bounds
and the measurements, and do not by themselves establish the physical importance of a parameter.

## Workflow

`run_extended_local_sensitivity_analysis(cfg)` coordinates the following steps.

1. **Define the parameter space:** choose the parameters to analyse and fix integer-valued parameters.
2. **Generate and screen candidates:** draw Sobol parameter sets and reject those that do not reproduce the experimental polarization curves.
3. **Build the operating-condition set:** draw the Sobol library of operating cases in the operating-condition bounds.
4. **Prepare live figures:** create the convergence, voltage-sensitivity and collinearity figures for updates during the run.
5. **Compute local sensitivities:** evaluate every simulated candidate (the accepted ones, limited to `max_accepted_candidates`) across all operating cases, saving checkpoints as work units finish.
6. **Diagnose failures:** count the failed runs per parameter and sweep level, and flag the parameter bounds that make the simulations fail.
7. **Summarize and select parameters:** assess collinearity, apply the collinearity filter and both selection methods, and export the figures and summary tables.

### Cost of a run

The number of simulations is `simulated candidates × parameters × n_levels × operating cases`, each one a
full polarization curve. Three settings control it:

- `n_operating_cases` (default `64`): number of operating cases. They are generated with a scrambled
  Sobol sequence in the six-dimensional box of the operating-condition bounds (`T_des`, `Pa_des`, `Sa`,
  `Sc`, `Phi_a_des`, `Phi_c_des`), `Pc_des` being derived from the exact pressure gap. The downstream
  analysis only uses medians over the cases, which require a representative and balanced coverage of the
  operating domain.
- `max_accepted_candidates` (default `nothing`, i.e. all): every candidate is screened, but only the first
  accepted ones in design order are simulated. Acceptance does not depend on the position in the design,
  so they remain a representative subset.
- `n_levels`: number of equidistant levels per parameter. The first and last levels are the parameter
  bounds.

### Failure diagnostics

Some parameter combinations cannot be simulated: the DAE solver fails at `t = 0` (the cell cannot even be
initialised) or stops during the sweep (safety stop at high current density, timeout). These runs are
expected when parameters are swept over wide bounds, and they are recorded rather than hidden:

- The SUNDIALS C library prints its own `IDAHandleFailure` messages on `stderr`, outside Julia's logging.
  They are silenced by default (`mute_solver_messages = true`) by redirecting `SUNLOGGER_ERROR_FILENAME`
  during the run; the failures themselves are still detected and counted.
- `failure_diagnostics.csv` has one row per parameter, sorted by decreasing failure rate. It compares the
  failure rate (no usable point) at the lower bound, at the upper bound and over the interior levels, and
  gives the diagnosis: `lower_bound`, `upper_bound` or `both_bounds` when a bound fails at least 20 % of
  the time and at least 10 points more than the interior levels (narrowing that bound removes the
  failures), `all_levels` when the interior levels already fail at least 20 % of the time (the cause lies
  in the candidates or the operating cases, not in the bounds of this parameter), and `ok` otherwise. The
  failure rate (`failure_rate_L1`, ...) and the truncation rate (`truncation_rate_L1`, ...: runs stopped
  before the last current, typically a safety stop at high current density) of every level are also given,
  level 1 being the lower bound and the last level the upper bound. The raw counts per status remain
  available in the result archive (`level_run_counts`) and through `run_failure_table(result)`.

### Parameter selection

The parameters to identify are selected in two steps. A **collinearity filter** is applied first: when
the median collinearity of a pair of parameters exceeds `psi_th`, the less sensitive of the two is
removed. Two selection methods are then **both** carried out on the remaining parameters, so that their
results can be compared.

**Threshold selection** (`sensitivity_threshold`). A parameter is selected if its median sensitivity
magnitude reaches the threshold. Each parameter is judged on its own: two parameters with the same strong
effect are both kept, and redundancy among three or more parameters that no single pair reveals is not
detected. The number of selected parameters follows from the threshold.

**Orthogonal selection** (`lambda_threshold`). Parameters are ranked one by one by successive
orthogonalisation: the parameter with the strongest effect on the voltage comes first, then the one whose
effect is strongest *once what the first already explains is removed*, and so on. A parameter that mimics
an already ranked one therefore drops down the ranking, even if its own sensitivity is large. The ranking
is computed with a QR factorisation with column pivoting of the median sensitivity matrix (median over all
accepted candidates). For each prefix of the ranking, the smallest eigenvalue of `S_I S_Iᵀ` measures how
well the least identifiable combination of these parameters is determined by the data; the selected subset
is the longest prefix whose smallest eigenvalue stays above `lambda_threshold`. Since these eigenvalues grow
with the number of measurements, `lambda_threshold` has to be chosen accordingly.

!!! note
    Neither method is the subset selection of the second paper of Goshtasbi et al. (singular-value rank
    and D-optimality with a genetic search), which is not implemented. The threshold selection is the
    "sensitivity magnitude" ranking and the orthogonal selection the "orthogonal method" of the first paper
    of Goshtasbi et al., following the implementation of Affonso Nóbrega in *marapendi*.

## Running the Analysis

```bash
julia --project=. examples/run_extended_local_sensitivity_analysis.jl
```

The example script only sets the analysis parameters and displays the outcome:

```julia
using AlphaPEM.Parametrisation.ExtendedLocalSensitivityAnalysis

cfg = ExtendedLocalSensitivityConfig(
    n_candidates            = 2^9,
    n_levels                = 5,     # levels per parameter; the first and last are the parameter bounds
    n_operating_cases       = 2^6,   # Sobol operating cases (rounded up to a power of 2)
    max_accepted_candidates = 50,    # simulate at most the first 50 accepted candidates
    max_run_time_s          = 60.0,  # wall-clock limit of one simulation (s)
    sensitivity_threshold = 0.1,   # threshold selection: minimum median sensitivity
    collinearity_threshold = 0.707, # pairs highlighted in the collinearity figure
    psi_th                = 0.9,   # median collinearity above which a parameter is removed
    lambda_threshold      = 1.0,   # orthogonal selection: smallest Hessian eigenvalue required
)

outcome = run_extended_local_sensitivity_analysis(cfg)
outcome.analysis.threshold_selection.selected    # threshold selection
outcome.analysis.orthogonal_selection.selected   # orthogonal selection
```

## Long runs: checkpoint and result archive

The simulations are by far the most expensive part, so two files protect and reuse them. Both are written
in `output_dir`.

**Checkpoint** (`extended_local_sensitivity_checkpoint.jld2`). Written every `checkpoint_frequency`
finished work units. If the run is interrupted (or reaches the walltime of a cluster), launch it again with
`resume = true`: finished work and the screening are restored and only the missing simulations are run.
The checkpoint is deleted once the final archive has been written. It is ignored, with a warning, if the
configuration of the simulations changed.

**Result archive** (`extended_local_sensitivity_result.jld2`, if `save_result = true`). Contains every
computed quantity: sensitivity blocks, validity masks, screening records, candidates, operating cases,
configuration and timings. It lets the analysis be repeated without simulating again:

```julia
cfg = ExtendedLocalSensitivityConfig(psi_th = 0.8, sensitivity_threshold = 0.05,
                                     output_dir = "results/extended_local_sensitivity")
outcome = reanalyze_extended_local_sensitivity(cfg)
```

Only the analysis settings (`sensitivity_threshold`, `collinearity_threshold`, `psi_th`, `lambda_threshold`, `output_dir`) may
differ from the original run. In the example script, set `LOAD_SAVED_RESULT = true`.

## Outputs

| File | Content |
|---|---|
| `convergence.pdf`, `voltage_sensitivity.pdf`, `collinearity.pdf` | Figures, overwritten at every update. |
| `collinear_pairs.csv` | Collinear pairs whose two parameters are above `sensitivity_threshold`. |
| `sensitivity_summary.csv` | One row per parameter: median sensitivity, removal by the collinearity filter, selection by the threshold method, orthogonal rank, smallest eigenvalue of the subset up to this rank, and selection by the orthogonal method. |
| `failure_diagnostics.csv` | One row per parameter: diagnosis of its bounds, physical bounds, failure rate at the lower bound, interior levels and upper bound, and failure and truncation rates of every level. |
| `extended_local_sensitivity_summary.yaml` | Julia/AlphaPEM versions, seed, configuration hash, design sizes, simulation outcomes, thresholds, and the parameter selections (removed as collinear, threshold method, orthogonal method, and their comparison). |
| `extended_local_sensitivity_result.jld2` | Archive of the complete result. |
| `extended_local_sensitivity_checkpoint.jld2` | Resume state, present only while a run is unfinished. |

## Running on a cluster

```bash
qsub scripts/run_extended_local_sensitivity_analysis_cluster.sh
```

The job synchronises its results, including the checkpoint, back to the submission directory
periodically and on SIGTERM. After a walltime stop, set `RESUME = true` in the example script and
submit again.

## References

- A. Goshtasbi, J. Chen, J. R. Waldecker, S. Hirano, and T. Ersal, "Effective parameterization of pem
  fuel cell models—part i: Sensitivity analysis and parameter identifiability," *J. Electrochem. Soc.*,
  vol. 167, p. 044504, 2020. <https://doi.org/10.1149/1945-7111/ab7091>
- A. Goshtasbi et al., "Effective parameterization of pem fuel cell models—part ii: Robust parameter
  subset selection, robust optimal experimental design, and multi-step parameter identification
  algorithm," *J. Electrochem. Soc.*, vol. 167, p. 044505, 2020.
- P. H. Affonso Nóbrega, *marapendi* (PERSEE – Mines Paris – PSL University), MIT licence,
  <https://github.com/affonsop/marapendi>.
- P. H. Affonso Nóbrega, A. Jacob, and C. Beauger, "A new 0D physics-based model for proton-exchange
  membrane fuel cell performance simulation," *J. Electrochem. Soc.*, vol. 173, p. 114503, 2026.

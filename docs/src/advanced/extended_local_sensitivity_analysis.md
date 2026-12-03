# Extended Local Sensitivity Analysis

Local sensitivity analysis repeated at many points of the parameter space, followed by the selection of
the parameters that can be identified from the data. The method follows Goshtasbi et al. (2020).

## Overview

A **local sensitivity** measures how much the simulated voltage changes when one parameter is slightly
modified (normalised finite differences). Because it depends on where the other parameters are, it is
evaluated at many candidate parameter sets drawn with a Sobol sequence, and for a factorial library of
729 operating conditions.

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
3. **Build the operating-condition set:** create the factorial library of operating cases.
4. **Prepare live figures:** create the convergence, voltage-sensitivity and collinearity figures for updates during the run.
5. **Compute local sensitivities:** evaluate every accepted candidate across all operating cases, saving checkpoints as work units finish.
6. **Summarize and select parameters:** assess collinearity, apply the collinearity filter and both selection methods, and export the figures and summary tables.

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
    n_candidates          = 2^9,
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

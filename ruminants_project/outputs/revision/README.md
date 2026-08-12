# Revision outputs (iScience ISCIENCE-D-26-06517)

Analyses added during revision, plus the supplementary tables they feed.

## Tracked files

| file | contents |
|---|---|
| `dnds_inferred_topology_summary.csv` | Fitting summary for the inferred-topology omega trees (candidate / fitted / skipped loci, tip and edge counts). Written by `scripts/dnds_inferred_topology_trees.R`. |
| `table_s5_convergence_diagnostics.csv` | MCMC diagnostics for the 14 Bayesian phylogenetic regressions: residual-sigma prior, maximum R-hat and minimum bulk/tail ESS across all parameters, and divergent transitions. |
| `table_s6_coefficients.csv` | Posterior means, posterior SDs, 95% credible intervals and whole-model Bayes R-squared for every coefficient of all 14 models. Written by `scripts/bayes_fig_dom.R`. |
| `dnds_inferred_clock_analysis.RData` (~13 MB) | ClockstaRX decomposition of omega rates on per-locus maximum-likelihood topologies. Written by `scripts/clockstarx_inferred.R`. |
| `../../data/dnds_inferred_topology_trees.Rdata` (~13 MB) | The inferred-topology dN, dS and omega trees that feed the ClockstaRX rerun. Written by `scripts/dnds_inferred_topology_trees.R`. |

The omega PC4 model uses the `exponential(1)` residual-sigma prior; the
`student_t(3, 0, 10)` fit of that model failed our diagnostic criteria
(coefficient tail ESS = 202). All other prior assignments are as given in
`table_s5_convergence_diagnostics.csv`.

## Not tracked (archived on Zenodo — see top-level README)

Figures, gitignored but reproducible from the scripts:

- `dnds_inferred_ncore10_mdsf_b5.clockstarx.*.pdf` — ClockstaRX PCA, scree,
  cluster and significant-PC plots for that run.

## Reproducing

Run from the repository root, in order:

```sh
Rscript ruminants_project/scripts/dnds_inferred_topology_trees.R   # builds the trees
Rscript ruminants_project/scripts/clockstarx_inferred.R            # server; long runtime
Rscript ruminants_project/scripts/bayes_fig_dom.R                  # coefficient tables
```

See `scripts/run_script.sh` steps 18-19 for the full pipeline context.

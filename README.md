# Dipole forests

R code for the paper *Ensembles of Node-Splitting Support Vector Machine Survival Trees* by Drew Lazar, Aye Aye Maung and Munni Begum.

A dipole forest is an ensemble of survival trees whose nodes are split by a kernel support vector machine. The trees are those of Maung, Lazar and Zheng (METRON, 2025), and each node problem is solved with libsvm. The code also contains the random survival forest and the oblique Cox forest used for comparison, which share the bootstrap, the stopping rule and the prediction step with the dipole forests.

## Requirements

R 4.1 or later, with the packages `survival`, `WeightSVM`, `R6`, `data.tree`, `glmnet` and `TH.data`. The package `osqp` is needed only for the node-split timings in `experiments/`.

```r
install.packages(c("survival", "WeightSVM", "R6", "data.tree", "glmnet", "TH.data", "osqp"))
```

## Quick start

```bash
cd data && Rscript get_data.R          # writes GBSG-2 and MGUS from R packages
cd ../examples && Rscript gbsg2_example.R
```

The example fits a random dipole forest, a random survival forest and their average on one split of GBSG-2, with 50 trees each, in about three minutes on one core. `CORES=4 TREES=200 Rscript gbsg2_example.R` changes the number of cores and trees.

## Contents

| Folder | Contents |
|---|---|
| `R/` | the trees (`dipole_tree_svm.R`), the dipole forests (`dipole_forest.R`), the random survival and oblique Cox forests (`univariate_tree.R`), and prediction and scoring (`engine.R`) |
| `data/` | `get_data.R`, which writes the public data sets |
| `examples/` | the quick start |
| `simulations/` | Section 5 of the paper |
| `real_data/` | Section 7 of the paper |
| `experiments/` | the timings and other experiments in Section 3, Section 5 and the supporting information |

The `results/` folders hold the scores behind the tables of the paper, one row per method and replicate or split.

## Reproducing the paper

Run each script from its own folder. The scripts take a task number, skip tasks that are already finished, and use the number of cores in `SLURM_CPUS_PER_TASK` (default 1). The full study was run on a cluster. `QUICK=1 MT=2 MF=4` in front of a command gives a fast test run.

**Simulations** (200 tasks: 5 designs, 40 replicates)

```bash
cd simulations
Rscript make_cox.R                     # ridge and lasso Cox regression
Rscript run_sims.R 1                   # ... up to 200
Rscript run_sims.R collect
```

**Real data** (170 tasks: 1 to 50 are GBSG-2, 51 to 170 are METABRIC)

```bash
cd real_data
Rscript cox_gbsg2.R                    # ridge and lasso Cox regression, GBSG-2
Rscript run_real.R 1                   # ... up to 170
Rscript run_real.R collect
Rscript run_real_cox.R 1               # oblique Cox forest, same tasks
Rscript run_real_cox.R collect
```

For METABRIC, the Cox regressions are run once for each gene set and endpoint, for example

```bash
Rscript run_cox_pen.R ../data/all_dataset_fixed.rds os cox_metabric_g177_os 20
Rscript run_cox_pen.R ../data/signature_dataset.rds dss cox_metabric_g55_dss 20
```

**Other experiments**

| Script | Paper |
|---|---|
| `exp_a_nodesplit.R` | time of a node split and of a tree (Section 3) |
| `exp_b_tolerance.R` | solver tolerance (Section S4) |
| `exp_c_start_warm.R`, `exp_c_summary.R` | start selection and warm starting (Sections S1 and S2) |
| `exp_d_designs.R`, then `exp_d_more_trees.R` | average of two forests against a random survival forest of 400 trees (Section 5) |

## Data

GBSG-2 is taken from the R package `TH.data` and MGUS from `survival`.

The METABRIC patient data are not included. The clinical and expression data are available from [cBioPortal](https://www.cbioportal.org/study/summary?id=brca_metabric). `build_signature_data.R` adds the 55 genes and matches patients by their identifiers. It starts from a combined clinical and expression file prepared by the authors, which is available on request.

## Citation

Lazar, D., Maung, A. A. and Begum, M. Ensembles of node-splitting support vector machine survival trees. Submitted.

Maung, A. A., Lazar, D. and Zheng, Q. (2025). Node splitting SVMs for survival trees based on an L2-regularized dipole splitting criteria. *METRON*, 83, 285–312. https://doi.org/10.1007/s40300-025-00298-7

## License

MIT, see `LICENSE`.

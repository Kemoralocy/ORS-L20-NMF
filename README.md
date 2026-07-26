# Optimal Rank Selection for Nonnegative Matrix Factorization

Official MATLAB code for the paper **“Optimal Rank Selection for
Nonnegative Matrix Factorization via \(\ell_{2,0}\)-Norm Regularization.”**

The proposed model is

\[
\min_{U\ge 0,\;V\ge 0}
\frac{1}{2}\lVert X-UV^\top\rVert_F^2
+\frac{\mu}{2}\left(\lVert U\rVert_F^2+\lVert V\rVert_F^2\right)
+\lambda\left(\lVert U\rVert_{2,0}+\lVert V\rVert_{2,0}\right).
\]

Starting from an overestimated factorization dimension, the
\(\ell_{2,0}\) penalty removes paired columns and estimates the effective
rank. This repository implements:

- PALM, used only as an optimization baseline;
- iPALM;
- scale-balanced iPALM (S-iPALM);
- the Proximal Active-Set Method (PASM);
- Singular Value Hard Thresholding (SVHT), an external rank-selection
  baseline that does not solve the proposed model;
- cross-validation (CV), another external baseline.

## Requirements

- MATLAB R2025b
- Approximately 4 GB of free memory for the largest NMF runs
- Substantially more memory for dense SVHT on PBMC3K or Web of Science

The implementation uses functions distributed with MATLAB R2025b and does
not require third-party MATLAB code. The experiments reported in the paper
were run on an Intel Core i9-14900HX CPU with 32 GB of RAM. Timing values
will vary across machines, while seeded rank estimates should be
reproducible under the documented MATLAB version.

## Quick start

From the repository root:

```matlab
setup_paths;
run_tests;
```

Run a short end-to-end version of every experiment:

```matlab
results = run_all_experiments("quick");
```

The quick preset is a smoke test with reduced iterations and path points;
its rank estimates are not expected to match the paper.

Run one full paper experiment:

```matlab
result = run_experiment("figure1");
result = run_experiment("synthetic");  % Slow because it includes CV
result = run_experiment("real");
```

`run_experiment` accepts `figure1`, `figure2`, `figure3`, `figure4`,
`synthetic`, and `real`. The default preset is `paper`; pass `"quick"` as
the second argument for a functional check.

Generated files are written below `results/generated/`. They are ignored
by Git so rerunning an experiment does not dirty the repository.
The figure paths in `main.tex` point to these generated directories, so
run Figures 1–4 before compiling the manuscript from a clean clone.

## Paper-to-code map

| Paper result | MATLAB entry point | Main output |
|---|---|---|
| Figure 1: algorithmic efficiency | `run_experiment("figure1")` | `results/generated/figure1_efficiency/` |
| Figure 2: lambda path and iterations | `run_experiment("figure2")` | `results/generated/figure2_lambda_path/` |
| Figure 3: lambda path vs. discrete rank paths | `run_experiment("figure3")` | `results/generated/figure3_lambda_vs_rank/` |
| Figure 4: scale balancing | `run_experiment("figure4")` | `results/generated/figure4_scale_balancing/` |
| Table 1: synthetic data | `run_experiment("synthetic")` | `results/generated/table1_synthetic/` |
| Table 2: real-world data | `run_experiment("real")` | `results/generated/table2_real/` |

Figures 2–4 are diagnostic experiments and intentionally use the
hand-picked uniform lambda grids from the original experiments:

| Figure | Synthetic lambda grid | Swimmer lambda grid |
|---|---:|---:|
| Figure 2 | `linspace(0, 6000, 20)` | `linspace(1e4, 1.2e5, 20)` |
| Figure 3 | `linspace(0, 6000, 20)` | `linspace(1e4, 1.2e5, 20)` |
| Figure 4 | `linspace(0, 6000, 20)` | `linspace(1e4, 2.5e5, 20)` |

The synthetic and real-world tables use the adaptive lambda rule described
in the paper, with at most 30 path points.

## Repository structure

```text
.
├── data/
│   └── real/                    Canonical benchmark MAT-files
├── experiments/                 One runner per paper figure or table
│   └── private/                 Shared experiment-only helpers
├── results/
│   ├── generated/               Recreated outputs (Git-ignored)
│   └── reference/               Published synthetic CSV results
├── src/
│   └── +orsnmf/                 Reusable MATLAB package
│       └── private/             Internal solver implementations
├── tests/                       Deterministic regression tests
├── main.tex                     Paper source
├── run_experiment.m             Single-experiment dispatcher
├── run_all_experiments.m        Full or quick suite
└── setup_paths.m                MATLAB path setup
```

All core code uses the paper convention \(X\approx UV^\top\), with latent
components stored in the columns of both `U` and `V`.

## Reproducibility and random seeds

Synthetic data and method initializations use seed 33. Figures 2–4 use
seed 33 for data and seed 30 for NMF initialization.

The real-data initialization settings are centralized in
`experiments/real_dataset_config.m`:

| Dataset | S-iPALM seed | PASM seed |
|---|---:|---:|
| PBMC3K | 4 | 16 |
| Swimmer | default stream | continuation of the same default stream |
| AT&T Faces | 20 | 12 |
| Web of Science | 11 | 6 |

The empty Swimmer seed entries are deliberate. The original Swimmer script
used a fresh MATLAB session's default stream, ran S-iPALM first, and then
ran PASM from the continued stream. The refactored runner reproduces that
exact order. The test suite guards every real-data seed value.

Seeded initialization functions restore the caller's random-number state,
so running one seeded dataset cannot silently alter the next one.

## Programmatic API

```matlab
setup_paths;

X = rand(100, 80);
options.algorithm = "sipalm";
options.mu = 1e-8;
options.maxIterations = 1000;
options.tolerance = 1e-4;
options.initializationSeed = 30;

[U, V, info] = orsnmf.solve(X, 20, 100, options);
fprintf("Selected active rank: %d\n", info.rank);
```

For automatic rank estimation, use `orsnmf.adaptive_lambda_path` followed
by `orsnmf.select_rank`. The experiment runners provide complete examples.

## Reference results

The six synthetic CSV files used for the paper table are retained under
`results/reference/table1_synthetic/`. Raw files preserve full precision;
the `Formatted` files contain the compact values consumed by LaTeX.

CV on the largest 5000-row matrices is skipped, matching the paper. The
full synthetic command can take several hours because the remaining cases
perform five-fold CV over ranks 1 through 30.

## License

This project is released under the [MIT License](LICENSE).

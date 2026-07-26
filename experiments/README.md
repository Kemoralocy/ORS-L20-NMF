# Experiment runners

Each public function in this folder reproduces one paper result and uses
the shared implementation in `src/+orsnmf`.

- `run_figure1_efficiency.m`
- `run_figure2_lambda_path.m`
- `run_figure3_lambda_vs_rank.m`
- `run_figure4_scale_balancing.m`
- `run_table1_synthetic.m`
- `run_table2_real.m`

Call these functions through the root-level `run_experiment` dispatcher,
or call them directly after running `setup_paths`.

Every runner accepts a preset (`"paper"` or `"quick"`) and an optional
configuration structure:

```matlab
setup_paths;
config.figureVisible = "on";
result = run_figure1_efficiency("paper", config);
```

Unknown configuration fields raise an error to catch misspelled settings.
The quick preset checks execution and file generation only; it is not a
reduced scientific benchmark and need not reproduce the published ranks.
Console output, plot text, warnings, and code comments are all in English.

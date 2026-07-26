function results = run_all_experiments(preset)
%RUN_ALL_EXPERIMENTS Reproduce all four figures and both result tables.
%   The "paper" preset can take several hours because Table 1 includes
%   five-fold cross-validation. Use "quick" for a short functional run.

    narginchk(0, 1);
    if nargin < 1 || isempty(preset)
        preset = 'paper';
    end

    setup_paths();
    fprintf('Running all experiments with the "%s" preset.\n', preset);
    results.figure1 = run_figure1_efficiency(preset);
    results.figure2 = run_figure2_lambda_path(preset);
    results.figure3 = run_figure3_lambda_vs_rank(preset);
    results.figure4 = run_figure4_scale_balancing(preset);
    results.synthetic = run_table1_synthetic(preset);
    results.real = run_table2_real(preset);
    fprintf('All requested experiments completed.\n');
end

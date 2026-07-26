function result = run_experiment(experiment_name, preset)
%RUN_EXPERIMENT Run one paper experiment from the repository root.
%   RESULT = RUN_EXPERIMENT(NAME) uses the full paper configuration.
%   RESULT = RUN_EXPERIMENT(NAME,"quick") uses a small functional check.
%
%   Valid names are "figure1", "figure2", "figure3", "figure4",
%   "synthetic", and "real".

    narginchk(1, 2);
    if nargin < 2 || isempty(preset)
        preset = 'paper';
    end
    setup_paths();

    name = lower(char(string(experiment_name)));
    switch name
        case {'figure1', 'fig1', 'efficiency'}
            result = run_figure1_efficiency(preset);
        case {'figure2', 'fig2', 'lambda-path'}
            result = run_figure2_lambda_path(preset);
        case {'figure3', 'fig3', 'lambda-vs-rank'}
            result = run_figure3_lambda_vs_rank(preset);
        case {'figure4', 'fig4', 'scale-balancing'}
            result = run_figure4_scale_balancing(preset);
        case {'synthetic', 'table1'}
            result = run_table1_synthetic(preset);
        case {'real', 'table2'}
            result = run_table2_real(preset);
        otherwise
            error('run_experiment:UnknownExperiment', ...
                'Unknown experiment "%s".', experiment_name);
    end
end

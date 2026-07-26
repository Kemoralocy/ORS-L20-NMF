function results = run_figure4_scale_balancing(preset, user_config)
%RUN_FIGURE4_SCALE_BALANCING Compare iPALM with scale-balanced S-iPALM.

    narginchk(0, 2);
    if nargin < 1 || isempty(preset)
        preset = 'paper';
    end
    if nargin < 2
        user_config = struct();
    end
    root = repository_root();
    addpath(fullfile(root, 'src'));

    config = diagnostic_base_config();
    config.maxIterations = 4000;
    config.syntheticLambdas = linspace(0, 6000, config.numLambda);
    config.swimmerLambdas = linspace(1e4, 2.5e5, config.numLambda);
    if strcmpi(preset, 'quick')
        config.maxIterations = 60;
        config.numLambda = 5;
        config.syntheticRows = 40;
        config.syntheticColumns = 30;
        config.syntheticTrueRank = 4;
        config.syntheticRankMax = 7;
        config.swimmerRankMax = 20;
        config.syntheticLambdas = linspace(0, 200, config.numLambda);
        config.swimmerLambdas = linspace(1e4, 1.2e5, config.numLambda);
    elseif ~strcmpi(preset, 'paper')
        error('run_figure4_scale_balancing:UnknownPreset', ...
            'Preset must be "paper" or "quick".');
    end
    config = apply_config(config, user_config);

    diagnostic_data = generate_diagnostic_data(config);
    X_swimmer = load_data_matrix( ...
        fullfile(root, 'data', 'real', 'swimmer.mat'));
    common_options.mu = config.mu;
    common_options.maxIterations = config.maxIterations;
    common_options.tolerance = config.tolerance;
    common_options.stopWindow = 10;
    path_options.initializationSeed = config.initializationSeed;
    path_options.storeLeftFactors = true;
    path_options.verbose = config.verbose;

    common_options.algorithm = 'ipalm';
    path_options.label = 'Synthetic iPALM path';
    synthetic_ipalm = orsnmf.fixed_lambda_path( ...
        diagnostic_data.X, config.syntheticRankMax, ...
        config.syntheticLambdas, common_options, path_options);
    path_options.label = 'Swimmer iPALM path';
    path_options.storeLeftFactors = false;
    swimmer_ipalm = orsnmf.fixed_lambda_path( ...
        X_swimmer, config.swimmerRankMax, config.swimmerLambdas, ...
        common_options, path_options);

    common_options.algorithm = 'sipalm';
    path_options.label = 'Synthetic S-iPALM path';
    path_options.storeLeftFactors = true;
    synthetic_sipalm = orsnmf.fixed_lambda_path( ...
        diagnostic_data.X, config.syntheticRankMax, ...
        config.syntheticLambdas, common_options, path_options);
    path_options.label = 'Swimmer S-iPALM path';
    path_options.storeLeftFactors = false;
    swimmer_sipalm = orsnmf.fixed_lambda_path( ...
        X_swimmer, config.swimmerRankMax, config.swimmerLambdas, ...
        common_options, path_options);

    results.synthetic.ipalm = synthetic_ipalm;
    results.synthetic.sipalm = synthetic_sipalm;
    results.synthetic.ipalmErrors = factor_errors( ...
        diagnostic_data.UTrue, synthetic_ipalm.UHistory);
    results.synthetic.sipalmErrors = factor_errors( ...
        diagnostic_data.UTrue, synthetic_sipalm.UHistory);
    results.swimmer.ipalm = swimmer_ipalm;
    results.swimmer.sipalm = swimmer_sipalm;
    results.swimmer.ipalmErrors = sqrt( ...
        2 * swimmer_ipalm.reconstructionLosses);
    results.swimmer.sipalmErrors = sqrt( ...
        2 * swimmer_sipalm.reconstructionLosses);
    results.config = config;

    output_directory = experiment_output_directory( ...
        'figure4_scale_balancing');
    output_base = fullfile(output_directory, ...
        'Lambda_Path_Comparison_Scale_vs_NoScale');
    figure_handle = plot_scale_comparison(results, config.figureVisible);
    export_figure_bundle(figure_handle, output_base);
    save([output_base, '_results.mat'], 'results');
    close(figure_handle);
    if config.verbose
        fprintf('Figure 4 outputs saved under %s.\n', output_directory);
    end
end

function errors = factor_errors(U_true, U_history)
%FACTOR_ERRORS Evaluate recovery error at every lambda point.

    errors = zeros(numel(U_history), 1);
    for index = 1:numel(U_history)
        errors(index) = orsnmf.recovery_error( ...
            U_true, U_history{index});
    end
end

function figure_handle = plot_scale_comparison(results, visibility)
%PLOT_SCALE_COMPARISON Create the two-panel scale-balancing figure.

    error_color = [0.8500, 0.3250, 0.0980];
    rank_color = [0.0000, 0.4470, 0.7410];
    figure_handle = figure('Color', 'w', 'Visible', visibility, ...
        'Position', [80, 100, 1100, 410]);
    layout = tiledlayout(figure_handle, 1, 2, ...
        'TileSpacing', 'compact', 'Padding', 'compact');

    axis_handle = nexttile(layout, 1);
    add_scale_panel(axis_handle, ...
        results.synthetic.ipalm.lambdas, ...
        results.synthetic.ipalmErrors, ...
        results.synthetic.sipalmErrors, ...
        results.synthetic.ipalm.ranks, ...
        results.synthetic.sipalm.ranks, ...
        results.config.syntheticTrueRank, 'Synthetic data', ...
        'Recovery error', error_color, rank_color);

    axis_handle = nexttile(layout, 2);
    add_scale_panel(axis_handle, ...
        results.swimmer.ipalm.lambdas, ...
        results.swimmer.ipalmErrors, ...
        results.swimmer.sipalmErrors, ...
        results.swimmer.ipalm.ranks, ...
        results.swimmer.sipalm.ranks, 16, 'Swimmer data', ...
        'Reconstruction error', error_color, rank_color);
end

function add_scale_panel(axis_handle, lambdas, errors_ipalm, ...
        errors_sipalm, ranks_ipalm, ranks_sipalm, reference_rank, ...
        title_text, error_label, error_color, rank_color)
%ADD_SCALE_PANEL Add one dual-axis comparison panel.

    yyaxis(axis_handle, 'left');
    hold(axis_handle, 'on');
    error_sipalm_line = plot(axis_handle, lambdas, errors_sipalm, ...
        '-', 'Color', error_color, 'LineWidth', 2.2);
    error_ipalm_line = plot(axis_handle, lambdas, errors_ipalm, ...
        '--', 'Color', error_color, 'LineWidth', 2.2);
    ylabel(axis_handle, error_label);

    yyaxis(axis_handle, 'right');
    rank_sipalm_line = stairs(axis_handle, lambdas, ranks_sipalm, ...
        '-', 'Color', rank_color, 'LineWidth', 2.2);
    rank_ipalm_line = stairs(axis_handle, lambdas, ranks_ipalm, ...
        '--', 'Color', rank_color, 'LineWidth', 2.2);
    reference_line = yline(axis_handle, reference_rank, ':k', ...
        'LineWidth', 1.6);
    hold(axis_handle, 'off');
    ylabel(axis_handle, 'Active rank');
    xlabel(axis_handle, '\lambda');
    title(axis_handle, title_text);
    grid(axis_handle, 'on');
    box(axis_handle, 'on');
    legend(axis_handle, ...
        [error_sipalm_line, error_ipalm_line, ...
         rank_sipalm_line, rank_ipalm_line, reference_line], ...
        {'Error (S-iPALM)', 'Error (iPALM)', ...
         'Rank (S-iPALM)', 'Rank (iPALM)', 'Reference rank'}, ...
        'Location', 'best');
end

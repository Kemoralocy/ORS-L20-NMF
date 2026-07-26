function results = run_figure2_lambda_path(preset, user_config)
%RUN_FIGURE2_LAMBDA_PATH Reproduce fixed-grid lambda paths and iterations.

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
    config.maxIterations = 2000;
    config.syntheticLambdas = linspace(0, 6000, config.numLambda);
    config.swimmerLambdas = linspace(1e4, 1.2e5, config.numLambda);
    if strcmpi(preset, 'quick')
        config.maxIterations = 60;
        config.numLambda = 5;
        config.syntheticRows = 40;
        config.syntheticColumns = 30;
        config.syntheticTrueRank = 4;
        config.syntheticRankMax = 7;
        config.swimmerRankMax = 20;
        config.syntheticLambdas = linspace(0, 200, config.numLambda);
        config.swimmerLambdas = linspace(1e4, 8e4, config.numLambda);
    elseif ~strcmpi(preset, 'paper')
        error('run_figure2_lambda_path:UnknownPreset', ...
            'Preset must be "paper" or "quick".');
    end
    config = apply_config(config, user_config);

    diagnostic_data = generate_diagnostic_data(config);
    swimmer_file = fullfile(root, 'data', 'real', 'swimmer.mat');
    X_swimmer = load_data_matrix(swimmer_file);

    solver_options.algorithm = 'pasm';
    solver_options.mu = config.mu;
    solver_options.maxIterations = config.maxIterations;
    solver_options.tolerance = config.tolerance;
    solver_options.stopWindow = 10;
    solver_options.zeroFloor = 1e-16;

    path_options.initializationSeed = config.initializationSeed;
    path_options.storeLeftFactors = true;
    path_options.verbose = config.verbose;
    path_options.label = 'Synthetic PASM path';
    if config.verbose
        fprintf('\nFigure 2: synthetic lambda path.\n');
    end
    synthetic_path = orsnmf.fixed_lambda_path( ...
        diagnostic_data.X, config.syntheticRankMax, ...
        config.syntheticLambdas, solver_options, path_options);
    synthetic_errors = factor_errors( ...
        diagnostic_data.UTrue, synthetic_path.UHistory);

    path_options.storeLeftFactors = false;
    path_options.label = 'Swimmer PASM path';
    if config.verbose
        fprintf('\nFigure 2: Swimmer lambda path.\n');
    end
    swimmer_path = orsnmf.fixed_lambda_path( ...
        X_swimmer, config.swimmerRankMax, ...
        config.swimmerLambdas, solver_options, path_options);
    swimmer_errors = sqrt(2 * swimmer_path.reconstructionLosses);

    results.synthetic.path = synthetic_path;
    results.synthetic.recoveryErrors = synthetic_errors;
    results.swimmer.path = swimmer_path;
    results.swimmer.reconstructionErrors = swimmer_errors;
    results.config = config;

    output_directory = experiment_output_directory('figure2_lambda_path');
    output_base = fullfile(output_directory, 'Lambda_Path_with_Iters');
    figure_handle = plot_lambda_paths(results, config.figureVisible);
    export_figure_bundle(figure_handle, output_base);
    save([output_base, '_results.mat'], 'results');
    close(figure_handle);
    if config.verbose
        fprintf('Figure 2 outputs saved under %s.\n', output_directory);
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

function figure_handle = plot_lambda_paths(results, visibility)
%PLOT_LAMBDA_PATHS Create the two-by-two Figure 2 layout.

    color_error = [0.8500, 0.3250, 0.0980];
    color_rank = [0.0000, 0.4470, 0.7410];
    color_iterations = [0.9290, 0.6940, 0.1250];
    figure_handle = figure('Color', 'w', 'Visible', visibility, ...
        'Position', [80, 80, 1100, 760]);
    layout = tiledlayout(figure_handle, 2, 2, ...
        'TileSpacing', 'compact', 'Padding', 'compact');

    synthetic = results.synthetic;
    axis_handle = nexttile(layout, 1);
    add_error_rank_panel(axis_handle, synthetic.path.lambdas, ...
        synthetic.recoveryErrors, synthetic.path.ranks, ...
        results.config.syntheticTrueRank, ...
        'Synthetic data', 'Recovery error', color_error, color_rank);

    swimmer = results.swimmer;
    axis_handle = nexttile(layout, 2);
    add_error_rank_panel(axis_handle, swimmer.path.lambdas, ...
        swimmer.reconstructionErrors, swimmer.path.ranks, 16, ...
        'Swimmer data', 'Reconstruction error', color_error, color_rank);

    axis_handle = nexttile(layout, 3);
    bar(axis_handle, synthetic.path.lambdas, synthetic.path.iterations, ...
        'FaceColor', color_iterations, 'EdgeColor', 'none');
    xlabel(axis_handle, '\lambda');
    ylabel(axis_handle, 'Iterations');
    grid(axis_handle, 'on');
    box(axis_handle, 'on');

    axis_handle = nexttile(layout, 4);
    bar(axis_handle, swimmer.path.lambdas, swimmer.path.iterations, ...
        'FaceColor', color_iterations, 'EdgeColor', 'none');
    xlabel(axis_handle, '\lambda');
    ylabel(axis_handle, 'Iterations');
    grid(axis_handle, 'on');
    box(axis_handle, 'on');
end

function add_error_rank_panel(axis_handle, lambdas, errors, ranks, ...
        reference_rank, title_text, error_label, color_error, color_rank)
%ADD_ERROR_RANK_PANEL Add a dual-axis diagnostic panel.

    yyaxis(axis_handle, 'left');
    error_line = plot(axis_handle, lambdas, errors, ...
        'Color', color_error, 'LineWidth', 2.2);
    ylabel(axis_handle, error_label);
    yyaxis(axis_handle, 'right');
    hold(axis_handle, 'on');
    rank_line = stairs(axis_handle, lambdas, ranks, ...
        'Color', color_rank, 'LineWidth', 2.2);
    reference_line = yline(axis_handle, reference_rank, '--k', ...
        'LineWidth', 1.4);
    hold(axis_handle, 'off');
    ylabel(axis_handle, 'Active rank');
    title(axis_handle, title_text);
    grid(axis_handle, 'on');
    box(axis_handle, 'on');
    legend(axis_handle, [error_line, rank_line, reference_line], ...
        {error_label, 'Estimated rank', 'Reference rank'}, ...
        'Location', 'best');
end

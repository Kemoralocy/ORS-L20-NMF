function results = run_figure1_efficiency(preset, user_config)
%RUN_FIGURE1_EFFICIENCY Reproduce the four-algorithm efficiency comparison.

    narginchk(0, 2);
    if nargin < 1 || isempty(preset)
        preset = 'paper';
    end
    if nargin < 2
        user_config = struct();
    end
    root = repository_root();
    addpath(fullfile(root, 'src'));

    config.dataSeed = 33;
    config.trueRank = 10;
    config.rankMax = 30;
    config.mu = 1e-8;
    config.maxIterations = 500;
    config.tolerance = 1e-6;
    config.stopWindow = 10;
    config.noise = 0.1;
    config.figureVisible = 'off';
    config.verbose = true;
    config.cases = struct( ...
        'rows', {100, 1000}, ...
        'columns', {80, 800}, ...
        'lambda', {1e3, 1e5});
    if strcmpi(preset, 'quick')
        config.maxIterations = 40;
        config.cases = struct('rows', 40, 'columns', 30, 'lambda', 50);
    elseif ~strcmpi(preset, 'paper')
        error('run_figure1_efficiency:UnknownPreset', ...
            'Preset must be "paper" or "quick".');
    end
    config = apply_config(config, user_config);

    output_directory = experiment_output_directory('figure1_efficiency');
    algorithms = {'palm', 'ipalm', 'sipalm', 'pasm'};
    display_names = {'PALM', 'iPALM', 'S-iPALM', 'PASM'};
    results.cases = cell(numel(config.cases), 1);

    for case_index = 1:numel(config.cases)
        current = config.cases(case_index);
        previous_rng = rng;
        rng(config.dataSeed, 'twister');
        U_true = max(randn(current.rows, config.trueRank), 0);
        H_true = max(rand(config.trueRank, current.columns), 0);
        X = max(U_true * H_true + ...
            config.noise * randn(current.rows, current.columns), 0);
        [initial_U, initial_V] = orsnmf.initialize_factors( ...
            X, config.rankMax, [], 'raw');
        rng(previous_rng);

        if config.verbose
            fprintf(['\nFigure 1: %d-by-%d matrix, rank max %d, ' ...
                     'lambda %.6g.\n'], ...
                current.rows, current.columns, ...
                config.rankMax, current.lambda);
        end

        case_result.problem = current;
        for algorithm_index = 1:numel(algorithms)
            algorithm = algorithms{algorithm_index};
            if config.verbose
                fprintf('  Running %s...\n', display_names{algorithm_index});
            end
            options.algorithm = algorithm;
            options.mu = config.mu;
            options.maxIterations = config.maxIterations;
            options.tolerance = config.tolerance;
            options.stopWindow = config.stopWindow;
            options.initialU = initial_U;
            options.initialV = initial_V;
            options.trackProjectedGradient = true;
            options.zeroFloor = double(strcmp(algorithm, 'pasm')) * 1e-16;
            [~, ~, info] = orsnmf.solve( ...
                X, config.rankMax, current.lambda, options);
            case_result.(algorithm) = info;
            if config.verbose
                fprintf(['    rank %d | objective %.6e | ' ...
                         'iterations %d | time %.4f s\n'], ...
                    info.rank, info.objective, ...
                    info.iterations, info.elapsedTime);
            end
        end

        base_name = sprintf('Optimization_Metrics_m%d_n%d', ...
            current.rows, current.columns);
        figure_handle = plot_efficiency_case( ...
            case_result, algorithms, display_names, ...
            config.figureVisible);
        output_base = fullfile(output_directory, base_name);
        export_figure_bundle(figure_handle, output_base);
        save([output_base, '_results.mat'], 'case_result', 'config');
        close(figure_handle);
        results.cases{case_index} = case_result;
    end
    results.config = config;
end

function figure_handle = plot_efficiency_case( ...
        result, algorithms, display_names, visibility)
%PLOT_EFFICIENCY_CASE Create objective, stationarity, and rank panels.

    colors = [0.8500, 0.3250, 0.0980; ...
              0.0000, 0.4470, 0.7410; ...
              0.9290, 0.6940, 0.1250; ...
              0.4660, 0.6740, 0.1880];
    styles = {'-', '-', '--', '-'};
    figure_handle = figure('Color', 'w', 'Visible', visibility, ...
        'Position', [80, 60, 1200, 920]);
    layout = tiledlayout(figure_handle, 3, 2, ...
        'TileSpacing', 'compact', 'Padding', 'compact');

    metrics = {'objective', 'projectedGradient', 'rank'};
    labels = {'Objective value', 'Projected gradient norm', 'Active rank'};
    log_scale = [true, true, false];
    for row = 1:3
        for column = 1:2
            axis_handle = nexttile(layout, 2 * (row - 1) + column);
            hold(axis_handle, 'on');
            for index = 1:numel(algorithms)
                history = result.(algorithms{index}).history;
                if column == 1
                    x_values = (0:numel(history.(metrics{row})) - 1)';
                else
                    x_values = history.time;
                end
                y_values = history.(metrics{row});
                if log_scale(row)
                    y_values = max(y_values, realmin);
                    semilogy(axis_handle, x_values, y_values, ...
                        'Color', colors(index, :), ...
                        'LineStyle', styles{index}, 'LineWidth', 1.8);
                else
                    stairs(axis_handle, x_values, y_values, ...
                        'Color', colors(index, :), ...
                        'LineStyle', styles{index}, 'LineWidth', 1.8);
                end
            end
            hold(axis_handle, 'off');
            grid(axis_handle, 'on');
            box(axis_handle, 'on');
            ylabel(axis_handle, labels{row});
            if column == 1
                xlabel(axis_handle, 'Iteration');
            else
                xlabel(axis_handle, 'CPU time (s)');
            end
            if row == 1
                if column == 1
                    title(axis_handle, 'Iteration profile');
                else
                    title(axis_handle, 'Time profile');
                end
                legend(axis_handle, display_names, ...
                    'Location', 'best', 'Interpreter', 'none');
            end
        end
    end

    problem = result.problem;
    title(layout, sprintf( ...
        '%d-by-%d synthetic matrix, r = %d, lambda = %.3g', ...
        problem.rows, problem.columns, ...
        result.palm.history.rank(1), problem.lambda));
end

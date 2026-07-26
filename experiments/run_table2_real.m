function results = run_table2_real(preset, user_config)
%RUN_TABLE2_REAL Reproduce rank estimates on the four benchmark datasets.
%   The published "iPALM" real-data column uses scale-balanced S-iPALM.
%   Dataset-specific seeds are defined only in REAL_DATASET_CONFIG and are
%   not altered by this runner.

    narginchk(0, 2);
    if nargin < 1 || isempty(preset)
        preset = 'paper';
    end
    if nargin < 2
        user_config = struct();
    end
    root = repository_root();
    addpath(fullfile(root, 'src'));

    config.datasets = real_dataset_config();
    config.mu = 1e-8;
    config.maxIterations = 3000;
    config.tolerance = 1e-4;
    config.stopWindow = 10;
    config.numLambda = 30;
    config.lambdaNudge = 1e-8;
    config.rankRatioThreshold = 2;
    config.runSVHT = true;
    config.verbose = true;
    if strcmpi(preset, 'quick')
        config.datasets = config.datasets(2);
        config.maxIterations = 80;
        config.numLambda = 6;
        config.runSVHT = true;
    elseif ~strcmpi(preset, 'paper')
        error('run_table2_real:UnknownPreset', ...
            'Preset must be "paper" or "quick".');
    end
    config = apply_config(config, user_config);

    solver_config.mu = config.mu;
    solver_config.maxIterations = config.maxIterations;
    solver_config.tolerance = config.tolerance;
    solver_config.stopWindow = config.stopWindow;
    solver_config.numLambda = config.numLambda;
    solver_config.lambdaNudge = config.lambdaNudge;
    solver_config.zeroFloor = 0;
    solver_config.verbose = false;
    selector_config.ratioThreshold = config.rankRatioThreshold;
    selector_config.ignoreFirstRatio = true;
    selector_config.fallback = 'maximum-ratio';

    % This explicit reset reproduces the fresh MATLAB session assumed by
    % the original Swimmer script, whose two seeds were left unspecified.
    rng('default');

    count = numel(config.datasets);
    dataset_names = strings(count, 1);
    dimensions = strings(count, 1);
    numeric_results = NaN(count, 7);
    details = cell(count, 1);

    for index = 1:count
        dataset = config.datasets(index);
        file_name = fullfile(root, 'data', 'real', dataset.fileName);
        X = load_data_matrix(file_name);
        if config.verbose
            fprintf('\nReal dataset %d/%d: %s (%d-by-%d).\n', ...
                index, count, dataset.name, size(X, 1), size(X, 2));
        end

        ipalm = evaluate_adaptive_rank( ...
            X, dataset.rankMax, 'sipalm', dataset.ipalmSeed, ...
            solver_config, selector_config);
        pasm = evaluate_adaptive_rank( ...
            X, dataset.rankMax, 'pasm', dataset.pasmSeed, ...
            solver_config, selector_config);
        if config.runSVHT
            [svht_rank, svht_time] = orsnmf.svht_rank(X);
        else
            svht_rank = NaN;
            svht_time = NaN;
        end

        dataset_names(index) = string(dataset.name);
        dimensions(index) = sprintf('%d x %d', size(X, 2), size(X, 1));
        numeric_results(index, :) = [ ...
            dataset.referenceRank, ...
            ipalm.rank, ipalm.elapsedTime, ...
            pasm.rank, pasm.elapsedTime, ...
            svht_rank, svht_time];
        details{index}.ipalm = ipalm;
        details{index}.pasm = pasm;
        if config.verbose
            fprintf(['  Completed: iPALM rank %d (%.3f s), ' ...
                     'PASM rank %d (%.3f s), SVHT rank %s.\n'], ...
                ipalm.rank, ipalm.elapsedTime, pasm.rank, ...
                pasm.elapsedTime, display_rank(svht_rank));
        end
    end

    results.table = table(dataset_names, dimensions, ...
        numeric_results(:, 1), numeric_results(:, 2), ...
        numeric_results(:, 3), numeric_results(:, 4), ...
        numeric_results(:, 5), numeric_results(:, 6), ...
        numeric_results(:, 7), ...
        'VariableNames', {'Dataset', 'Dimension', 'ReferenceRank', ...
        'iPALM_Rank', 'iPALM_Time', 'PASM_Rank', 'PASM_Time', ...
        'SVHT_Rank', 'SVHT_Time'});
    results.details = details;
    results.config = config;

    output_directory = experiment_output_directory('table2_real');
    writetable(results.table, fullfile( ...
        output_directory, 'real_world_results.csv'));
    save(fullfile(output_directory, 'real_world_results.mat'), 'results');
    if config.verbose
        fprintf('Real-world result tables saved under %s.\n', ...
            output_directory);
    end
end

function text = display_rank(rank_value)
%DISPLAY_RANK Format a rank or a skipped value for progress output.

    if isnan(rank_value)
        text = 'skipped';
    else
        text = sprintf('%d', rank_value);
    end
end

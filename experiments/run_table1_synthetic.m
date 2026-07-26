function results = run_table1_synthetic(preset, user_config)
%RUN_TABLE1_SYNTHETIC Reproduce the synthetic rank-selection comparison.
%   The paper preset runs iPALM, PASM, SVHT, and five-fold CV on all 24
%   configurations. CV is intentionally skipped for 5000-row matrices, as
%   in the paper. The quick preset runs one small configuration.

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
    config.ipalmSeed = 33;
    config.pasmSeed = 33;
    config.rowSizes = [1000, 3000, 5000];
    config.columnSizes = {[400, 800], [1000, 2000], [3000, 4000]};
    config.noiseLevels = [0.1, 0.3];
    config.trueRanks = [10, 20];
    config.rankMax = 50;
    config.mu = 1e-8;
    config.maxIterations = 2000;
    config.tolerance = 1e-4;
    config.stopWindow = 10;
    config.numLambda = 30;
    config.lambdaNudge = 1e-8;
    config.rankRatioThreshold = 5;
    config.cvRankCandidates = 1:30;
    config.cvMaxRows = 3000;
    config.cvFolds = 5;
    config.cvMaxIterations = 500;
    config.verbose = true;
    if strcmpi(preset, 'quick')
        config.rowSizes = 60;
        config.columnSizes = {40};
        config.noiseLevels = 0.1;
        config.trueRanks = 4;
        config.rankMax = 8;
        config.maxIterations = 80;
        config.numLambda = 6;
        config.cvRankCandidates = 1:6;
        config.cvMaxRows = Inf;
        config.cvFolds = 2;
        config.cvMaxIterations = 30;
    elseif ~strcmpi(preset, 'paper')
        error('run_table1_synthetic:UnknownPreset', ...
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
    selector_config.ignoreFirstRatio = false;
    selector_config.fallback = 'minimum-loss';

    total_cases = sum(cellfun(@numel, config.columnSizes)) * ...
        numel(config.noiseLevels) * numel(config.trueRanks);
    rows = NaN(total_cases, 16);
    case_index = 0;

    for size_index = 1:numel(config.rowSizes)
        num_rows = config.rowSizes(size_index);
        columns_for_size = config.columnSizes{size_index};
        for num_columns = columns_for_size
            for noise = config.noiseLevels
                for true_rank = config.trueRanks
                    case_index = case_index + 1;
                    rng(config.dataSeed, 'twister');
                    U_true = max(randn(num_rows, true_rank), 0);
                    H_true = max(randn(true_rank, num_columns), 0);
                    X = max(0, U_true * H_true + ...
                        noise * randn(num_rows, num_columns));

                    if config.verbose
                        fprintf(['\nSynthetic case %d/%d: %d-by-%d, ' ...
                                 'noise %.1f, true rank %d.\n'], ...
                            case_index, total_cases, num_rows, ...
                            num_columns, noise, true_rank);
                    end

                    ipalm = evaluate_adaptive_rank( ...
                        X, config.rankMax, 'ipalm', config.ipalmSeed, ...
                        solver_config, selector_config, U_true);
                    pasm = evaluate_adaptive_rank( ...
                        X, config.rankMax, 'pasm', config.pasmSeed, ...
                        solver_config, selector_config, U_true);
                    [svht_rank, svht_time] = orsnmf.svht_rank(X);

                    if num_rows <= config.cvMaxRows
                        cv_options.numFolds = config.cvFolds;
                        cv_options.maxIterations = config.cvMaxIterations;
                        cv_options.stopWindow = config.stopWindow;
                        cv_options.tolerance = config.tolerance;
                        cv_options.randomSeed = 0;
                        cv = orsnmf.cross_validate_rank( ...
                            X, config.cvRankCandidates, cv_options);
                        cv_rank = cv.rank;
                        cv_error = orsnmf.recovery_error(U_true, cv.U);
                        cv_time = cv.elapsedTime;
                    else
                        cv_rank = NaN;
                        cv_error = NaN;
                        cv_time = NaN;
                    end

                    rows(case_index, :) = [ ...
                        num_rows, num_columns, noise, true_rank, ...
                        ipalm.rank, ipalm.recoveryError, ipalm.elapsedTime, ...
                        pasm.rank, pasm.recoveryError, pasm.elapsedTime, ...
                        svht_rank, NaN, svht_time, ...
                        cv_rank, cv_error, cv_time];
                    if config.verbose
                        fprintf(['  Completed: iPALM rank %d, PASM rank %d, ' ...
                                 'SVHT rank %d, CV rank %s.\n'], ...
                            ipalm.rank, pasm.rank, svht_rank, ...
                            display_rank(cv_rank));
                    end
                end
            end
        end
    end

    variable_names = {'m', 'n', 'sigma', 'r_star', ...
        'iPALM_best_rank', 'iPALM_RE', 'iPALM_time', ...
        'PASM_best_rank', 'PASM_RE', 'PASM_time', ...
        'SVHT_best_rank', 'SVHT_RE', 'SVHT_time', ...
        'CV_best_rank', 'CV_RE', 'CV_time'};
    results.table = array2table(rows, 'VariableNames', variable_names);
    results.config = config;

    output_directory = experiment_output_directory('table1_synthetic');
    write_synthetic_tables(results.table, output_directory);
    save(fullfile(output_directory, 'synthetic_results.mat'), 'results');
    if config.verbose
        fprintf('Synthetic result tables saved under %s.\n', output_directory);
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

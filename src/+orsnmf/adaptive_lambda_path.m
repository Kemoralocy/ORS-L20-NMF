function path = adaptive_lambda_path( ...
        X, rank_max, solver_options, path_options)
%ADAPTIVE_LAMBDA_PATH Follow the paper's warm-started adaptive lambda path.
%   PATH = ORSNMF.ADAPTIVE_LAMBDA_PATH(X,RANK_MAX,SOLVER_OPTIONS,
%   PATH_OPTIONS) starts immediately above the smallest initial U-block
%   breakpoint. After each solve, the next lambda moves toward the
%   breakpoint that would leave one active component.

    narginchk(2, 4);
    if nargin < 3
        solver_options = struct();
    end
    if nargin < 4
        path_options = struct();
    end

    defaults.numLambda = 30;
    defaults.lambdaNudge = 1e-8;
    defaults.initializationSeed = [];
    defaults.initializationMode = 'scaled-balanced';
    defaults.initialU = [];
    defaults.initialV = [];
    defaults.storeLeftFactors = false;
    defaults.storeRightFactors = false;
    defaults.verbose = false;
    defaults.label = 'adaptive path';
    path_options = apply_defaults(path_options, defaults);
    validate_path_options(X, rank_max, path_options);

    if isempty(path_options.initialU)
        [U, V] = orsnmf.initialize_factors( ...
            X, rank_max, path_options.initializationSeed, ...
            path_options.initializationMode);
    else
        U = cast(full(path_options.initialU), class(X));
        V = cast(full(path_options.initialV), class(X));
    end

    if ~isfield(solver_options, 'mu') || isempty(solver_options.mu)
        mu = 1e-8;
    else
        mu = solver_options.mu;
    end
    initial_thresholds = orsnmf.estimate_lambda_thresholds( ...
        X, U, V, mu, path_options.lambdaNudge);
    if ~isfinite(initial_thresholds.firstDrop)
        error('orsnmf:adaptive_lambda_path:NoInitialBreakpoint', ...
            'No first-drop lambda can be computed from the initialization.');
    end

    count = path_options.numLambda;
    path.lambdas = NaN(count, 1);
    path.lambdaMaxHistory = NaN(count, 1);
    path.ranks = NaN(count, 1);
    path.reconstructionLosses = NaN(count, 1);
    path.objectives = NaN(count, 1);
    path.iterations = NaN(count, 1);
    path.times = NaN(count, 1);
    if path_options.storeLeftFactors
        path.UHistory = cell(count, 1);
    else
        path.UHistory = {};
    end
    if path_options.storeRightFactors
        path.VHistory = cell(count, 1);
    else
        path.VHistory = {};
    end

    path.lambdas(1) = initial_thresholds.firstDrop;
    final_point = 0;
    if path_options.verbose
        fprintf('\n%s: initial lambda = %.12g\n', ...
            path_options.label, path.lambdas(1));
    end

    for index = 1:count
        current_options = solver_options;
        current_options.initialU = U;
        current_options.initialV = V;
        [U, V, solve_info] = orsnmf.solve( ...
            X, rank_max, path.lambdas(index), current_options);

        final_point = index;
        path.ranks(index) = solve_info.rank;
        path.reconstructionLosses(index) = ...
            solve_info.reconstructionLoss;
        path.objectives(index) = solve_info.objective;
        path.iterations(index) = solve_info.iterations;
        path.times(index) = solve_info.elapsedTime;
        if path_options.storeLeftFactors
            path.UHistory{index} = U;
        end
        if path_options.storeRightFactors
            path.VHistory{index} = V;
        end

        solved_thresholds = orsnmf.estimate_lambda_thresholds( ...
            X, U, V, mu, path_options.lambdaNudge);
        path.lambdaMaxHistory(index) = ...
            solved_thresholds.oneComponent;

        if path_options.verbose
            fprintf(['%s: point %2d/%2d | lambda %.12g | rank %2d | ' ...
                     'loss %.6e | time %.4f s | iterations %d\n'], ...
                path_options.label, index, count, path.lambdas(index), ...
                solve_info.rank, solve_info.reconstructionLoss, ...
                solve_info.elapsedTime, solve_info.iterations);
        end

        if index == count || solve_info.rank <= 1
            break;
        end

        target = path.lambdaMaxHistory(index);
        if ~isfinite(target) || target <= path.lambdas(index)
            warning('orsnmf:adaptive_lambda_path:NoIncreasingTarget', ...
                ['The updated lambda target (%.12g) is not above the ' ...
                 'current value (%.12g). The path stops at point %d.'], ...
                target, path.lambdas(index), index);
            break;
        end

        remaining_intervals = count - index;
        next_lambda = path.lambdas(index) + ...
            (target - path.lambdas(index)) / remaining_intervals;
        if ~isfinite(next_lambda) || next_lambda <= path.lambdas(index)
            warning('orsnmf:adaptive_lambda_path:NumericalStagnation', ...
                'Lambda cannot increase at point %d due to rounding.', index);
            break;
        end
        path.lambdas(index + 1) = next_lambda;
    end

    fields_to_trim = {'lambdas', 'lambdaMaxHistory', 'ranks', ...
        'reconstructionLosses', 'objectives', 'iterations', 'times'};
    for field_index = 1:numel(fields_to_trim)
        name = fields_to_trim{field_index};
        path.(name) = path.(name)(1:final_point);
    end
    if path_options.storeLeftFactors
        path.UHistory = path.UHistory(1:final_point);
    end
    if path_options.storeRightFactors
        path.VHistory = path.VHistory(1:final_point);
    end
    path.finalU = U;
    path.finalV = V;
    path.initialThresholds = initial_thresholds;
    path.solverOptions = solver_options;
    path.pathOptions = path_options;
end

function validate_path_options(X, rank_max, options)
%VALIDATE_PATH_OPTIONS Validate adaptive path settings.

    validateattributes(X, {'single', 'double'}, ...
        {'2d', 'real', 'finite', 'nonnegative', 'nonempty'}, ...
        mfilename, 'X');
    validateattributes(rank_max, {'numeric'}, ...
        {'scalar', 'integer', 'positive'}, mfilename, 'rank_max');
    validateattributes(options.numLambda, {'numeric'}, ...
        {'scalar', 'integer', 'positive'}, ...
        mfilename, 'path_options.numLambda');
    validateattributes(options.lambdaNudge, {'numeric'}, ...
        {'scalar', 'real', 'finite', 'positive'}, ...
        mfilename, 'path_options.lambdaNudge');

    has_U = ~isempty(options.initialU);
    has_V = ~isempty(options.initialV);
    if xor(has_U, has_V)
        error('orsnmf:adaptive_lambda_path:IncompleteInitialization', ...
            'initialU and initialV must be supplied together.');
    end
    if has_U && (~isequal(size(options.initialU), ...
            [size(X, 1), rank_max]) || ...
            ~isequal(size(options.initialV), [size(X, 2), rank_max]))
        error('orsnmf:adaptive_lambda_path:InitializationSize', ...
            'The supplied factors have incompatible dimensions.');
    end
end

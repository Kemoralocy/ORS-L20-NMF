function path = fixed_lambda_path( ...
        X, rank_max, lambdas, solver_options, path_options)
%FIXED_LAMBDA_PATH Solve a hand-picked lambda grid with warm starts.
%   This function is used only by the diagnostic experiments. The paper's
%   synthetic and real-data tables use ADAPTIVE_LAMBDA_PATH instead.

    narginchk(3, 5);
    if nargin < 4
        solver_options = struct();
    end
    if nargin < 5
        path_options = struct();
    end

    defaults.initializationSeed = [];
    defaults.initializationMode = 'scaled-balanced';
    defaults.initialU = [];
    defaults.initialV = [];
    defaults.storeLeftFactors = false;
    defaults.storeRightFactors = false;
    defaults.verbose = false;
    defaults.label = 'fixed lambda path';
    path_options = apply_defaults(path_options, defaults);

    validateattributes(lambdas, {'numeric'}, ...
        {'vector', 'real', 'finite', 'nonnegative', 'nonempty'}, ...
        mfilename, 'lambdas');
    lambdas = lambdas(:);
    if any(diff(lambdas) < 0)
        error('orsnmf:fixed_lambda_path:NonmonotoneGrid', ...
            'lambdas must be nondecreasing.');
    end

    if isempty(path_options.initialU)
        [U, V] = orsnmf.initialize_factors( ...
            X, rank_max, path_options.initializationSeed, ...
            path_options.initializationMode);
    else
        U = cast(full(path_options.initialU), class(X));
        V = cast(full(path_options.initialV), class(X));
    end

    count = numel(lambdas);
    path.lambdas = lambdas;
    path.ranks = zeros(count, 1);
    path.reconstructionLosses = zeros(count, 1);
    path.objectives = zeros(count, 1);
    path.iterations = zeros(count, 1);
    path.times = zeros(count, 1);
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

    for index = 1:count
        current_options = solver_options;
        current_options.initialU = U;
        current_options.initialV = V;
        [U, V, solve_info] = orsnmf.solve( ...
            X, rank_max, lambdas(index), current_options);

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

        if path_options.verbose
            fprintf(['%s: point %2d/%2d | lambda %.12g | rank %2d | ' ...
                     'loss %.6e | time %.4f s | iterations %d\n'], ...
                path_options.label, index, count, lambdas(index), ...
                solve_info.rank, solve_info.reconstructionLoss, ...
                solve_info.elapsedTime, solve_info.iterations);
        end
    end

    path.finalU = U;
    path.finalV = V;
    path.solverOptions = solver_options;
    path.pathOptions = path_options;
end

function path = fixed_rank_path( ...
        X, rank_sequence, solver_options, path_options)
%FIXED_RANK_PATH Follow a monotone discrete-rank path with warm starts.
%   Decreasing paths discard randomly selected components. Increasing
%   paths append randomly initialized components and scale them to the
%   current factors, matching the diagnostic experiment in the paper.

    narginchk(2, 4);
    if nargin < 3
        solver_options = struct();
    end
    if nargin < 4
        path_options = struct();
    end
    defaults.initializationSeed = [];
    defaults.verbose = false;
    defaults.label = 'fixed rank path';
    path_options = apply_defaults(path_options, defaults);

    validateattributes(rank_sequence, {'numeric'}, ...
        {'vector', 'real', 'finite', 'integer', 'positive', 'nonempty'}, ...
        mfilename, 'rank_sequence');
    rank_sequence = rank_sequence(:);
    differences = diff(rank_sequence);
    if ~(all(differences > 0) || all(differences < 0))
        error('orsnmf:fixed_rank_path:NonmonotoneRanks', ...
            'rank_sequence must be strictly monotone.');
    end

    restore_rng = []; %#ok<NASGU>
    if ~isempty(path_options.initializationSeed)
        previous_rng = rng;
        restore_rng = onCleanup(@() rng(previous_rng));
        rng(path_options.initializationSeed, 'twister');
    end

    [U, V] = orsnmf.initialize_factors( ...
        X, rank_sequence(1), [], 'scaled-balanced');
    count = numel(rank_sequence);
    path.ranks = rank_sequence;
    path.iterations = zeros(count, 1);
    path.times = zeros(count, 1);
    path.reconstructionLosses = zeros(count, 1);

    for index = 1:count
        target_rank = rank_sequence(index);
        current_rank = size(U, 2);
        if target_rank < current_rank
            retained = randperm(current_rank, target_rank);
            U = U(:, retained);
            V = V(:, retained);
        elseif target_rank > current_rank
            extra = target_rank - current_rank;
            if isa(X, 'single')
                U_extra = rand(size(X, 1), extra, 'single');
                H_extra = rand(extra, size(X, 2), 'single');
            else
                U_extra = rand(size(X, 1), extra);
                H_extra = rand(extra, size(X, 2));
            end
            V_extra = H_extra';
            U_extra = U_extra * ...
                (mean(U, 'all') / (mean(U_extra, 'all') + eps));
            V_extra = V_extra * ...
                (mean(V, 'all') / (mean(V_extra, 'all') + eps));
            U = [U, U_extra]; %#ok<AGROW>
            V = [V, V_extra]; %#ok<AGROW>
        end

        current_options = solver_options;
        current_options.initialU = U;
        current_options.initialV = V;
        [U, V, solve_info] = orsnmf.solve( ...
            X, target_rank, 0, current_options);
        path.iterations(index) = solve_info.iterations;
        path.times(index) = solve_info.elapsedTime;
        path.reconstructionLosses(index) = ...
            solve_info.reconstructionLoss;

        if path_options.verbose
            fprintf(['%s: rank %2d | loss %.6e | time %.4f s | ' ...
                     'iterations %d\n'], ...
                path_options.label, target_rank, ...
                solve_info.reconstructionLoss, ...
                solve_info.elapsedTime, solve_info.iterations);
        end
    end

    path.finalU = U;
    path.finalV = V;
    path.solverOptions = solver_options;
    path.pathOptions = path_options;
    clear restore_rng;
end

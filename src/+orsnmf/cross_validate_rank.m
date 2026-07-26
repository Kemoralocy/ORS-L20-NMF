function result = cross_validate_rank(X, rank_candidates, options)
%CROSS_VALIDATE_RANK Select an NMF rank by entry-wise cross-validation.
%   This HALS/EM baseline is independent of the L2,0 model. The default
%   settings reproduce the five-fold synthetic-data experiment.

    narginchk(2, 3);
    if nargin < 3
        options = struct();
    end
    defaults.numFolds = 5;
    defaults.maxIterations = 500;
    defaults.stopWindow = 10;
    defaults.tolerance = 1e-4;
    defaults.randomSeed = 0;
    options = apply_defaults(options, defaults);

    validateattributes(X, {'single', 'double'}, ...
        {'2d', 'real', 'finite', 'nonnegative', 'nonempty'}, ...
        mfilename, 'X');
    validateattributes(rank_candidates, {'numeric'}, ...
        {'vector', 'integer', 'positive', 'nonempty'}, ...
        mfilename, 'rank_candidates');
    validateattributes(options.numFolds, {'numeric'}, ...
        {'scalar', 'integer', '>=', 2}, ...
        mfilename, 'options.numFolds');

    previous_rng = rng;
    restore_rng = onCleanup(@() rng(previous_rng));
    rng(options.randomSeed, 'twister');
    timer = tic;

    [num_rows, num_columns] = size(X);
    num_elements = num_rows * num_columns;
    random_indices = randperm(num_elements);
    fold_size = floor(num_elements / options.numFolds);
    rank_candidates = rank_candidates(:);
    validation_errors = zeros(numel(rank_candidates), 1);

    for rank_index = 1:numel(rank_candidates)
        current_rank = rank_candidates(rank_index);
        fold_errors = zeros(options.numFolds, 1);
        for fold = 1:options.numFolds
            first_index = (fold - 1) * fold_size + 1;
            if fold == options.numFolds
                last_index = num_elements;
            else
                last_index = fold * fold_size;
            end
            held_out = random_indices(first_index:last_index);
            observed = true(num_rows, num_columns);
            observed(held_out) = false;
            training = X;
            training(~observed) = 0;

            U = rand(num_rows, current_rank);
            H = rand(current_rank, num_columns);
            [U, H] = fit_hals_with_imputation( ...
                training, observed, U, H, options);
            approximation = U * H;
            fold_errors(fold) = mean( ...
                (X(held_out) - approximation(held_out)).^2);
        end
        validation_errors(rank_index) = mean(fold_errors);
    end

    [~, best_index] = min(validation_errors);
    best_rank = rank_candidates(best_index);
    U = rand(num_rows, best_rank);
    H = rand(best_rank, num_columns);
    observed = true(num_rows, num_columns);
    [U, H] = fit_hals_with_imputation(X, observed, U, H, options);

    result.rank = best_rank;
    result.U = U;
    result.V = H';
    result.validationErrors = validation_errors;
    result.rankCandidates = rank_candidates;
    result.elapsedTime = toc(timer);
    result.options = options;
    clear restore_rng;
end

function [U, H] = fit_hals_with_imputation( ...
        training, observed, U, H, options)
%FIT_HALS_WITH_IMPUTATION Fit one NMF model by EM-style HALS updates.

    objective_history = NaN(options.maxIterations, 1);
    HHt = H * H';
    for iteration = 1:options.maxIterations
        completed = training;
        if any(~observed, 'all')
            approximation = U * H;
            completed(~observed) = approximation(~observed);
        end

        UtX = U' * completed;
        UtU = U' * U;
        objective_history(iteration) = max(0, ...
            norm(completed, 'fro')^2 - ...
            2 * sum(UtX .* H, 'all') + ...
            sum(UtU .* HHt, 'all'));

        if iteration > options.stopWindow
            old_value = objective_history(iteration - options.stopWindow);
            if abs(old_value - objective_history(iteration)) <= ...
                    options.tolerance * max(1, objective_history(iteration))
                break;
            end
        end

        for component = 1:size(H, 1)
            H(component, :) = max(0, H(component, :) + ...
                (UtX(component, :) - UtU(component, :) * H) / ...
                (UtU(component, component) + eps));
        end

        XV = completed * H';
        HHt = H * H';
        for component = 1:size(H, 1)
            U(:, component) = max(0, U(:, component) + ...
                (XV(:, component) - U * HHt(:, component)) / ...
                (HHt(component, component) + eps));
        end
    end
end

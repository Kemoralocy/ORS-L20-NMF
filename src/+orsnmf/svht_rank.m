function [rank_estimate, elapsed_time, details] = svht_rank(X)
%SVHT_RANK Estimate matrix rank by singular-value hard thresholding.
%   This is the unknown-noise-level rule of Gavish and Donoho used as a
%   baseline in the paper. SVHT is not derived from the L2,0 NMF model.

    narginchk(1, 1);
    validateattributes(X, {'single', 'double'}, ...
        {'2d', 'real', 'finite', 'nonempty'}, mfilename, 'X');

    timer = tic;
    dense_X = full(X);
    [num_rows, num_columns] = size(dense_X);
    aspect_ratio = min(num_rows, num_columns) / ...
        max(num_rows, num_columns);
    coefficient = unknown_noise_coefficient(aspect_ratio);
    singular_values = svd(dense_X);
    threshold = coefficient * median(singular_values);
    rank_estimate = nnz(singular_values >= threshold);
    elapsed_time = toc(timer);

    details.aspectRatio = aspect_ratio;
    details.coefficient = coefficient;
    details.threshold = threshold;
end

function coefficient = unknown_noise_coefficient(beta)
%UNKNOWN_NOISE_COEFFICIENT Compute the optimal SVHT coefficient.

    fraction = (8 * beta) / ...
        (beta + 1 + sqrt(beta^2 + 14 * beta + 1));
    known_noise_threshold = sqrt(2 * (beta + 1) + fraction);
    coefficient = known_noise_threshold / ...
        sqrt(marchenko_pastur_median(beta));
end

function median_value = marchenko_pastur_median(beta)
%MARCHENKO_PASTUR_MEDIAN Locate the distribution median by refinement.

    lower_bound = (1 - sqrt(beta))^2;
    upper_bound = (1 + sqrt(beta))^2;
    changed = true;
    while changed && (upper_bound - lower_bound > 0.001)
        changed = false;
        grid = linspace(lower_bound, upper_bound, 5);
        cumulative = zeros(size(grid));
        for index = 1:numel(grid)
            cumulative(index) = 1 - upper_tail_probability(grid(index), beta);
        end
        if any(cumulative < 0.5)
            lower_bound = max(grid(cumulative < 0.5));
            changed = true;
        end
        if any(cumulative > 0.5)
            upper_bound = min(grid(cumulative > 0.5));
            changed = true;
        end
    end
    median_value = 0.5 * (lower_bound + upper_bound);
end

function probability = upper_tail_probability(lower_limit, beta)
%UPPER_TAIL_PROBABILITY Integrate the Marchenko-Pastur density.

    upper_edge = (1 + sqrt(beta))^2;
    lower_edge = (1 - sqrt(beta))^2;
    density = @(x) sqrt(max(0, (upper_edge - x) .* ...
        (x - lower_edge))) ./ ...
        (2 * pi * beta .* max(x, realmin));
    probability = integral(density, lower_limit, upper_edge, ...
        'RelTol', 1e-8, 'AbsTol', 1e-10);
end

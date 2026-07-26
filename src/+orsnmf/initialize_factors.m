function [U, V] = initialize_factors(X, rank_max, random_seed, mode)
%INITIALIZE_FACTORS Generate deterministic nonnegative NMF factors.
%   MODE is "scaled-balanced" (the path-experiment initialization) or
%   "raw" (independent uniform factors used by the efficiency benchmark).
%   A numeric RANDOM_SEED affects only this function and does not modify
%   the caller's random-number stream. An empty seed deliberately consumes
%   the caller's current stream.

    narginchk(2, 4);
    if nargin < 3
        random_seed = [];
    end
    if nargin < 4 || isempty(mode)
        mode = 'scaled-balanced';
    end

    validateattributes(X, {'single', 'double'}, ...
        {'2d', 'real', 'finite', 'nonnegative', 'nonempty'}, ...
        mfilename, 'X');
    validateattributes(rank_max, {'numeric'}, ...
        {'scalar', 'integer', 'positive'}, mfilename, 'rank_max');
    restore_rng = []; %#ok<NASGU>
    if ~isempty(random_seed)
        validateattributes(random_seed, {'numeric'}, ...
            {'scalar', 'integer', 'nonnegative'}, ...
            mfilename, 'random_seed');
        previous_rng = rng;
        restore_rng = onCleanup(@() rng(previous_rng));
        rng(random_seed, 'twister');
    end

    [num_rows, num_columns] = size(X);
    if isa(X, 'single')
        U = rand(num_rows, rank_max, 'single');
        H = rand(rank_max, num_columns, 'single');
    else
        U = rand(num_rows, rank_max);
        H = rand(rank_max, num_columns);
    end
    V = H';

    initialization_mode = lower(char(string(mode)));
    if strcmp(initialization_mode, 'raw')
        return;
    end
    if ~strcmp(initialization_mode, 'scaled-balanced')
        error('orsnmf:initialize_factors:UnknownMode', ...
            'Unknown initialization mode "%s".', mode);
    end

    XV = X * V;
    VV = V' * V;
    denominator = sum(VV .* (U' * U), 'all');
    numerator = sum(XV .* U, 'all');
    if ~isfinite(denominator) || denominator <= 0 || ...
            ~isfinite(numerator) || numerator <= 0
        error('orsnmf:initialize_factors:ScalingFailed', ...
            'The random factors cannot be scaled to the data matrix.');
    end
    U = U * (numerator / denominator);

    norm_U = vecnorm(U, 2, 1);
    norm_V = vecnorm(V, 2, 1);
    if any(norm_U == 0) || any(norm_V == 0)
        error('orsnmf:initialize_factors:ZeroComponent', ...
            'The random initialization contains a zero component.');
    end
    scale_U = sqrt(norm_V ./ norm_U);
    U = U .* scale_U;
    V = V ./ scale_U;
    clear restore_rng;
end

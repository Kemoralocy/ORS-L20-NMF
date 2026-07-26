function thresholds = estimate_lambda_thresholds( ...
        X, U, V, mu, relative_nudge)
%ESTIMATE_LAMBDA_THRESHOLDS Estimate U-block hard-threshold breakpoints.
%   The adaptive path uses the U breakpoints because every implemented
%   solver updates U first. If Z is the projected-gradient candidate and
%   gamma is its Lipschitz constant, component j is retained when
%
%       lambda < 0.5 * gamma * ||Z(:,j)||_2^2.

    narginchk(4, 5);
    if nargin < 5 || isempty(relative_nudge)
        relative_nudge = 1e-8;
    end

    validateattributes(X, {'single', 'double'}, ...
        {'2d', 'real', 'finite', 'nonnegative', 'nonempty'}, ...
        mfilename, 'X');
    validateattributes(U, {'single', 'double'}, ...
        {'2d', 'real', 'finite', 'nonnegative'}, mfilename, 'U');
    validateattributes(V, {'single', 'double'}, ...
        {'2d', 'real', 'finite', 'nonnegative'}, mfilename, 'V');
    validateattributes(mu, {'numeric'}, ...
        {'scalar', 'real', 'finite', 'nonnegative'}, mfilename, 'mu');
    validateattributes(relative_nudge, {'numeric'}, ...
        {'scalar', 'real', 'finite', 'positive'}, ...
        mfilename, 'relative_nudge');
    if size(U, 1) ~= size(X, 1) || size(V, 1) ~= size(X, 2) || ...
            size(U, 2) ~= size(V, 2)
        error('orsnmf:estimate_lambda_thresholds:DimensionMismatch', ...
            'X, U, and V have incompatible dimensions.');
    end

    H = V';
    HHt = H * H';
    gamma_U = norm(HHt, 2) + mu;
    if gamma_U <= 0
        error('orsnmf:estimate_lambda_thresholds:ZeroLipschitzU', ...
            'The U-block Lipschitz constant is zero.');
    end
    candidate_U = max(0, ...
        U - (U * HHt - X * H' + mu * U) / gamma_U);
    critical_U = 0.5 * gamma_U * sum(candidate_U.^2, 1);

    UtU = U' * U;
    gamma_V = norm(UtU, 2) + mu;
    if gamma_V <= 0
        error('orsnmf:estimate_lambda_thresholds:ZeroLipschitzV', ...
            'The V-block Lipschitz constant is zero.');
    end
    candidate_H = max(0, ...
        H - (UtU * H - U' * X + mu * H) / gamma_V);
    critical_V = 0.5 * gamma_V * sum(candidate_H.^2, 2)';

    active = (vecnorm(U, 2, 1) > 0) & ...
        (vecnorm(V, 2, 1) > 0);
    active_values = critical_U(active);

    thresholds.gammaU = gamma_U;
    thresholds.gammaV = gamma_V;
    thresholds.criticalU = critical_U;
    thresholds.criticalV = critical_V;
    thresholds.active = active;
    thresholds.activeRank = nnz(active);
    thresholds.firstDrop = NaN;
    thresholds.oneComponent = NaN;
    thresholds.canIsolateOne = false;

    if isempty(active_values)
        return;
    end

    ascending = sort(active_values, 'ascend');
    if numel(ascending) > 1
        upper_boundary = ascending(2);
    else
        upper_boundary = Inf;
    end
    thresholds.firstDrop = move_above( ...
        ascending(1), upper_boundary, relative_nudge, false);

    if numel(active_values) > 1
        descending = sort(active_values, 'descend');
        largest = descending(1);
        second_largest = descending(2);
        thresholds.canIsolateOne = largest > second_largest;
        thresholds.oneComponent = move_above( ...
            second_largest, largest, relative_nudge, true);
    end
end

function value = move_above( ...
        boundary, upper_boundary, relative_nudge, preserve_upper)
%MOVE_ABOVE Return a representable value immediately above a breakpoint.

    scale = max(1, abs(boundary));
    step = max(relative_nudge * scale, eps(scale));

    if isfinite(upper_boundary) && upper_boundary > boundary
        step = min(step, 0.5 * (upper_boundary - boundary));
    elseif preserve_upper && upper_boundary == boundary
        value = boundary;
        return;
    end

    value = boundary + step;
    if value == boundary
        value = boundary + eps(scale);
    end
    if isfinite(upper_boundary) && upper_boundary > boundary && ...
            value >= upper_boundary
        value = boundary + 0.5 * (upper_boundary - boundary);
    end
end

function error_value = recovery_error(U_true, U_estimated)
%RECOVERY_ERROR Compute the scale- and permutation-invariant factor error.
%   Columns are normalized, optimally matched with MATLAB's MATCHPAIRS,
%   and unmatched estimated columns are penalized. Missing estimated
%   columns are represented by zero columns in the aligned factor.

    narginchk(2, 2);
    validateattributes(U_true, {'numeric'}, ...
        {'2d', 'real', 'finite', 'nonnegative'}, ...
        mfilename, 'U_true');
    validateattributes(U_estimated, {'numeric'}, ...
        {'2d', 'real', 'finite', 'nonnegative'}, ...
        mfilename, 'U_estimated');
    if size(U_true, 1) ~= size(U_estimated, 1)
        error('orsnmf:recovery_error:DimensionMismatch', ...
            'The two factors must have the same number of rows.');
    end

    U_true = normalize_columns(U_true);
    U_estimated = normalize_columns(U_estimated);
    distance = max(0, 1 - U_true' * U_estimated);
    pairs = matchpairs(distance, 1e5);

    aligned = zeros(size(U_true), 'like', U_true);
    if ~isempty(pairs)
        aligned(:, pairs(:, 1)) = U_estimated(:, pairs(:, 2));
    end
    unmatched = setdiff(1:size(U_estimated, 2), pairs(:, 2));
    error_value = norm(U_true - aligned, 'fro') + ...
        norm(U_estimated(:, unmatched), 'fro');
end

function matrix = normalize_columns(matrix)
%NORMALIZE_COLUMNS Normalize nonzero columns and preserve zero columns.

    column_norms = vecnorm(matrix, 2, 1);
    active = column_norms > 0;
    matrix(:, active) = matrix(:, active) ./ column_norms(active);
    matrix(:, ~active) = 0;
end

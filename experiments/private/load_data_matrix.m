function X = load_data_matrix(file_name)
%LOAD_DATA_MATRIX Load the canonical matrix variable from a MAT-file.

    contents = load(file_name);
    if isfield(contents, 'data')
        X = contents.data;
    elseif isfield(contents, 'X')
        X = contents.X;
    elseif isfield(contents, 'V')
        X = contents.V;
    else
        error('experiments:MissingDataVariable', ...
            'No supported matrix variable was found in %s.', file_name);
    end
    if ~isfloat(X)
        X = double(X);
    end
    if issparse(X)
        nonzero_values = nonzeros(X);
        invalid = any(~isfinite(nonzero_values)) || ...
            any(nonzero_values < 0);
    else
        invalid = any(~isfinite(X(:))) || any(X(:) < 0);
    end
    if invalid
        error('experiments:InvalidDataset', ...
            'The data matrix in %s must be finite and nonnegative.', file_name);
    end
end

function value = projected_gradient_norm(X, U, V, mu)
%PROJECTED_GRADIENT_NORM Compute the nonnegativity projected-gradient norm.
%   The L2,0 term is locally constant on active columns, so this diagnostic
%   evaluates the projected gradient of the smooth objective.

    gradient_U = U * (V' * V) - X * V + mu * U;
    gradient_V = V * (U' * U) - (U' * X)' + mu * V;

    projected_U = gradient_U;
    projected_V = gradient_V;
    projected_U((U == 0) & (gradient_U > 0)) = 0;
    projected_V((V == 0) & (gradient_V > 0)) = 0;

    value = hypot(norm(projected_U, 'fro'), ...
        norm(projected_V, 'fro'));
end

function history = initialize_history( ...
        X, U, V, lambda, mu, max_iterations, track_gradient)
%INITIALIZE_HISTORY Allocate and populate solver diagnostics.

    history.objective = NaN(max_iterations + 1, 1);
    history.reconstructionLoss = NaN(max_iterations + 1, 1);
    history.rank = NaN(max_iterations + 1, 1);
    history.time = NaN(max_iterations + 1, 1);
    if track_gradient
        history.projectedGradient = NaN(max_iterations + 1, 1);
    else
        history.projectedGradient = [];
    end

    [history.objective(1), history.reconstructionLoss(1)] = ...
        orsnmf.objective_value(X, U, V, lambda, mu);
    history.rank(1) = nnz((vecnorm(U, 2, 1) > 0) & ...
        (vecnorm(V, 2, 1) > 0));
    history.time(1) = 0;
    if track_gradient
        history.projectedGradient(1) = ...
            orsnmf.projected_gradient_norm(X, U, V, mu);
    end
end

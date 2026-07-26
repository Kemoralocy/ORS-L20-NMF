function [objective, reconstruction_loss, rank_U, rank_V] = ...
        objective_value(X, U, V, lambda, mu)
%OBJECTIVE_VALUE Evaluate the complete L2,0-regularized NMF objective.

    H = V';
    UtX = U' * X;
    UtU = U' * U;
    HHt = H * H';
    reconstruction_loss = max(0, 0.5 * ( ...
        norm(X, 'fro')^2 - 2 * sum(UtX .* H, 'all') + ...
        sum(UtU .* HHt, 'all')));
    rank_U = nnz(vecnorm(U, 2, 1) > 0);
    rank_V = nnz(vecnorm(V, 2, 1) > 0);
    frobenius_penalty = 0.5 * mu * ...
        (norm(U, 'fro')^2 + norm(V, 'fro')^2);
    objective = reconstruction_loss + frobenius_penalty + ...
        lambda * (rank_U + rank_V);
end

function loss = rank_one_loss(X)
%RANK_ONE_LOSS Return 0.5*(||X||_F^2 - sigma_1(X)^2).

    leading_singular_value = svds(X, 1);
    loss = max(0, 0.5 * ...
        (norm(X, 'fro')^2 - leading_singular_value^2));
end

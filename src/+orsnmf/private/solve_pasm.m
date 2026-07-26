function [U, V, info] = solve_pasm(X, lambda, options, U, V)
%SOLVE_PASM Proximal active-set method with scale balancing.
%   H = V' is used internally to preserve the arithmetic order of the
%   reference single-precision experiments.

    mu = options.mu;
    max_iterations = options.maxIterations;
    stop_window = min(options.stopWindow, max_iterations);
    track_gradient = logical(options.trackProjectedGradient);
    norm_X_squared = norm(X, 'fro')^2;
    H = V';
    history = initialize_history( ...
        X, U, V, lambda, mu, max_iterations, track_gradient);

    diagnostic_time = 0;
    solve_timer = tic;
    iterations = 0;

    for iteration = 1:max_iterations
        HHt = H * H';
        XHt = X * H';
        lipschitz_U = norm(HHt, 2) + mu;
        gradient_U = U * HHt - XHt + mu * U;
        projected_U = max(0, U - gradient_U / lipschitz_U);
        keep_U = vecnorm(projected_U, 2, 1) >= ...
            sqrt(2 * lambda / lipschitz_U);
        active_U = find(keep_U);
        U(:, ~keep_U) = 0;
        U(:, keep_U) = projected_U(:, keep_U);

        for position = 1:numel(active_U)
            component = active_U(position);
            correction = (XHt(:, component) - ...
                U(:, active_U) * HHt(active_U, component)) / ...
                (HHt(component, component) + mu);
            U(:, component) = max(0, U(:, component) + correction);
            if options.zeroFloor > 0 && all(U(:, component) == 0)
                U(:, component) = options.zeroFloor;
            end
        end

        UtU = U' * U;
        UtX = U' * X;
        lipschitz_H = norm(UtU, 2) + mu;
        gradient_H = UtU * H - UtX + mu * H;
        projected_H = max(0, H - gradient_H / lipschitz_H);
        keep_H = vecnorm(projected_H, 2, 2)' >= ...
            sqrt(2 * lambda / lipschitz_H);
        active_H = find(keep_H);
        H(~keep_H, :) = 0;
        H(keep_H, :) = projected_H(keep_H, :);

        for position = 1:numel(active_H)
            component = active_H(position);
            correction = (UtX(component, :) - ...
                UtU(component, active_H) * H(active_H, :)) / ...
                (UtU(component, component) + mu);
            H(component, :) = max(0, H(component, :) + correction);
            if options.zeroFloor > 0 && all(H(component, :) == 0)
                H(component, :) = options.zeroFloor;
            end
        end

        norm_U = vecnorm(U, 2, 1);
        norm_H = vecnorm(H, 2, 2)';
        active = keep_U & keep_H & (norm_U > 0) & (norm_H > 0);
        U(:, ~active) = 0;
        H(~active, :) = 0;

        UtU = U' * U;
        UtX = U' * X;
        HHt_unbalanced = H * H';
        reconstruction_loss = max(0, 0.5 * ( ...
            norm_X_squared - 2 * sum(UtX .* H, 'all') + ...
            sum(UtU .* HHt_unbalanced, 'all')));

        if any(active)
            scale_U = sqrt(norm_H(active) ./ norm_U(active));
            U(:, active) = U(:, active) .* scale_U;
            H(active, :) = H(active, :) ./ scale_U';
        end

        final_rank = nnz(active);
        frobenius_penalty = mu * sum(norm_U(active) .* norm_H(active));
        rank_penalty = 2 * lambda * final_rank;
        objective = reconstruction_loss + ...
            frobenius_penalty + rank_penalty;
        if ~isfinite(objective)
            error('orsnmf:solve:NonfiniteObjective', ...
                'The objective became nonfinite at iteration %d.', iteration);
        end

        iterations = iteration;
        history.objective(iteration + 1) = objective;
        history.reconstructionLoss(iteration + 1) = reconstruction_loss;
        history.rank(iteration + 1) = final_rank;
        history.time(iteration + 1) = toc(solve_timer) - diagnostic_time;

        if track_gradient
            diagnostic_timer = tic;
            history.projectedGradient(iteration + 1) = ...
                orsnmf.projected_gradient_norm(X, U, H', mu);
            diagnostic_time = diagnostic_time + toc(diagnostic_timer);
        end

        if final_rank == 0
            break;
        end
        if iteration > stop_window
            previous_objective = ...
                history.objective(iteration + 1 - stop_window);
            objective_scale = max(1, abs(objective));
            if abs(previous_objective - objective) <= ...
                    options.tolerance * objective_scale
                break;
            end
        end

    end

    V = H';
    history = finalize_history(history, iterations);
    info.rank = history.rank(end);
    info.reconstructionLoss = history.reconstructionLoss(end);
    info.objective = history.objective(end);
    info.iterations = iterations;
    info.elapsedTime = history.time(end);
    info.history = history;
end

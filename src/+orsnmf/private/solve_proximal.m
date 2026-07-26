function [U, V, info] = solve_proximal( ...
        X, lambda, options, U, V, use_inertia, use_balance)
%SOLVE_PROXIMAL Shared implementation of PALM, iPALM, and S-iPALM.
%   The public API stores both factors by columns. Internally, H = V' is
%   retained so single-precision operations follow the exact arithmetic
%   order used to produce the seed-sensitive reference experiments.

    mu = options.mu;
    max_iterations = options.maxIterations;
    stop_window = min(options.stopWindow, max_iterations);
    track_gradient = logical(options.trackProjectedGradient);
    norm_X_squared = norm(X, 'fro')^2;

    H = V';
    U_previous = U;
    H_previous = H;
    momentum_t = 1;
    history = initialize_history( ...
        X, U, V, lambda, mu, max_iterations, track_gradient);

    diagnostic_time = 0;
    solve_timer = tic;
    iterations = 0;

    for iteration = 1:max_iterations
        if use_inertia
            next_t = (1 + sqrt(1 + 4 * momentum_t^2)) / 2;
            momentum = (momentum_t - 1) / next_t;
            momentum_t = next_t;
        else
            momentum = 0;
        end

        U_extrapolated = U + momentum * (U - U_previous);
        HHt = H * H';
        lipschitz_U = norm(HHt, 2) + mu;
        gradient_U = U_extrapolated * HHt - X * H' + ...
            mu * U_extrapolated;
        candidate_U = max(0, ...
            U_extrapolated - gradient_U / lipschitz_U);
        keep_U = vecnorm(candidate_U, 2, 1) >= ...
            sqrt(2 * lambda / lipschitz_U);
        candidate_U(:, ~keep_U) = 0;

        UtU = candidate_U' * candidate_U;
        UtX = candidate_U' * X;
        H_extrapolated = H + momentum * (H - H_previous);
        lipschitz_H = norm(UtU, 2) + mu;
        gradient_H = UtU * H_extrapolated - UtX + ...
            mu * H_extrapolated;
        candidate_H = max(0, ...
            H_extrapolated - gradient_H / lipschitz_H);
        keep_H = vecnorm(candidate_H, 2, 2)' >= ...
            sqrt(2 * lambda / lipschitz_H);
        candidate_H(~keep_H, :) = 0;

        norm_U = vecnorm(candidate_U, 2, 1);
        norm_H = vecnorm(candidate_H, 2, 2)';
        active = keep_U & keep_H & (norm_U > 0) & (norm_H > 0);
        HHt_candidate = candidate_H * candidate_H';
        reconstruction_loss = max(0, 0.5 * ( ...
            norm_X_squared - 2 * sum(UtX .* candidate_H, 'all') + ...
            sum(UtU .* HHt_candidate, 'all')));

        if use_balance
            candidate_U(:, ~active) = 0;
            candidate_H(~active, :) = 0;
            if any(active)
                scale_U = sqrt(norm_H(active) ./ norm_U(active));
                candidate_U(:, active) = ...
                    candidate_U(:, active) .* scale_U;
                candidate_H(active, :) = ...
                    candidate_H(active, :) ./ scale_U';
            end
            frobenius_penalty = mu * sum(norm_U(active) .* norm_H(active));
            rank_penalty = 2 * lambda * nnz(active);
        else
            frobenius_penalty = 0.5 * mu * ...
                (sum(norm_U.^2) + sum(norm_H.^2));
            rank_penalty = lambda * (nnz(keep_U) + nnz(keep_H));
        end
        objective = reconstruction_loss + ...
            frobenius_penalty + rank_penalty;
        if ~isfinite(objective)
            error('orsnmf:solve:NonfiniteObjective', ...
                'The objective became nonfinite at iteration %d.', iteration);
        end

        U_previous = U;
        H_previous = H;
        U = candidate_U;
        H = candidate_H;
        iterations = iteration;

        history.objective(iteration + 1) = objective;
        history.reconstructionLoss(iteration + 1) = reconstruction_loss;
        history.rank(iteration + 1) = nnz(active);
        history.time(iteration + 1) = toc(solve_timer) - diagnostic_time;

        if track_gradient
            diagnostic_timer = tic;
            history.projectedGradient(iteration + 1) = ...
                orsnmf.projected_gradient_norm(X, U, H', mu);
            diagnostic_time = diagnostic_time + toc(diagnostic_timer);
        end

        if ~any(active)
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

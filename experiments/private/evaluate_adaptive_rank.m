function evaluation = evaluate_adaptive_rank( ...
        X, rank_max, algorithm, initialization_seed, ...
        solver_config, selector_config, U_true)
%EVALUATE_ADAPTIVE_RANK Run one adaptive path and select its elbow rank.

    if nargin < 7
        U_true = [];
    end
    timer = tic;

    solver_options.algorithm = algorithm;
    solver_options.mu = solver_config.mu;
    solver_options.maxIterations = solver_config.maxIterations;
    solver_options.tolerance = solver_config.tolerance;
    solver_options.stopWindow = solver_config.stopWindow;
    solver_options.zeroFloor = solver_config.zeroFloor;

    path_options.numLambda = solver_config.numLambda;
    path_options.lambdaNudge = solver_config.lambdaNudge;
    path_options.initializationSeed = initialization_seed;
    path_options.storeLeftFactors = ~isempty(U_true);
    path_options.verbose = solver_config.verbose;
    path_options.label = algorithm;
    path = orsnmf.adaptive_lambda_path( ...
        X, rank_max, solver_options, path_options);

    [best_rank, selection] = orsnmf.select_rank( ...
        path.ranks, path.reconstructionLosses, ...
        orsnmf.rank_one_loss(X), selector_config);
    candidates = find(path.ranks == best_rank);
    [~, local_index] = min(path.reconstructionLosses(candidates));
    best_index = candidates(local_index);

    evaluation.rank = best_rank;
    evaluation.elapsedTime = toc(timer);
    evaluation.path = path;
    evaluation.selection = selection;
    evaluation.bestIndex = best_index;
    if isempty(U_true)
        evaluation.recoveryError = NaN;
    else
        evaluation.recoveryError = orsnmf.recovery_error( ...
            U_true, path.UHistory{best_index});
    end
end

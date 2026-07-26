function test_core()
%TEST_CORE Deterministic smoke tests for solvers, paths, and seed metadata.

    test_seeded_initialization();
    test_all_solvers();
    test_adaptive_path();
    test_recovery_error();
    test_real_data_seeds();
end

function test_seeded_initialization()
%TEST_SEEDED_INITIALIZATION Check repeatability and caller-stream isolation.

    rng(91, 'twister');
    X = rand(18, 14);
    state_before = rng;
    [U_one, V_one] = orsnmf.initialize_factors(X, 6, 7);
    state_after = rng;
    [U_two, V_two] = orsnmf.initialize_factors(X, 6, 7);

    assert(isequal(state_before, state_after), ...
        'Seeded initialization changed the caller RNG state.');
    assert(isequal(U_one, U_two) && isequal(V_one, V_two), ...
        'Seeded initialization is not repeatable.');
end

function test_all_solvers()
%TEST_ALL_SOLVERS Check finite feasible outputs for all four algorithms.

    rng(12, 'twister');
    U_true = rand(24, 4);
    V_true = rand(19, 4);
    X = U_true * V_true';
    [initial_U, initial_V] = orsnmf.initialize_factors(X, 8, 5);
    algorithms = {'palm', 'ipalm', 'sipalm', 'pasm'};

    for index = 1:numel(algorithms)
        options.algorithm = algorithms{index};
        options.mu = 1e-6;
        options.maxIterations = 50;
        options.tolerance = 1e-6;
        options.stopWindow = 5;
        options.initialU = initial_U;
        options.initialV = initial_V;
        options.trackProjectedGradient = true;
        [U, V, info] = orsnmf.solve(X, 8, 1e-3, options);

        assert(all(isfinite(U(:))) && all(U(:) >= 0));
        assert(all(isfinite(V(:))) && all(V(:) >= 0));
        assert(isfinite(info.objective) && info.objective >= 0);
        assert(isfinite(info.reconstructionLoss) && ...
            info.reconstructionLoss >= 0);
        assert(info.iterations >= 1 && info.iterations <= 50);
        assert(numel(info.history.objective) == info.iterations + 1);
        assert(all(isfinite(info.history.projectedGradient)));

        if strcmp(algorithms{index}, 'sipalm') || ...
                strcmp(algorithms{index}, 'pasm')
            active = (vecnorm(U, 2, 1) > 0) & ...
                (vecnorm(V, 2, 1) > 0);
            norm_difference = abs( ...
                vecnorm(U(:, active), 2, 1) - ...
                vecnorm(V(:, active), 2, 1));
            assert(all(norm_difference < 1e-10), ...
                'Scale-balanced factors have unequal column norms.');
        end
    end
end

function test_adaptive_path()
%TEST_ADAPTIVE_PATH Check continuation invariants.

    rng(15, 'twister');
    X = rand(20, 3) * rand(3, 16);
    solver_options.algorithm = 'sipalm';
    solver_options.mu = 1e-6;
    solver_options.maxIterations = 80;
    solver_options.tolerance = 1e-5;
    solver_options.stopWindow = 5;
    path_options.numLambda = 7;
    path_options.initializationSeed = 9;
    path = orsnmf.adaptive_lambda_path( ...
        X, 7, solver_options, path_options);

    assert(all(diff(path.lambdas) > 0), ...
        'Adaptive lambda values are not strictly increasing.');
    assert(all(diff(path.ranks) <= 0), ...
        'Adaptive path ranks are not nonincreasing.');
    assert(all(isfinite(path.reconstructionLosses)));
    assert(numel(path.ranks) == numel(path.lambdas));
end

function test_recovery_error()
%TEST_RECOVERY_ERROR Check scale and permutation invariance.

    rng(20, 'twister');
    U = rand(12, 4);
    permutation = [3, 1, 4, 2];
    scales = [2, 0.5, 4, 1.5];
    U_equivalent = U(:, permutation) .* scales;
    value = orsnmf.recovery_error(U, U_equivalent);
    assert(value < 1e-12, ...
        'Recovery error is not scale and permutation invariant.');
end

function test_real_data_seeds()
%TEST_REAL_DATA_SEEDS Guard the seed-sensitive benchmark configuration.

    datasets = real_dataset_config();
    assert(isequal(datasets(1).ipalmSeed, 4));
    assert(isequal(datasets(1).pasmSeed, 16));
    assert(isempty(datasets(2).ipalmSeed));
    assert(isempty(datasets(2).pasmSeed));
    assert(isequal(datasets(3).ipalmSeed, 20));
    assert(isequal(datasets(3).pasmSeed, 12));
    assert(isequal(datasets(4).ipalmSeed, 11));
    assert(isequal(datasets(4).pasmSeed, 6));
end

function [U, V, info] = solve(X, rank_max, lambda, options)
%SOLVE Solve one L2,0-regularized nonnegative matrix factorization problem.
%   [U,V,INFO] = ORSNMF.SOLVE(X,RANK_MAX,LAMBDA,OPTIONS) approximately
%   solves
%
%       0.5*||X-U*V'||_F^2
%       + 0.5*mu*(||U||_F^2 + ||V||_F^2)
%       + lambda*(||U||_2,0 + ||V||_2,0).
%
%   OPTIONS.algorithm is one of "palm", "ipalm", "sipalm", or "pasm".
%   The factor convention matches the paper: U and V both store latent
%   components in columns, and X is approximated by U*V'.
%
%   Common OPTIONS fields:
%       algorithm               "ipalm"
%       mu                      1e-8
%       maxIterations           1000
%       tolerance               1e-4
%       stopWindow              10
%       initializationSeed      [] (consume the caller's RNG stream)
%       initializationMode      "scaled-balanced"
%       initialU, initialV      [] (optional common initialization)
%       trackProjectedGradient  false
%       zeroFloor               0 (optional PASM safeguard)

    narginchk(3, 4);
    if nargin < 4
        options = struct();
    end

    defaults.algorithm = 'ipalm';
    defaults.mu = 1e-8;
    defaults.maxIterations = 1000;
    defaults.tolerance = 1e-4;
    defaults.stopWindow = 10;
    defaults.initialU = [];
    defaults.initialV = [];
    defaults.initializationSeed = [];
    defaults.initializationMode = 'scaled-balanced';
    defaults.trackProjectedGradient = false;
    defaults.zeroFloor = 0;
    options = apply_defaults(options, defaults);

    validate_problem(X, rank_max, lambda, options);

    if isempty(options.initialU)
        [U, V] = orsnmf.initialize_factors( ...
            X, rank_max, options.initializationSeed, ...
            options.initializationMode);
    else
        % Keep factors dense even when X is sparse. CAST(...,'like',X)
        % would inherit X's sparsity and make small Gram matrices sparse.
        U = cast(full(options.initialU), class(X));
        V = cast(full(options.initialV), class(X));
    end

    algorithm = lower(char(string(options.algorithm)));
    switch algorithm
        case 'palm'
            [U, V, info] = solve_proximal( ...
                X, lambda, options, U, V, false, false);
        case 'ipalm'
            [U, V, info] = solve_proximal( ...
                X, lambda, options, U, V, true, false);
        case {'sipalm', 's-ipalm'}
            [U, V, info] = solve_proximal( ...
                X, lambda, options, U, V, true, true);
            algorithm = 'sipalm';
        case 'pasm'
            [U, V, info] = solve_pasm( ...
                X, lambda, options, U, V);
        otherwise
            error('orsnmf:solve:UnknownAlgorithm', ...
                'Unknown algorithm "%s".', options.algorithm);
    end

    info.algorithm = algorithm;
    info.lambda = lambda;
    info.mu = options.mu;
end

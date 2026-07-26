% ORSNMF Optimal-rank selection for nonnegative matrix factorization.
%
% Solvers
%   solve                       - Run PALM, iPALM, S-iPALM, or PASM.
%
% Continuation and rank selection
%   adaptive_lambda_path        - Follow the adaptive warm-started path.
%   fixed_lambda_path           - Follow a prescribed lambda grid.
%   fixed_rank_path             - Follow a prescribed discrete-rank path.
%   estimate_lambda_thresholds  - Compute hard-threshold breakpoints.
%   select_rank                 - Select an elbow rank from a path.
%
% Baselines and metrics
%   cross_validate_rank         - Entry-wise NMF cross-validation.
%   svht_rank                   - Singular-value hard thresholding.
%   recovery_error              - Aligned factor recovery error.
%   projected_gradient_norm     - Smooth projected-gradient diagnostic.
%   objective_value             - Complete regularized objective value.
%   rank_one_loss               - Rank-one SVD reconstruction anchor.
%
% Initialization
%   initialize_factors          - Reproducible scaled and balanced factors.

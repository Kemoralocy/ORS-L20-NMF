function data = generate_diagnostic_data(config)
%GENERATE_DIAGNOSTIC_DATA Create the shared Figure 2--4 synthetic dataset.

    previous_rng = rng;
    restore_rng = onCleanup(@() rng(previous_rng));
    rng(config.dataSeed, 'twister');

    data.UTrue = max(randn( ...
        config.syntheticRows, config.syntheticTrueRank), 0);
    H_true = max(randn( ...
        config.syntheticTrueRank, config.syntheticColumns), 0);
    data.VTrue = H_true';
    data.X = data.UTrue * data.VTrue' + ...
        config.syntheticNoise * rand( ...
        config.syntheticRows, config.syntheticColumns);
    clear restore_rng;
end

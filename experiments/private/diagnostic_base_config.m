function config = diagnostic_base_config()
%DIAGNOSTIC_BASE_CONFIG Shared paper settings for Figures 2--4.

    config.dataSeed = 33;
    config.initializationSeed = 30;
    config.syntheticRows = 100;
    config.syntheticColumns = 80;
    config.syntheticTrueRank = 10;
    config.syntheticNoise = 0.01;
    config.syntheticRankMax = 15;
    config.swimmerRankMax = 40;
    config.numLambda = 20;
    config.mu = 1e-8;
    config.tolerance = 1e-8;
    config.figureVisible = 'off';
    config.verbose = true;
end

function datasets = real_dataset_config()
%REAL_DATASET_CONFIG Return data metadata and the original initialization seeds.
%   Empty Swimmer seeds intentionally preserve the original script's use of
%   MATLAB's fresh-session default stream. RUN_TABLE2_REAL resets that
%   stream once before processing the datasets and keeps the original
%   S-iPALM-then-PASM execution order.

    datasets(1) = dataset( ...
        'PBMC3K', 'pbmc3k.mat', 9, 50, 4, 16);
    datasets(2) = dataset( ...
        'Swimmer', 'swimmer.mat', 16, 50, [], []);
    datasets(3) = dataset( ...
        'AT&T Faces', 'att_faces.mat', 10, 50, 20, 12);
    datasets(4) = dataset( ...
        'Web of Science', 'wos.mat', 11, 50, 11, 6);
end

function value = dataset( ...
        name, file_name, reference_rank, rank_max, ipalm_seed, pasm_seed)
%DATASET Construct one real-data configuration record.

    value.name = name;
    value.fileName = file_name;
    value.referenceRank = reference_rank;
    value.rankMax = rank_max;
    value.ipalmSeed = ipalm_seed;
    value.pasmSeed = pasm_seed;
end

function run_tests()
%RUN_TESTS Run deterministic unit and integration smoke tests.

    root = setup_paths();
    addpath(fullfile(root, 'tests'));
    test_core();
    fprintf('All ORS-L20-NMF tests passed.\n');
end

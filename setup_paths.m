function root = setup_paths()
%SETUP_PATHS Add the shared MATLAB source and experiment folders to the path.

    root = fileparts(mfilename('fullpath'));
    addpath(fullfile(root, 'src'));
    addpath(fullfile(root, 'experiments'));
end

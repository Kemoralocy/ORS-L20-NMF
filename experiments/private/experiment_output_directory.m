function directory = experiment_output_directory(name)
%EXPERIMENT_OUTPUT_DIRECTORY Create and return a generated-results folder.

    directory = fullfile(repository_root(), 'results', 'generated', name);
    if ~isfolder(directory)
        mkdir(directory);
    end
end

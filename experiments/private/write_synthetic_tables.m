function write_synthetic_tables(results_table, output_directory)
%WRITE_SYNTHETIC_TABLES Save raw and LaTeX-formatted synthetic results.

    raw_file = fullfile(output_directory, 'synthetic_results.csv');
    formatted_file = fullfile( ...
        output_directory, 'synthetic_results_formatted.csv');
    writetable(results_table, raw_file);
    writetable(format_synthetic_table(results_table), formatted_file);

    row_sizes = unique(results_table.m, 'stable');
    for index = 1:numel(row_sizes)
        matrix_rows = row_sizes(index);
        selection = results_table.m == matrix_rows;
        subset = results_table(selection, :);
        raw_name = sprintf('NMF_Synthetic_Experiments_m%d.csv', ...
            matrix_rows);
        formatted_name = sprintf( ...
            'NMF_Synthetic_Experiments_Formatted_m%d.csv', matrix_rows);
        writetable(subset, fullfile(output_directory, raw_name));
        writetable(format_synthetic_table(subset), ...
            fullfile(output_directory, formatted_name));
    end
end

function formatted = format_synthetic_table(raw)
%FORMAT_SYNTHETIC_TABLE Match the compact formatting used by the paper.

    formatted = raw;
    recovery_columns = {'iPALM_RE', 'PASM_RE', 'SVHT_RE', 'CV_RE'};
    time_columns = {'iPALM_time', 'PASM_time', 'SVHT_time', 'CV_time'};
    rank_columns = {'iPALM_best_rank', 'PASM_best_rank', ...
        'SVHT_best_rank', 'CV_best_rank'};

    for index = 1:numel(recovery_columns)
        name = recovery_columns{index};
        values = raw.(name);
        text_values = string(compose('%.6e', values));
        text_values(isnan(values)) = "-";
        formatted.(name) = text_values;
    end
    for index = 1:numel(time_columns)
        name = time_columns{index};
        values = raw.(name);
        text_values = string(compose('%.2f', values));
        text_values(isnan(values)) = "-";
        formatted.(name) = text_values;
    end
    for index = 1:numel(rank_columns)
        name = rank_columns{index};
        values = raw.(name);
        if any(isnan(values))
            text_values = string(compose('%.0f', values));
            text_values(isnan(values)) = "-";
            formatted.(name) = text_values;
        end
    end
end

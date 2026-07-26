function export_figure_bundle(figure_handle, output_base)
%EXPORT_FIGURE_BUNDLE Save PDF, EPS, PNG, and editable MATLAB figure files.

    exportgraphics(figure_handle, [output_base, '.pdf'], ...
        'ContentType', 'vector', 'BackgroundColor', 'white');
    exportgraphics(figure_handle, [output_base, '.eps'], ...
        'ContentType', 'vector', 'BackgroundColor', 'white');
    exportgraphics(figure_handle, [output_base, '.png'], ...
        'Resolution', 300, 'BackgroundColor', 'white');
    savefig(figure_handle, [output_base, '.fig']);
end

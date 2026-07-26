function options = apply_defaults(options, defaults)
%APPLY_DEFAULTS Fill structure fields that were not supplied.

    if ~isstruct(options) || ~isscalar(options)
        error('orsnmf:InvalidOptions', ...
            'Options must be a scalar structure.');
    end

    names = fieldnames(defaults);
    for index = 1:numel(names)
        name = names{index};
        if ~isfield(options, name) || isempty(options.(name))
            options.(name) = defaults.(name);
        end
    end
end

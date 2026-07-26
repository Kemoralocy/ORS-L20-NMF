function config = apply_config(config, user_config)
%APPLY_CONFIG Apply known user configuration fields.

    if nargin < 2 || isempty(user_config)
        return;
    end
    if ~isstruct(user_config) || ~isscalar(user_config)
        error('experiments:InvalidConfiguration', ...
            'The user configuration must be a scalar structure.');
    end

    names = fieldnames(user_config);
    for index = 1:numel(names)
        name = names{index};
        if ~isfield(config, name)
            error('experiments:UnknownConfigurationField', ...
                'Unknown configuration field "%s".', name);
        end
        config.(name) = user_config.(name);
    end
end

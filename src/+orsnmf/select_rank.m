function [best_rank, details] = select_rank( ...
        ranks, losses, rank_one_loss, options)
%SELECT_RANK Select an elbow from a lambda-path rank profile.
%   Duplicate ranks are represented by their smallest reconstruction loss.
%   The synthetic and real-data experiments use different documented ratio
%   thresholds and legacy fallback rules, both exposed through OPTIONS.

    narginchk(3, 4);
    if nargin < 4
        options = struct();
    end
    defaults.ratioThreshold = 5;
    defaults.ignoreFirstRatio = false;
    defaults.fallback = 'minimum-loss';
    options = apply_defaults(options, defaults);

    ranks = ranks(:);
    losses = losses(:);
    valid = isfinite(ranks) & isfinite(losses) & ranks >= 1;
    ranks = ranks(valid);
    losses = losses(valid);
    if isempty(ranks)
        error('orsnmf:select_rank:NoPositiveRank', ...
            'The path did not produce a positive-rank model.');
    end
    validateattributes(rank_one_loss, {'numeric'}, ...
        {'scalar', 'real', 'finite', 'nonnegative'}, ...
        mfilename, 'rank_one_loss');
    validateattributes(options.ratioThreshold, {'numeric'}, ...
        {'scalar', 'real', 'finite', '>', 1}, ...
        mfilename, 'options.ratioThreshold');

    [rank_grid, ~, groups] = unique(ranks, 'sorted');
    minimum_losses = accumarray(groups, losses, [], @min);
    observed_ranks = rank_grid;
    observed_losses = minimum_losses;

    if rank_grid(1) > 1
        rank_grid = [1; rank_grid];
        minimum_losses = [rank_one_loss; minimum_losses];
    elseif rank_grid(1) == 1
        minimum_losses(1) = min(minimum_losses(1), rank_one_loss);
    end

    slopes = abs(diff(minimum_losses)) ./ diff(rank_grid);
    ratios = slopes(1:end-1) ./ max(slopes(2:end), eps(class(slopes)));
    tested_ratios = ratios;
    if options.ignoreFirstRatio && ~isempty(tested_ratios)
        tested_ratios(1) = -Inf;
    end

    elbow_index = find( ...
        tested_ratios > options.ratioThreshold, 1, 'first');
    if isempty(elbow_index)
        fallback = lower(char(string(options.fallback)));
        switch fallback
            case 'maximum-ratio'
                if isempty(tested_ratios)
                    [~, observed_index] = min(observed_losses);
                    best_rank = observed_ranks(observed_index);
                else
                    [~, ratio_index] = max(tested_ratios);
                    best_rank = rank_grid(ratio_index + 1);
                end
            case 'minimum-loss'
                [~, observed_index] = min(observed_losses);
                best_rank = observed_ranks(observed_index);
            otherwise
                error('orsnmf:select_rank:UnknownFallback', ...
                    'Unknown fallback rule "%s".', options.fallback);
        end
    else
        best_rank = rank_grid(elbow_index + 1);
    end

    details.rankGrid = rank_grid;
    details.losses = minimum_losses;
    details.slopes = slopes;
    details.slopeRatios = ratios;
    details.testedRatios = tested_ratios;
    details.ratioThreshold = options.ratioThreshold;
    details.fallback = options.fallback;
end

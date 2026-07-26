function history = finalize_history(history, iterations)
%FINALIZE_HISTORY Trim preallocated arrays to iteration zero through K.

    final_index = iterations + 1;
    history.objective = history.objective(1:final_index);
    history.reconstructionLoss = ...
        history.reconstructionLoss(1:final_index);
    history.rank = history.rank(1:final_index);
    history.time = history.time(1:final_index);
    if ~isempty(history.projectedGradient)
        history.projectedGradient = ...
            history.projectedGradient(1:final_index);
    end
end

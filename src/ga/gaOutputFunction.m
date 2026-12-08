function [state, options, changed] = gaOutputFunction(options, state, flag, p, every)
% Save the GA population every EVERY generations and at the end.

    persistent log
    changed = false;
    if strcmp(flag, 'init'), log = struct('generation', {}, 'population', {}, 'score', {}); end
    if strcmp(flag, 'iter') && mod(state.Generation, every), return, end
    log(end + 1) = struct('generation', state.Generation, 'population', state.Population, 'score', state.Score);
    if ~strcmp(flag, 'init')
        save(repoPath('results', sprintf('population_log_%s.mat', p.direction)), 'log');
    end
end

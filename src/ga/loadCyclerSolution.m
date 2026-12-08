function sol = loadCyclerSolution(p)
% Latest saved GA solution: the fmincon result if it exists, else the GA result.

    refined = repoPath('results', sprintf('refined_solution_%s.mat', p.direction));
    ga = repoPath('results', sprintf('ga_result_%s.mat', p.direction));
    nF = p.maxFlybys;
    if isfile(refined)
        r = getfield(load(refined, 'refined'), 'refined');
        sol = struct('t0', r.t0, 'relDates', r.relDates, 'planets', r.planets);
    elseif isfile(ga)
        b = getfield(load(ga, 'best'), 'best');
        sol = struct('t0', b(1), 'relDates', b(2:nF + 1), 'planets', round(b(nF + 2:end)));
    else
        error('loadCyclerSolution:none', 'No saved solution. Run GA3 first.');
    end
end

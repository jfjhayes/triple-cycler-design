%% Smallest DSM dV for three chained one-synodic cycles
% Start from the 12 relaxed chains per family with the smallest flyby dV.
% Refine each with refineDSM in powered and ballistic flyby modes. Then refine
% the best of each family and mode again with DE430. The two-synodic EMEVVE
% chain from runBroadSearch is a calibration case. It must need almost no dV.
in = @(f) repoPath('results', 'analytic', f);
modes = {'powered', 'ballistic'};
tasks = {};
for fam = {'EMEVE', 'EMEEVE', 'EMEVVE', 'MEVEM', 'MEVVEM', 'MEVEEM', 'MEVEMM'}
    r = rmfield(getfield(load(in(sprintf('chain1synRelaxed_%s.mat', fam{1})), 'r'), 'r'), {'arcs', 'grids'});
    [~, order] = sort(r.solutions.sumFlybyDV);
    for j = order(1:min(12, end))', for m = modes, tasks(end + 1, :) = {fam{1}, r, j, m{1}}; end, end %#ok<SAGROW>
end
r = rmfield(getfield(load(repoPath('results', 'broadsearch_EMEVVEMEVVE.mat'), 'res'), 'res'), {'arcs', 'grids'});
for m = modes, tasks(end + 1, :) = {'2syn-EMEVVE', r, 1, m{1}}; end

outs = cell(size(tasks, 1), 1);
parfor t = 1:size(tasks, 1)
    try
        outs{t} = refineDSM(tasks{t, 2}, tasks{t, 3}, struct('flybyMode', tasks{t, 4}, 'ephemeris', 'analytic'));
    catch err
        outs{t} = struct('error', err.message);
    end
end
save(in('refineOneSynodicDSM_raw.mat'), 'outs', 'tasks', '-v7.3');

ok = cellfun(@(o) ~isfield(o, 'error') && o.maxConViol < 1e-3, outs);
dv = inf(size(outs));
dv(ok) = cellfun(@(o) 1000 * o.dvPerCycle, outs(ok));
R = cell2table([tasks(:, [1 3 4]), num2cell(dv)], 'VariableNames', {'Family', 'StartRow', 'Mode', 'DVperCycle_ms'});

B = {};
for fam = unique(tasks(:, 1), 'stable')'
    for m = modes
        idx = find(strcmp(R.Family, fam{1}) & strcmp(R.Mode, m{1}));
        [best, i] = min(dv(idx)); t = idx(i);
        if ~isfinite(best), B(end + 1, :) = {fam{1}, m{1}, NaN, NaN, NaN}; continue, end %#ok<SAGROW>
        o = refineDSM(tasks{t, 2}, tasks{t, 3}, struct('flybyMode', m{1}, 'ephemeris', 'de430', 'x0', outs{t}.x));
        ephemerisModel('analytic');
        B(end + 1, :) = {fam{1}, m{1}, best, 1000 * o.dvPerCycle, o.maxConViol}; %#ok<SAGROW>
    end
end
B = cell2table(B, 'VariableNames', {'Family', 'Mode', 'DVperCycle_ms', 'DVperCycleDE430_ms', 'ConViolDE430'});
save(in('refineOneSynodicDSM.mat'), 'R', 'B', '-v7.3'); disp(B)

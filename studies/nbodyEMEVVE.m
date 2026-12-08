%% Full-gravity check of the best one-synodic cycler (EMEVVE, ballistic flybys)
% Re-solve the three-cycle chain from sweepOneSynodic with DE430 patched conics.
% Then run nbodyCheck on the first nCycles cycles. Set nCycles (default 1) and nbOpts
% (nbodyCheck options) before the run.
if ~exist('nCycles', 'var'), nCycles = 1; end
if ~exist('nbOpts', 'var'), nbOpts = struct(); end
folder = repoPath('results', 'de430');
file = fullfile(folder, 'EMEVVE_patchedDE430.mat');
if isfile(file)
    load(file, 'res', 'out')
else
    S = load(repoPath('results', 'analytic', 'sweep', 'refined.mat'));
    t = bestTask(S, 'EMEVVE', 'ballistic', 3);
    res = S.tasks{t, 4}; analytic = S.outs{t};
    out = refineDSM(res, S.tasks{t, 5}, struct('flybyMode', 'ballistic', 'ephemeris', 'de430', 'x0', analytic.x));
    ephemerisModel('analytic');
    save(file, 'res', 'out', 'analytic');
end
fprintf('Patched conics, DE430: %.1f m/s per cycle, constraint violation %.1e\n', ...
    1000 * out.dvPerCycle, out.maxConViol);

nbOpts.nCycles = nCycles; nb = nbodyCheck(res, out, nbOpts);
save(fullfile(folder, sprintf('nbody_EMEVVE_%dc.mat', nCycles)), 'nb');
for s = {'start', 'phase1', 'final'}
    r = nb.(s{1});
    fprintf('%-7s %7.1f m/s per cycle  max miss %10.3f km  %9.4f m/s\n', s{1}, 1000 * r.dvPerCycle, ...
        r.maxMissKm, r.maxVelMiss);
end
fprintf('Patched conics, same cycles: %.1f m/s per cycle. Times %.0f s + %.0f s. Exit flags %d, %d\n', ...
    1000 * nb.patchedDVPerCycle, nb.time1, nb.time2, nb.exitflag1, nb.exitflag2);
fprintf('Altitudes (km): %s\n', mat2str(round(nb.final.altitude)));


function t = bestTask(S, family, mode, nCycles)
% Valid refined solution of FAMILY and MODE with the smallest dV per cycle.
    dv = inf(size(S.tasks, 1), 1);
    for i = 1:numel(dv)
        o = S.outs{i};
        if isempty(o) || ~strcmp(S.tasks{i, 1}, family) || ~strcmp(S.tasks{i, 6}, mode) ...
                || S.tasks{i, 3} ~= nCycles || o.maxConViol > 1e-4 || max(o.check.missKm) > 1, continue, end
        dv(i) = o.dvPerCycle;
    end
    [~, t] = min(dv);
end

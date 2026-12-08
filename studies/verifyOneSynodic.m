%% Check the strict one-synodic single cycles from oneSynodicSurvey
% For each solution: verifyChain, transit TOF, and the closest approach to a
% planet that is not an encounter (in SOI radii).
p = defineParams();
out = @(f) repoPath('results', ephemerisModel(), f);
rows = {};
for f = dir(out('oneSyn_*.mat'))'
    res = getfield(load(fullfile(f.folder, f.name), 'rs'), 'rs');
    for i = 1:height(res.solutions)
        S = res.solutions(i, :);
        chk = verifyChain(res, i);
        rows(end + 1, :) = {res.itinerary, S.dates(1), S.dates(2) - S.dates(1), chk.feasible, ...
            1000 * max([chk.flybys.dV]), closestApproach(res.planets, S, p)}; %#ok<SAGROW>
    end
end
V = cell2table(rows, 'VariableNames', {'Family', 'StartJD', 'TransitTOF', 'Feasible', 'MaxFlybyDV_ms', 'MinSOI'});
save(out('verifyOneSynodic.mat'), 'V'); disp(V)
ok = V.Feasible & V.MinSOI > 1;
fprintf('Feasible %d of %d, no close approach %d, transit TOF 209-309 d %d\n', nnz(V.Feasible), ...
    height(V), nnz(ok), nnz(ok & V.TransitTOF >= 209 & V.TransitTOF <= 309));


function m = closestApproach(pl, S, p)
% Smallest distance (SOI radii) to Venus, Earth or Mars, 5 days or more from the leg ends.
    m = Inf; d = S.dates;
    for k = 1:numel(pl) - 1
        r1 = planetState(pl(k), d(k)); r2 = planetState(pl(k + 1), d(k + 1));
        [~, ~, ~, ~, v1] = lambertMR(r1, r2, (d(k + 1) - d(k)) * 86400, p.muSun, 0, S.nrev(k), S.ncase(k), 0);
        jd = linspace(d(k), d(k + 1), max(400, ceil(d(k + 1) - d(k))));
        r = cell2mat(arrayfun(@(t) keplerUV(r1, v1, (t - d(k)) * 86400, p.muSun), jd', 'UniformOutput', false));
        for id = 2:4
            keep = ~(id == pl(k) & jd - d(k) <= 5) & ~(id == pl(k + 1) & d(k + 1) - jd <= 5);
            rp = cell2mat(arrayfun(@(t) planetState(id, t), jd(keep)', 'UniformOutput', false));
            m = min([m; vecnorm(r(keep, :) - rp, 2, 2) / p.planets(id).soi]);
        end
    end
end

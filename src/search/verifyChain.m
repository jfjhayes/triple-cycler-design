function chk = verifyChain(res, row)
% Independent check of broadSearch solution ROW (default 1).
% Solve each leg again with lambertMR and check each flyby with flyby.m.

    if nargin < 2, row = 1; end
    p = defineParams();
    S = res.solutions(row, :);
    d = S.dates; pl = res.planets; n = numel(pl) - 1;

    vd = zeros(n, 3); va = vd;
    for k = 1:n
        [r1, w1] = planetState(pl(k), d(k)); [r2, w2] = planetState(pl(k + 1), d(k + 1));
        [~, ~, ~, err, v1, v2] = lambertMR(r1, r2, (d(k + 1) - d(k)) * 86400, p.muSun, 0, S.nrev(k), S.ncase(k), 0);
        if err, error('verifyChain:lambert', 'Leg %d: lambertMR failed.', k); end
        vd(k, :) = v1 - w1; va(k, :) = v2 - w2;
    end
    fb = arrayfun(@(k) flyby(va(k - 1, :), vd(k, :), pl(k), p), 2:n);
    chk.flybys = fb;
    chk.vInfDep = vecnorm(vd, 2, 2)'; chk.vInfArr = vecnorm(va, 2, 2)';
    chk.feasible = all([fb.feasible]);

    names = {p.planets(pl).name}';
    date = string(datetime(d, 'ConvertFrom', 'juliandate', 'Format', 'dd-MMM-yyyy'))';
    chk.table = table(names, date, round([NaN, chk.vInfArr]', 2), round([chk.vInfDep, NaN]', 2), ...
        round([NaN, fb.altitude, NaN]'), round(1000 * [NaN, fb.dV, NaN]'), round([NaN, diff(d)]'), ...
        ismember(1:n + 1, res.cycleNodes)', 'VariableNames', ...
        {'Body', 'Date', 'VinfIn', 'VinfOut', 'AltitudeKm', 'FlybyDV_ms', 'TOF', 'CycleBoundary'});
end

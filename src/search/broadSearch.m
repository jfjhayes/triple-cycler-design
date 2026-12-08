function res = broadSearch(families, window, opts)
% Grid search with dynamic programming for chained triple cyclers.
% FAMILIES: one family ('EMEVVE', repeated opts.nCycles times) or a cell array, one per cycle.
% WINDOW: [first last] start dates (JD). Boundary c is at start + c * opts.cyclePeriod.
% The first leg of each cycle is the transit leg. res.solutions has one row per
% feasible transit arc, sorted by mean taxi dV.

    p = defineParams();
    def = struct('step', 10, 'nCycles', 1, 'transitTOF', [150 400], 'transitVmax', 5, ...
        'vmax', 9, 'minTOF', 30, 'maxTOF', 2200, 'flybyTol', 0.2, 'flybyWeight', 0.1, ...
        'maxRevs', 10, 'cyclePeriod', p.cyclePeriod, 'cacheDir', repoPath('cache'));
    if nargin < 3, opts = struct(); end
    for f = fieldnames(def)', if ~isfield(opts, f{1}), opts.(f{1}) = def.(f{1}); end, end
    if ~iscell(families), families = repmat({char(families)}, 1, opts.nCycles); end

    ids = containers.Map({'V', 'E', 'M'}, {2, 3, 4});
    itin = [families{1}, strjoin(cellfun(@(f) f(2:end), families(2:end), 'UniformOutput', false), '')];
    pl = arrayfun(@(c) ids(c), itin);
    nLegs = numel(pl) - 1;
    cyc = cumsum([1, cellfun(@numel, families) - 1]);
    isTransit = ismember(1:nLegs, cyc(1:end - 1));
    h = opts.step;

    g = cell(1, nLegs + 1);
    g{1} = window(1):h:window(2);
    for c = 1:numel(families)
        b0 = cyc(c); b1 = cyc(c + 1);
        g{b1} = g{1} + c * opts.cyclePeriod;
        g{b0 + 1} = g{b0}(1) + opts.transitTOF(1):h:g{b0}(end) + opts.transitTOF(2);
        for k = b0 + 2:b1 - 1
            g{k} = g{k - 1}(1) + opts.minTOF:h:g{b1}(end) - (b1 - k) * opts.minTOF;
        end
    end

    tic
    arcs = cell(1, nLegs);
    for k = 1:nLegs
        if isTransit(k)
            tofLim = opts.transitTOF; vmax = opts.transitVmax;
        else
            tofLim = [opts.minTOF, opts.maxTOF]; vmax = opts.vmax;
        end
        key = sprintf('%s%s_%.1f_%d_%.1f_%d_h%g_tof%g-%g_v%g_r%d', itin(k), itin(k + 1), ...
            g{k}(1), numel(g{k}), g{k + 1}(1), numel(g{k + 1}), h, tofLim, vmax, opts.maxRevs);
        if ~strcmp(ephemerisModel(), 'analytic'), key = [key, '_', ephemerisModel()]; end
        file = fullfile(opts.cacheDir, ['arcs_', strrep(key, '.', 'p'), '.mat']);
        if isfile(file)
            arcs{k} = getfield(load(file, 'a'), 'a');
        else
            a = legArcs(pl(k), pl(k + 1), g{k}, g{k + 1}, tofLim, vmax, opts.maxRevs, p);
            save(file, 'a'); arcs{k} = a;
        end
        arcs{k}.cost = zeros(numel(arcs{k}.dep), 1);
        if isTransit(k)
            arcs{k}.cost = taxiDeltaV(vecnorm(arcs{k}.vd, 2, 2), pl(k), p) + ...
                           taxiDeltaV(vecnorm(arcs{k}.va, 2, 2), pl(k + 1), p);
        end
    end
    tLambert = toc;

    % Backward pass per start date: cost to go = transit cost + cheapest next flyby and arc
    tic
    sols = {};
    for s = 1:numel(g{1})
        ctg = cell(1, nLegs); nxt = ctg; fdv = ctg;
        a = arcs{nLegs};
        ctg{nLegs} = inf(numel(a.dep), 1);
        ctg{nLegs}(a.arr == s) = a.cost(a.arr == s);
        for k = nLegs - 1:-1:1
            a = arcs{k}; b = arcs{k + 1};
            n = numel(a.dep);
            ctg{k} = inf(n, 1); nxt{k} = zeros(n, 1); fdv{k} = inf(n, 1);
            rowsA = (1:n)';
            if k == 1, rowsA = rowsA(a.dep == s); end
            if ismember(k + 1, cyc), rowsA = rowsA(a.arr(rowsA) == s); end
            live = isfinite(ctg{k + 1});
            for j = intersect(a.arr(rowsA), b.dep(live))'
                ia = rowsA(a.arr(rowsA) == j);
                ib = find(b.dep == j & live);
                dV = flybyMatrix(a.va(ia, :), b.vd(ib, :), p.planets(pl(k + 1)), p, opts.flybyTol);
                [best, bi] = min(opts.flybyWeight * dV + ctg{k + 1}(ib)', [], 2);
                ctg{k}(ia) = a.cost(ia) + best;
                nxt{k}(ia) = ib(bi);
                fdv{k}(ia) = dV(sub2ind(size(dV), (1:numel(ia))', bi(:)));
            end
        end
        for q = find(arcs{1}.dep == s & isfinite(ctg{1}))'
            path = q * ones(1, nLegs);
            for k = 1:nLegs - 1, path(k + 1) = nxt{k}(path(k)); end
            pick = @(field) arrayfun(@(k) arcs{k}.(field)(path(k)), 1:nLegs);
            dep = pick('dep');
            dates = [arrayfun(@(k) g{k}(dep(k)), 1:nLegs), g{end}(s)];
            fb = arrayfun(@(k) fdv{k}(path(k)), 1:nLegs - 1);
            t = find(isTransit);
            vT = reshape([arrayfun(@(k) norm(arcs{k}.vd(path(k), :)), t); ...
                          arrayfun(@(k) norm(arcs{k}.va(path(k), :)), t)], 1, []);
            cost = pick('cost');
            sols(end + 1, :) = {dates, pick('nrev'), pick('ncase'), vT, mean(vT), ...
                sum(cost(t)) / numel(vT), max(fb), sum(fb)}; %#ok<AGROW>
        end
    end
    tDP = toc;

    vars = {'dates', 'nrev', 'ncase', 'transitVinf', 'transitVinfMean', 'taxiMean', 'maxFlybyDV', 'sumFlybyDV'};
    res.solutions = cell2table(cell(0, numel(vars)), 'VariableNames', vars);
    if ~isempty(sols), res.solutions = sortrows(cell2table(sols, 'VariableNames', vars), 'taxiMean'); end
    res.itinerary = itin; res.families = families; res.planets = pl;
    res.cycleNodes = cyc; res.isTransit = isTransit;
    res.grids = g; res.arcs = arcs; res.opts = opts;
    fprintf('%s: %d solutions (Lambert %.0f s, DP %.0f s)\n', itin, height(res.solutions), tLambert, tDP);
end


function arcs = legArcs(pDep, pArr, gd, ga, tofLim, vmax, maxRevs, p)
% Lambert arcs between two date grids, in the TOF and v_inf limits.
    [Rd, Vd] = states(pDep, gd); [Ra, Va] = states(pArr, ga);
    parts = cell(numel(gd), 1);
    parfor i = 1:numel(gd)
        tof = ga - gd(i);
        rows = zeros(0, 10);
        for j = find(tof >= tofLim(1) & tof <= tofLim(2))
            C = lambertArcs(Rd(i, :), Ra(j, :), tof(j) * 86400, p.muSun, maxRevs);
            for m = 1:numel(C)
                c = C(m);
                vd = c.v1 - Vd(i, :); va = c.v2 - Va(j, :);
                if all([norm(vd), norm(va)] <= vmax & [norm(vd), norm(va)] >= p.minVinf)
                    rows(end + 1, :) = [i, j, c.nrev, c.ncase, vd, va]; %#ok<AGROW>
                end
            end
        end
        parts{i} = rows;
    end
    A = [zeros(0, 10); vertcat(parts{:})];
    arcs = struct('dep', A(:, 1), 'arr', A(:, 2), 'nrev', A(:, 3), 'ncase', A(:, 4), ...
                  'vd', A(:, 5:7), 'va', A(:, 8:10));
end


function [R, V] = states(id, jd)
    R = zeros(numel(jd), 3); V = R;
    for i = 1:numel(jd), [R(i, :), V(i, :)] = planetState(id, jd(i)); end
end


function dV = flybyMatrix(vin, vout, pl, p, tol)
% Flyby dV (as in flyby.m) for all pairs of incoming and outgoing v_inf.
% The value is Inf if the flyby is outside the altitude limits or dV > TOL.
    mu = pl.mu;
    rmin = pl.radius + p.minAltitude; rmax = pl.radius + p.maxAltitude;
    vi = vecnorm(vin, 2, 2); vo = vecnorm(vout, 2, 2)';
    delta = acos(min(1, max(-1, (vin * vout') ./ (vi * vo))));
    turn = @(r, a, b) asin(1 ./ (1 + r .* a.^2 / mu)) + asin(1 ./ (1 + r .* b.^2 / mu));
    % dV increases with rp, thus dV at rmin is a lower limit
    ok = delta <= turn(rmin, vi, vo) & delta >= turn(rmax, vi, vo) & ...
         abs(sqrt(vo.^2 + 2 * mu / rmin) - sqrt(vi.^2 + 2 * mu / rmin)) <= tol;
    dV = inf(size(ok));
    idx = find(ok(:));
    if isempty(idx), return, end
    [ia, ib] = ind2sub(size(ok), idx);
    col = @(x) reshape(x, [], 1);
    a = col(vi(ia)); b = col(vo(ib)); d = col(delta(idx));
    lo = log(rmin) + 0 * idx; hi = log(rmax) + 0 * idx;
    for k = 1:40
        mid = (lo + hi) / 2;
        big = turn(exp(mid), a, b) > d;
        lo(big) = mid(big); hi(~big) = mid(~big);
    end
    r = exp((lo + hi) / 2);
    v = abs(sqrt(b.^2 + 2 * mu ./ r) - sqrt(a.^2 + 2 * mu ./ r));
    v(v > tol) = Inf;
    dV(idx) = v;
end

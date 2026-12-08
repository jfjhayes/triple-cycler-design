function [cost, info] = evaluateCycler(t0, relDates, flybyPlanets, p)
% Cost (km/s) of one cycle: start planet, flybys, start planet at t0 + p.cyclePeriod.
% relDates: days between consecutive encounters. The cost is the mean transit
% taxi dV plus penalties. Each leg uses the best Lambert arc, found by dynamic
% programming around the cycle.

    planets = [p.startPlanet, round(flybyPlanets(:)'), p.startPlanet];
    dates = [t0, t0 + cumsum(relDates(:)'), t0 + p.cyclePeriod];
    n = numel(planets) - 1;
    tof = diff(dates);
    isTransit = transitLegs(planets, p);
    nT = nnz(isTransit);
    pen = p.timingWeight * sum(max(0, p.minLegTOF - tof(tof > 0))) + (nT == 0) * p.noTransitCost;

    R = zeros(n + 1, 3); V = R;
    for k = 1:n + 1, [R(k, :), V(k, :)] = planetState(planets(k), dates(k)); end
    arcs = cell(1, n);
    for k = 1:n
        arcs{k} = struct('nrev', {}, 'ncase', {}, 'v1', {}, 'v2', {});
        if tof(k) > 0, arcs{k} = lambertArcs(R(k, :), R(k + 1, :), tof(k) * 86400, p.muSun, p.maxRevs); end
    end
    failed = cellfun(@isempty, arcs);
    if any(failed)
        cost = p.failCost + p.failLegCost * nnz(failed) + pen;
        info = struct('planets', planets, 'dates', dates, 'isFeasible', false, 'isFeasibleOpenCycle', false);
        return
    end

    % Leg cost: share of the mean taxi dV, plus the v_inf floor penalty
    legCost = cell(1, n);
    for k = 1:n
        vd = arrayfun(@(a) norm(a.v1 - V(k, :)), arcs{k});
        va = arrayfun(@(a) norm(a.v2 - V(k + 1, :)), arcs{k});
        legCost{k} = p.minVinfWeight * (max(0, p.minVinf - vd) + max(0, p.minVinf - va));
        if isTransit(k)
            legCost{k} = legCost{k} + (taxiDeltaV(vd, planets(k), p) + taxiDeltaV(va, planets(k + 1), p)) / (2 * nT);
        end
    end
    trans = cell(1, n);
    for k = 1:n - 1, trans{k} = flybyCost(arcs{k}, arcs{k + 1}, V(k + 1, :), V(k + 1, :), planets(k + 1), p); end
    trans{n} = zeros(numel(arcs{n}), numel(arcs{1}));
    if p.closeCycle, trans{n} = flybyCost(arcs{n}, arcs{1}, V(end, :), V(1, :), planets(1), p); end

    % Fix the first arc, go forward, then close the loop
    best = Inf;
    for f = 1:numel(arcs{1})
        acc = Inf(1, numel(arcs{1})); acc(f) = legCost{1}(f);
        back = cell(1, n);
        for k = 2:n
            [m, back{k}] = min(acc(:) + trans{k - 1}, [], 1);
            acc = m + legCost{k};
        end
        [total, last] = min(acc(:) + trans{n}(:, f));
        if total < best
            best = total;
            path = [zeros(1, n - 1), last];
            for k = n:-1:2, path(k - 1) = back{k}(path(k)); end
        end
    end
    cost = best + pen;
    if nargout > 1, info = describe(path, arcs, planets, dates, R, V, isTransit, pen, p); end
end


function isTransit = transitLegs(planets, p)
    dep = planets(1:end - 1); arr = planets(2:end);
    isTransit = (dep == 3 & arr == 4) | (dep == 4 & arr == 3);
    if strcmp(p.transitDirection, 'directional'), isTransit = isTransit & dep == p.startPlanet; end
end


function C = flybyCost(in, out, wIn, wOut, id, p)
    C = zeros(numel(in), numel(out));
    for a = 1:numel(in)
        for b = 1:numel(out)
            fb = flyby(in(a).v2 - wIn, out(b).v1 - wOut, id, p);
            C(a, b) = p.flybyWeight * (fb.dV + fb.turnErrorDV);
        end
    end
end


function info = describe(path, arcs, planets, dates, R, V, isTransit, pen, p)
    n = numel(path);
    for k = n:-1:1
        a = arcs{k}(path(k));
        legs(k) = struct('depPlanet', planets(k), 'arrPlanet', planets(k + 1), 'depJD', dates(k), ...
            'tofDays', dates(k + 1) - dates(k), 'isTransit', isTransit(k), 'nrev', a.nrev, 'ncase', a.ncase, ...
            'r1', R(k, :), 'v1', a.v1, 'vInfDep', a.v1 - V(k, :), 'vInfArr', a.v2 - V(k + 1, :));
    end
    for k = n:-1:1
        out = legs(mod(k, n) + 1).vInfDep;
        fb(k) = flyby(legs(k).vInfArr, out, planets(k + 1), p);
    end
    vd = vecnorm(cat(1, legs.vInfDep), 2, 2)'; va = vecnorm(cat(1, legs.vInfArr), 2, 2)';
    t = find(isTransit);
    info.legs = legs; info.flybys = fb; info.planets = planets; info.dates = dates;
    info.transitVinfMean = mean([vd(t), va(t)]);
    info.maxFlybyDV = max([fb.dV]);
    okBase = pen == 0 && min([vd, va]) >= p.minVinf;
    info.isFeasibleOpenCycle = okBase && all([fb(1:end - 1).feasible]);
    info.isFeasible = info.isFeasibleOpenCycle && (~p.closeCycle || fb(end).feasible);
end

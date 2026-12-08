function out = refineDSM(res, row, opts)
% Optimise broadSearch solution ROW with one deep-space manoeuvre (DSM) per leg.
% The variables are the start date, the free encounter dates, and for each leg
% the departure v_inf and the DSM time fraction eta. Each leg is a Kepler arc to
% the DSM, then a Lambert arc to the next planet. Cycle boundaries stay at
% start + c * T. The objective is the total DSM and flyby dV (km/s).
% opts.flybyMode: 'powered' (flyby dV is in the cost) or 'ballistic' (|v_in| = |v_out|).
% opts.x0: start vector from an earlier run. If empty, use the Lambert arcs of ROW.
% opts.restarts: number of random restarts from the best solution.

    def = struct('flybyMode', 'powered', 'dateBox', 60, 'ephemeris', ephemerisModel(), ...
                 'x0', [], 'maxIter', 500, 'display', 'off', 'restarts', 0, 'seed', 1);
    if nargin < 3, opts = struct(); end
    for f = fieldnames(def)', if ~isfield(opts, f{1}), opts.(f{1}) = def.(f{1}); end, end
    ephemerisModel(opts.ephemeris);
    ballistic = strcmp(opts.flybyMode, 'ballistic');

    p = defineParams(); bo = res.opts;
    pl = res.planets; nN = numel(pl); nL = nN - 1;
    S = res.solutions(row, :);
    d0 = S.dates(:);
    cyc = res.cycleNodes;
    free = setdiff(1:nN, cyc);
    nD = 1 + numel(free);
    M = zeros(nN, nD); M(cyc, 1) = 1; M(sub2ind(size(M), free, 2:nD)) = 1;   % dates = d0 + M * x(1:nD)
    iV = @(k) nD + 4 * (k - 1) + (1:4);
    nX = nD + 4 * nL;

    x0 = opts.x0(:);
    if isempty(x0)
        x0 = zeros(nX, 1);
        for j = 1:nL
            [r1, w1] = planetState(pl(j), d0(j)); r2 = planetState(pl(j + 1), d0(j + 1));
            [~, ~, ~, ~, v1] = lambertMR(r1, r2, (d0(j + 1) - d0(j)) * 86400, p.muSun, 0, S.nrev(j), S.ncase(j), 0);
            x0(iV(j)) = [v1 - w1, 0.5];
        end
    end
    [nrev, ncase] = residualArcs(x0);

    lb = repmat([-bo.vmax * [1; 1; 1]; 0.05], nL, 1); ub = repmat([bo.vmax * [1; 1; 1]; 0.95], nL, 1);
    lb = [-opts.dateBox * ones(nD, 1); lb]; ub = [opts.dateBox * ones(nD, 1); ub];
    tofMin = bo.minTOF + 0 * res.isTransit'; tofMax = bo.maxTOF + 0 * res.isTransit';
    tofMin(res.isTransit) = bo.transitTOF(1); tofMax(res.isTransit) = bo.transitTOF(2);
    Dm = diff(eye(nN));
    A = [-Dm * M; Dm * M]; A(:, nX) = 0;
    b = [Dm * d0 - tofMin; tofMax - Dm * d0];

    fo = optimoptions('fmincon', 'Algorithm', 'sqp', 'Display', opts.display, ...
        'MaxIterations', opts.maxIter, 'MaxFunctionEvaluations', 1e5, ...
        'ConstraintTolerance', 1e-6, 'OptimalityTolerance', 1e-6, 'StepTolerance', 1e-10);
    lastX = []; lastE = [];
    e0 = evaluate(x0);
    [x, out.exitflag, arcs] = solve(x0);
    rng(opts.seed);
    for trial = 1:opts.restarts
        xs = x + [5 * randn(nD, 1); reshape([0.05 * randn(3, nL); 0.15 * randn(1, nL)], [], 1)];
        try, [xs, flag, arcsS] = solve(min(max(xs, lb), ub)); catch, continue, end
        if score(xs, arcsS) < score(x, arcs), [x, out.exitflag, arcs] = deal(xs, flag, arcsS); end
    end
    [nrev, ncase] = deal(arcs{:}); lastX = [];
    e = evaluate(x);
    [c, ceq] = cons(e);

    out.x = x; out.vd = e.vd; out.va = e.va; out.flybyMode = opts.flybyMode; out.ephemeris = opts.ephemeris;
    out.dsm = e.dsm; out.eta = e.eta; out.flybyDV = e.flybyDV;
    out.totalDV = sum(e.dsm) + sum(e.flybyDV);
    out.dvPerCycle = out.totalDV / (numel(cyc) - 1);
    out.startDV = sum(e0.dsm) + sum(e0.flybyDV);
    out.dates = e.dates'; out.vInfDep = vecnorm(e.vd, 2, 2)'; out.vInfArr = vecnorm(e.va, 2, 2)';
    out.transitVinf = reshape([out.vInfDep(res.isTransit); out.vInfArr(res.isTransit)], 1, []);
    out.maxConViol = max([0; c; abs(ceq); A * x - b]);
    out.flybys = [e.fb{:}];
    out.check = odeCheck(e);


    function [x, flag, arcs] = solve(x)
    % Run fmincon again from its end point while the cost decreases by more than 0.1 m/s.
        prev = Inf;
        for it = 1:4
            arcs0 = {nrev, ncase};
            [nrev, ncase] = residualArcs(x); lastX = [];
            try
                [xn, ~, fl] = fmincon(@(x) evaluate(x).cost, x, A, b, [], [], lb, ub, @(x) cons(evaluate(x)), fo);
                f = score(xn, {nrev, ncase});
            catch err
                if it == 1, rethrow(err), end
                [nrev, ncase] = deal(arcs0{:}); break
            end
            if f > prev - 1e-4, [nrev, ncase] = deal(arcs0{:}); break, end
            [x, flag, prev] = deal(xn, fl, f);
        end
        arcs = {nrev, ncase}; lastX = [];
    end


    function sc = score(x, arcs)
    % Cost with a large penalty on the constraint violation.
        [nrev, ncase] = deal(arcs{:}); lastX = [];
        [ci, ce] = cons(evaluate(x));
        sc = evaluate(x).cost + 1e6 * max([0; ci; abs(ce); A * x - b]);
    end


    function e = evaluate(x)
        if isequal(x, lastX), e = lastE; return, end
        e.dates = d0 + M * x(1:nD);
        e.R = zeros(nN, 3); e.V = e.R;
        for n = 1:nN, [e.R(n, :), e.V(n, :)] = planetState(pl(n), e.dates(n)); end
        e.vd = reshape(x(nD + (1:4 * nL)), 4, nL)';
        e.eta = e.vd(:, 4); e.vd = e.vd(:, 1:3);
        e.va = zeros(nL, 3); e.dsm = zeros(nL, 1); e.vdsm = e.va;
        e.flybyDV = zeros(nL - 1, 1); e.fb = cell(nL - 1, 1);
        e.ok = true; e.cost = 0;
        for k = 1:nL
            tof = (e.dates(k + 1) - e.dates(k)) * 86400;
            [rf, vf] = keplerUV(e.R(k, :), e.V(k, :) + e.vd(k, :), e.eta(k) * tof, p.muSun);
            [~, ~, ~, err, v1, v2] = lambertMR(rf, e.R(k + 1, :), (1 - e.eta(k)) * tof, p.muSun, 0, nrev(k), ncase(k), 0);
            if err || ~all(isfinite(v1)), e.ok = false; e.cost = Inf; break, end
            e.va(k, :) = v2 - e.V(k + 1, :);
            e.vdsm(k, :) = v1; e.dsm(k) = norm(v1 - vf);
            e.cost = e.cost + sqrt(e.dsm(k)^2 + 1e-8);
        end
        for n = 2:nN - 1
            if ~e.ok, break, end
            e.fb{n - 1} = flyby(e.va(n - 1, :), e.vd(n, :), pl(n), p);
            if ~ballistic
                e.flybyDV(n - 1) = e.fb{n - 1}.dV;
                e.cost = e.cost + sqrt(e.fb{n - 1}.dV^2 + 1e-8);
            end
        end
        lastX = x; lastE = e;
    end


    function [c, ceq] = cons(e)
        nf = nN - 2; nc = 4 * nf + 2 * nnz(res.isTransit);
        if ~e.ok, c = Inf(nc, 1); ceq = Inf(nf * ballistic, 1); return, end
        fb = [e.fb{:}];
        c = [[fb.delta] - [fb.deltaMax]; [fb.deltaMin] - [fb.delta]
             p.minVinf - min([fb.vInfIn], [fb.vInfOut]); max([fb.vInfIn], [fb.vInfOut]) - bo.vmax];
        t = res.isTransit;
        c = [c(:); vecnorm(e.vd(t, :), 2, 2) - bo.transitVmax; vecnorm(e.va(t, :), 2, 2) - bo.transitVmax];
        ceq = ([fb.vInfOut] - [fb.vInfIn])';
        if ~ballistic, ceq = []; end
    end


    function [nr, nc] = residualArcs(x)
    % For each leg, the Lambert arc (revolutions, branch) from the DSM that gives the smallest DSM.
        dates = d0 + M * x(1:nD);
        nr = zeros(nL, 1); nc = nr;
        for k = 1:nL
            xi = x(iV(k));
            [r1, w1] = planetState(pl(k), dates(k)); r2 = planetState(pl(k + 1), dates(k + 1));
            tof = (dates(k + 1) - dates(k)) * 86400;
            [rf, vf] = keplerUV(r1, w1 + xi(1:3)', xi(4) * tof, p.muSun);
            cand = lambertArcs(rf, r2, (1 - xi(4)) * tof, p.muSun, bo.maxRevs);
            [~, i] = min(arrayfun(@(a) norm(a.v1 - vf), cand));
            nr(k) = cand(i).nrev; nc(k) = cand(i).ncase;
        end
    end


    function chk = odeCheck(e)
    % Propagate each leg again with ode45 and the DSM. Give the miss at the arrival planet.
        o = odeset('RelTol', 1e-12, 'AbsTol', 1e-6);
        f2b = @(~, y) [y(4:6); -p.muSun * y(1:3) / norm(y(1:3))^3];
        chk.missKm = zeros(nL, 1); chk.vInfArrErr = chk.missKm;
        for k = 1:nL
            tof = (e.dates(k + 1) - e.dates(k)) * 86400;
            [~, y] = ode45(f2b, [0, e.eta(k) * tof], [e.R(k, :), e.V(k, :) + e.vd(k, :)]', o);
            [~, y] = ode45(f2b, [e.eta(k) * tof, tof], [y(end, 1:3), e.vdsm(k, :)]', o);
            chk.missKm(k) = norm(y(end, 1:3) - e.R(k + 1, :));
            chk.vInfArrErr(k) = norm(y(end, 4:6) - e.V(k + 1, :) - e.va(k, :));
        end
    end
end

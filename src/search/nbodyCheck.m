function nb = nbodyCheck(res, out, opts)
% Re-solve a refineDSM solution in full gravity: the Sun, the planets and the Moon from DE430.
% Multiple shooting with free states about every opts.maxSeg days and matching points opts.h
% days either side of each flyby periapsis. lsqnonlin closes the gaps, fmincon minimises
% the DSM (and powered-flyby) dV, then lsqnonlin closes the gaps that remain.
% Cycle boundaries stay at start + c * T.

    def = struct('nCycles', numel(res.cycleNodes) - 1, 'flybyMode', out.flybyMode, 'h', 4, ...
        'maxSeg', 40, 'dateBox', 30, 'workers', Inf, 'maxIter', [100 1000], 'tol', [1e-9 1e-6; 1e-11 1e-9], ...
        'algorithm', 'sqp', 'display', 'iter', 'check', false);
    if nargin < 3, opts = struct(); end
    for f = fieldnames(def)', if ~isfield(opts, f{1}), opts.(f{1}) = def.(f{1}); end, end
    L = layout(res, out, opts);
    eph = bodyTable(L.d0(1) - opts.dateBox - 10, L.d0(end) + opts.dateBox + 10);
    [C, L.workers] = workerData(eph, opts.workers); L.mu = flybyMu(eph, L.pl);
    cache = {[], [], []};

    x0 = initialGuess(L, out, eph);
    lb = -inf(L.nX, 1); ub = inf(L.nX, 1);
    lb(1:L.nD) = -opts.dateBox; ub(1:L.nD) = opts.dateBox;
    lb(L.iE) = 0.02; ub(L.iE) = 0.98;
    if opts.check, nb = struct('resid', @resid, 'objective', @objective, 'constraints', @constraints, 'x0', x0); return, end

    nb.start = summary(x0, 2);
    lo = optimoptions('lsqnonlin', 'Algorithm', 'levenberg-marquardt', 'SpecifyObjectiveGradient', true, ...
        'Display', opts.display, 'MaxIterations', opts.maxIter(1), 'FunctionTolerance', 1e-14, ...
        'StepTolerance', 1e-12, 'ScaleProblem', 'jacobian');
    tic; [x1, ~, ~, nb.exitflag1] = lsqnonlin(@(x) resid(x, 1), x0, lb, ub, lo); nb.time1 = toc;
    nb.phase1 = summary(x1, 2);

    fo = optimoptions('fmincon', 'Algorithm', opts.algorithm, 'Display', opts.display, ...
        'SpecifyObjectiveGradient', true, 'SpecifyConstraintGradient', true, ...
        'MaxIterations', opts.maxIter(2), 'ConstraintTolerance', 1e-7, 'StepTolerance', 1e-12);
    if strcmp(opts.algorithm, 'interior-point'), fo.HessianApproximation = 'lbfgs'; end
    tic; [x, ~, nb.exitflag2, info] = fmincon(@objective, x1, [], [], [], [], lb, ub, @constraints, fo); nb.time2 = toc;
    [x, ~, ~, nb.exitflag3] = lsqnonlin(@(x) resid(x, 2), x, lb, ub, lo);
    nb.final = summary(x, 2);
    nb.x = x; nb.firstOrderOpt = info.firstorderopt; nb.flybyMode = opts.flybyMode; nb.layout = L;
    nb.patchedDVPerCycle = (sum(out.dsm(1:L.nL)) + sum(out.flybyDV(1:L.nN - 2))) / opts.nCycles;


    function s = summary(x, phase)
        e = evaluate(x, phase); s.dates = (L.d0 + L.M * x(1:L.nD))';
        s.dsm = vecnorm(e.dsm, 2, 2)'; s.dvp = zeros(1, L.nN); s.dvp(L.iP > 0) = x(L.iP(L.iP > 0));
        s.dvPerCycle = (sum(s.dsm) + L.powered * sum(abs(s.dvp))) / opts.nCycles;
        s.maxMissKm = 1e6 * max([0; abs(e.d(e.isPos))]);
        s.maxVelMiss = 1000 * max([0; abs(e.d(~e.isPos))]);
        u = arrayfun(@(n) 1000 * norm(x(L.iU(n, :))), 1:L.nN);
        s.altitude = u - L.R;
        s.vInf = arrayfun(@(n) sqrt(max(0, norm(x(L.iW(n, :)))^2 - 2 * L.mu(n) / u(n))), 1:L.nN);
    end


    function [r, J] = resid(x, phase)
        e = evaluate(x, phase); [o, go] = ortho(x);
        r = [e.d; o]; J = [e.J; go'];
    end


    function [f, g] = objective(x)
        e = evaluate(x, 2);
        s = sqrt(sum(e.dsm.^2, 2) + 1e-8);
        f = sum(s); g = sparse(L.nX, 1);
        for k = 1:L.nL, g = g + (e.dsm(k, :) / s(k) * e.Jd{k})'; end
        if L.powered
            i = L.iP(L.iP > 0); q = x(i); sq = sqrt(q.^2 + 1e-8);
            f = f + sum(sq); g(i) = g(i) + q ./ sq;
        end
        g = full(g);
    end


    function [c, ceq, gc, gceq] = constraints(x)
        e = evaluate(x, 2); [o, go] = ortho(x);
        c = zeros(2 * L.nN, 1); gc = sparse(L.nX, 2 * L.nN);
        for n = 1:L.nN
            u = x(L.iU(n, :)); nu = norm(u);
            c(2 * n - [1 0]) = [(L.R(n) + L.alt(1)) / 1000 - nu; nu - (L.R(n) + L.alt(2)) / 1000];
            gc(L.iU(n, :), 2 * n - [1 0]) = [-u, u] / nu;
        end
        ceq = [e.d; o]; gceq = [e.J', go];
    end


    function [o, go] = ortho(x)
    % The periapsis position is normal to the periapsis velocity.
        o = zeros(L.nN, 1); go = sparse(L.nX, L.nN);
        for n = 1:L.nN
            u = x(L.iU(n, :)); w = x(L.iW(n, :)); nu = norm(u); nw = norm(w);
            o(n) = u' * w / (nu * nw);
            go(L.iU(n, :), n) = w / (nu * nw) - o(n) * u / nu^2;
            go(L.iW(n, :), n) = u / (nu * nw) - o(n) * w / nw^2;
        end
    end


    function e = evaluate(x, phase)
        if isequal(x, cache{1}) && isequal(phase, cache{2}), e = cache{3}; return, end
        e = shoot(L, C, x, opts.tol(phase, :));
        cache = {x, phase, e};
    end
end


function L = layout(res, out, opts)
% Variables, free states (anchors) and matching points.
    p = defineParams();
    cyc = res.cycleNodes(1:opts.nCycles + 1); nN = cyc(end); nL = nN - 1;
    L.pl = res.planets(1:nN); L.d0 = out.dates(1:nN)'; L.nN = nN; L.nL = nL; L.h = opts.h;
    L.R = arrayfun(@(i) p.planets(i).radius, L.pl);
    L.alt = [p.minAltitude, p.maxAltitude]; L.muSun = p.muSun;
    L.powered = strcmp(opts.flybyMode, 'powered');
    free = setdiff(1:nN, cyc); L.nD = 1 + numel(free);
    L.M = zeros(nN, L.nD); L.M(cyc, 1) = 1; L.M(sub2ind(size(L.M), free, 2:L.nD)) = 1;
    L.iU = L.nD + 6 * (0:nN - 1)' + (1:3); L.iW = L.iU + 3;
    c = L.nD + 6 * nN;
    L.iP = zeros(1, nN);
    if L.powered, L.iP(2:nN - 1) = c + (1:nN - 2); c = c + nN - 2; end
    L.iE = c + (1:nL)'; c = c + nL;

    a = L.d0(1:nL) + L.h; b = L.d0(2:nN) - L.h;
    tD = L.d0(1:nL) + reshape(out.eta(1:nL), [], 1) .* diff(L.d0);
    L.eta0 = min(0.95, max(0.05, (tD - a) ./ (b - a)));
    an = zeros(0, 5); ma = zeros(0, 4); nF = 0;     % anchor: kind leg idx c0 c1; match: left right side leg
    for k = 1:nL
        nA = max(1, ceil(L.eta0(k) * (b(k) - a(k)) / opts.maxSeg));
        nB = max(1, ceil((1 - L.eta0(k)) * (b(k) - a(k)) / opts.maxSeg));
        cs = [zeros(nA, 1), (0:nA - 1)' / nA; (1:nB)' / nB, 1 - (1:nB)' / nB];
        first = size(an, 1) + 1;
        an = [an; 1, 0, k, 0, 0; [3 * ones(nA + nB, 1), k * ones(nA + nB, 1), nF + (1:nA + nB)', cs]; 2, 0, k + 1, 0, 0]; %#ok<AGROW>
        nF = nF + nA + nB;
        side = [2 * ones(nA, 1); 0; 2 * ones(nB - 1, 1); 1];
        ma = [ma; first + (0:nA + nB)', first + (1:nA + nB + 1)', side, k * ones(nA + nB + 1, 1)]; %#ok<AGROW>
    end
    L.an = an; L.ma = ma; L.nF = nF;
    L.iF = c + 6 * (0:nF - 1)' + (1:6);
    L.nX = c + 6 * nF;
    L.zs = [1e6; 1e6; 1e6; 1; 1; 1];        % free state: position in Gm, velocity in km/s
end


function e = shoot(L, C, x, tol)
% Gaps at the matching points (scaled like the free states), DSMs, and their sparse Jacobians.
    t = L.d0 + L.M * x(1:L.nD);
    nA = size(L.an, 1); X = zeros(6, nA); dX = cell(nA, 1); tau = zeros(nA, 1); dtau = cell(nA, 1);
    for i = 1:nA
        [tau(i), dtau{i}] = timeOf(L, x, t, L.an(i, :));
        [X(:, i), dX{i}] = anchorState(L, x, t, i);
    end
    nM = size(L.ma, 1); tm = zeros(nM, 1); dtm = cell(nM, 1);
    jobs = zeros(0, 3);                     % anchor, match, side
    for m = 1:nM
        s = L.ma(m, 3);
        if s == 0, [tm(m), dtm{m}] = timeOf(L, x, t, [3, L.ma(m, 4), 0, 0, 1]);
        else, tm(m) = tau(L.ma(m, s)); dtm{m} = dtau{L.ma(m, s)}; end
        for j = 1:2, if s ~= j, jobs(end + 1, :) = [L.ma(m, j), m, j]; end, end %#ok<AGROW>
    end
    nJ = size(jobs, 1); Y = zeros(6, nJ); Phi = zeros(6, 6, nJ); F0 = Y; F1 = Y;
    X0 = X(:, jobs(:, 1)); T0 = tau(jobs(:, 1)); T1 = tm(jobs(:, 2));
    parfor (j = 1:nJ, L.workers)
        [y, ph, f0, f1] = propagate(C.Value, T0(j), X0(:, j), T1(j), tol);
        Y(:, j) = y; Phi(:, :, j) = ph; F0(:, j) = f0; F1(:, j) = f1;
    end

    e.dsm = zeros(L.nL, 3); e.Jd = cell(L.nL, 1); d = cell(nM, 1); J = d; pos = d;
    for m = 1:nM
        y = cell(1, 2); Jy = y;
        for j = 1:2
            i = L.ma(m, j); q = find(jobs(:, 2) == m & jobs(:, 3) == j);
            if isempty(q), y{j} = X(:, i); Jy{j} = dX{i}; continue, end
            y{j} = Y(:, q); Jy{j} = Phi(:, :, q) * (dX{i} - F0(:, q) * dtau{i}) + F1(:, q) * dtm{m};
        end
        r = 1:6 - 3 * (L.ma(m, 3) == 0);
        d{m} = (y{1}(r) - y{2}(r)) ./ L.zs(r); J{m} = diag(1 ./ L.zs(r)) * (Jy{1}(r, :) - Jy{2}(r, :));
        pos{m} = r' <= 3;
        if L.ma(m, 3) == 0
            k = L.ma(m, 4); e.dsm(k, :) = (y{2}(4:6) - y{1}(4:6))'; e.Jd{k} = Jy{2}(4:6, :) - Jy{1}(4:6, :);
        end
    end
    e.d = vertcat(d{:}); e.J = sparse(vertcat(J{:})); e.isPos = vertcat(pos{:});
end


function [tau, g] = timeOf(L, x, t, an)
% Time of an anchor or matching point and its gradient. A free state is at fraction
% c0 + c1 * eta between h days after one periapsis and h days before the next.
    g = sparse(1, L.nX);
    if an(1) < 3, tau = t(an(3)); g(1:L.nD) = L.M(an(3), :); return, end
    k = an(2); a = t(k) + L.h; b = t(k + 1) - L.h; lam = an(4) + an(5) * x(L.iE(k));
    tau = a + lam * (b - a);
    g(1:L.nD) = (1 - lam) * L.M(k, :) + lam * L.M(k + 1, :);
    g(L.iE(k)) = an(5) * (b - a);
end


function [X, dX] = anchorState(L, x, t, i)
% Heliocentric state of anchor I (km, km/s) and its gradient. Kind 1 or 2 is a periapsis
% (1 leaves it with the powered-flyby dV), kind 3 is a free state.
    dX = sparse(6, L.nX); an = L.an(i, :);
    if an(1) == 3
        z = L.iF(an(3), :); X = L.zs .* x(z); dX(:, z) = diag(L.zs); return
    end
    n = an(3); [Rp, Vp] = de430State(L.pl(n), t(n));
    [~, Va] = de430State(L.pl(n), t(n) - 0.01); [~, Vb] = de430State(L.pl(n), t(n) + 0.01);
    u = x(L.iU(n, :)); w = x(L.iW(n, :)); nw = norm(w); dvp = 0;
    if an(1) == 1 && L.iP(n), dvp = x(L.iP(n)); dX(4:6, L.iP(n)) = w / nw; end
    X = [Rp' + 1000 * u; Vp' + w * (1 + dvp / nw)];
    dX(:, 1:L.nD) = 86400 * [Vp'; (Vb - Va)' / 1728] * L.M(n, :);
    dX(1:3, L.iU(n, :)) = 1000 * eye(3);
    dX(4:6, L.iW(n, :)) = eye(3) + dvp * (eye(3) / nw - (w * w') / nw^3);
end


function x0 = initialGuess(L, out, eph)
% Periapses from the patched-conic flybys. Free states on the patched-conic legs, except
% the states next to a periapsis, which come from the full-gravity flyby.
    x0 = zeros(L.nX, 1); x0(L.iE) = L.eta0; mu = flybyMu(eph, L.pl);
    for n = 1:L.nN
        vin = []; vout = []; rp = L.R(n) + 5000;
        if n > 1, vin = out.va(n - 1, :); end
        if n < L.nN, vout = out.vd(n, :); end
        if n > 1 && n < L.nN, rp = L.R(n) + out.flybys(n - 1).altitude; end
        [u, w, dvp] = periapsis(vin, vout, mu(n), rp);
        x0([L.iU(n, :), L.iW(n, :)]) = [u / 1000, w];
        if L.iP(n), x0(L.iP(n)) = dvp; end
    end
    t = L.d0;
    for i = find(L.an(:, 1) == 3)'
        an = L.an(i, :); k = an(2);
        tau = timeOf(L, x0, t, an); lam = an(4) + an(5) * L.eta0(k);
        if lam <= L.eta0(k), n = k; v = out.vd(k, :); else, n = k + 1; v = out.va(k, :); end
        [Rp, Vp] = de430State(L.pl(n), t(n));
        [r, vv] = keplerUV(Rp, Vp + v, (tau - t(n)) * 86400, L.muSun);
        x0(L.iF(an(3), :)) = [r, vv] ./ L.zs';
    end
    for m = find(L.ma(:, 3) > 0)'
        s = L.ma(m, 3); i = L.ma(m, s); j = L.ma(m, 3 - s);
        if L.an(j, 1) == 3, continue, end
        X = anchorState(L, x0, t, j);
        y = propagate(eph, timeOf(L, x0, t, L.an(j, :)), X, timeOf(L, x0, t, L.an(i, :)), [1e-10 1e-8]);
        x0(L.iF(L.an(i, 3), :)) = y ./ L.zs;
    end
end


function [C, nW] = workerData(eph, workers)
    nW = 0; C = struct('Value', eph);
    if workers == 0, return, end
    pool = gcp('nocreate');
    if isempty(pool), pool = parpool('Processes', min(workers, parcluster('Processes').NumWorkers)); end
    nW = pool.NumWorkers; C = parallel.pool.Constant(eph);
end


function mu = flybyMu(eph, pl)
    mu = arrayfun(@(i) eph.mu(eph.ids == i), pl);
end


function [u, w, dvp] = periapsis(vin, vout, mu, rp)
% Periapsis state of the hyperbola from VIN to VOUT. If one is empty, make a turn at RP.
    turn = @(v) 2 * asin(1 / (1 + rp * (v * v') / mu));
    if isempty(vin), h = unit(cross(vout, [0 0 1])); vin = rot(vout, h, -turn(vout)); end
    if isempty(vout), h = unit(cross(vin, [0 0 1])); vout = rot(vin, h, turn(vin)); end
    h = unit(cross(vin, vout));
    vhat = rot(unit(vin), h, turn(vin) / 2);
    u = rp * cross(vhat, h);
    w = sqrt(vin * vin' + 2 * mu / rp) * vhat;
    dvp = sqrt(vout * vout' + 2 * mu / rp) - norm(w);
end


function v = rot(v, h, a)
    v = v * cos(a) + cross(h, v) * sin(a) + h * (h * v') * (1 - cos(a));
end


function u = unit(v)
    u = v / norm(v);
end


function eph = bodyTable(jd1, jd2)
% DE430 positions and velocities of the perturbing bodies on a 0.5-day grid (Hermite interpolation).
    eph.ids = [1 2 3 10 4 5 6 7 8];
    eph.mu = [22031.78 324858.592 398600.435436 4902.800066 42828.375214 126712764.8 ...
              37940585.2 5794548.6 6836527.10058]';
    eph.muSun = 132712440041.9394;
    eph.h = 0.5; eph.t0 = jd1;
    t = jd1:eph.h:jd2 + eph.h;
    nb = numel(eph.ids);
    eph.P = zeros(numel(t), 3 * nb); eph.V = eph.P;
    for j = 1:nb
        for i = 1:numel(t)
            [r, v] = de430State(eph.ids(j), t(i));
            eph.P(i, 3 * j - 2:3 * j) = r; eph.V(i, 3 * j - 2:3 * j) = 86400 * v;
        end
    end
end


function P = bodies(eph, jd)
    s = (jd - eph.t0) / eph.h; i = floor(s) + 1; s = s - i + 1;
    b = [2 * s^3 - 3 * s^2 + 1, (s^3 - 2 * s^2 + s) * eph.h, -2 * s^3 + 3 * s^2, (s^3 - s^2) * eph.h];
    P = reshape(b * [eph.P(i, :); eph.V(i, :); eph.P(i + 1, :); eph.V(i + 1, :)], 3, [])';
end


function f = accel(eph, jd, X)
% Time derivative of the state (km/s, km/s^2) in the heliocentric frame.
    r = X(1:3)'; P = bodies(eph, jd); D = P - r;
    a = -eph.muSun * r / norm(r)^3 + sum(eph.mu .* (D ./ vecnorm(D, 2, 2).^3 - P ./ vecnorm(P, 2, 2).^3), 1);
    f = [X(4:6); a'];
end


function [X, Phi, f0, f1] = propagate(eph, jd0, X0, jd1, tol)
% State and state transition matrix at JD1. F0 and F1 are the state derivatives per day.
    o = odeset('RelTol', tol(1), 'AbsTol', tol(2));
    [~, y] = ode113(@rhs, [0, (jd1 - jd0) * 86400], [X0; reshape(eye(6), [], 1)], o);
    X = y(end, 1:6)'; Phi = reshape(y(end, 7:42), 6, 6);
    f0 = 86400 * accel(eph, jd0, X0); f1 = 86400 * accel(eph, jd1, X);

    function dy = rhs(tau, y)
        jd = jd0 + tau / 86400;
        r = y(1:3)'; P = bodies(eph, jd); D = P - r; dn = vecnorm(D, 2, 2);
        a = -eph.muSun * r / norm(r)^3 + sum(eph.mu .* (D ./ dn.^3 - P ./ vecnorm(P, 2, 2).^3), 1);
        G = -(eph.muSun / norm(r)^3 + sum(eph.mu ./ dn.^3)) * eye(3) ...
            + 3 * (eph.muSun * (r' * r) / norm(r)^5 + D' * (eph.mu ./ dn.^5 .* D));
        Phi = reshape(y(7:42), 6, 6);
        dy = [y(4:6); a'; reshape([Phi(4:6, :); G * Phi(1:3, :)], [], 1)];
    end
end

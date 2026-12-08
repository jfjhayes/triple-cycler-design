%% Refine the GA result with fmincon. The planet sequence does not change.
p = defineParams();
nF = p.maxFlybys;
g = load(repoPath('results', sprintf('ga_result_%s.mat', p.direction)), 'best');
planets = round(g.best(nF + 2:end));
x0 = g.best(1:nF + 1);
f = @(x) evaluateCycler(x(1), x(2:end), planets, p);

% Dates move by 30 days or less. The last flyby is minLegTOF or more before the cycle ends.
lb = [x0(1) - 30, max(p.minLegTOF, x0(2:end) - 30)];
ub = x0 + 30;
opts = optimoptions('fmincon', 'Algorithm', 'sqp', 'Display', 'iter', ...
    'MaxFunctionEvaluations', 1e5, 'StepTolerance', 1e-10);
x = fmincon(f, x0, [0, ones(1, nF)], p.cyclePeriod - p.minLegTOF, [], [], lb, ub, [], opts);

[cost, info] = f(x);
fprintf('Cost %.4f km/s (was %.4f), feasible %d (open cycle %d)\n', ...
    cost, f(x0), info.isFeasible, info.isFeasibleOpenCycle);
refined = struct('t0', x(1), 'relDates', x(2:end), 'planets', planets, 'cost', cost, 'info', info);
save(repoPath('results', sprintf('refined_solution_%s.mat', p.direction)), 'refined', 'p');

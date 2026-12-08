%% Plot the saved GA solution: XY and XZ planes, and range from the Sun
p = defineParams();
sol = loadCyclerSolution(p);
[cost, info] = evaluateCycler(sol.t0, sol.relDates, sol.planets, p);
fprintf('Cost %.4f km/s, feasible %d\n', cost, info.isFeasible);

style = {'', 'g-', 'b-', 'r-'};
t = linspace(info.dates(1), info.dates(end), 1000);
orbit = cell(1, 4);
for id = 2:4
    orbit{id} = cell2mat(arrayfun(@(jd) planetState(id, jd), t', 'UniformOutput', false)) / p.AU;
end
path = []; pathJD = [];
for leg = info.legs
    s = linspace(0, leg.tofDays * 86400, 500);
    r = cell2mat(arrayfun(@(dt) keplerUV(leg.r1, leg.v1, dt, p.muSun), s', 'UniformOutput', false));
    path = [path; r / p.AU]; pathJD = [pathJD; leg.depJD + s' / 86400]; %#ok<AGROW>
end
node = cell2mat(arrayfun(@(k) planetState(info.planets(k), info.dates(k)), (1:numel(info.dates))', ...
    'UniformOutput', false)) / p.AU;

for v = struct('name', {'xy', 'xz'}, 'ax', {[1 2], [1 3]}, 'label', {'$Y$ [AU]', '$Z$ [AU]'})
    figure('Theme', 'light'); hold on; grid on; axis equal
    plot(0, 0, 'yo', 'MarkerFaceColor', 'y', 'DisplayName', 'Sun');
    for id = unique(info.planets)
        plot(orbit{id}(:, v.ax(1)), orbit{id}(:, v.ax(2)), style{id}, 'DisplayName', p.planets(id).name);
    end
    plot(path(:, v.ax(1)), path(:, v.ax(2)), 'k-', 'DisplayName', 'Cycler');
    plot(node(:, v.ax(1)), node(:, v.ax(2)), 'ko', 'MarkerFaceColor', 'k', 'DisplayName', 'Encounters');
    xlabel('$X$ [AU]', 'Interpreter', 'latex'); ylabel(v.label, 'Interpreter', 'latex');
    legend('Location', 'northeastoutside');
    exportgraphics(gcf, repoPath('results', sprintf('%s_%s.pdf', p.direction, v.name)));
end

figure('Theme', 'light'); hold on; grid on
plot(datetime(pathJD, 'ConvertFrom', 'juliandate'), vecnorm(path, 2, 2), 'k-', 'DisplayName', 'Cycler');
for id = 2:4
    plot(datetime(t, 'ConvertFrom', 'juliandate'), vecnorm(orbit{id}, 2, 2), style{id}, ...
        'DisplayName', p.planets(id).name);
end
set(gca, 'YScale', 'log'); ylabel('Range from Sun [AU]'); legend('Location', 'northeast');
exportgraphics(gcf, repoPath('results', sprintf('%s_range.pdf', p.direction)));

%% Animated GIFs of the best one-synodic cyclers
% Uses the three-cycle results of sweepOneSynodic (results/analytic/sweep/refined.mat).
% Writes to results/anim: the best cycler over three cycles, a gallery of the best
% of each family, and the best cycler in the frame that turns with the Earth.
ephemerisModel('analytic');
best = bestPerFamily(load(repoPath('results', 'analytic', 'sweep', 'refined.mat')), 3);
save(repoPath('results', 'analytic', 'bestOneSynodic.mat'), 'best');
folder = repoPath('results', 'anim');
if ~isfolder(folder), mkdir(folder); end
name = @(s) fullfile(folder, [best(1).name s '.gif']);
animateCycler(best(1), name(''), 14);
animateGallery(best, fullfile(folder, 'gallery.gif'), 12);
animateRotating(best(1), name('_rotating'), 14);


function best = bestPerFamily(S, nCycles)
% Valid solution with the smallest dV per cycle in each family, sorted by that dV.
    names = {}; list = {};
    for t = 1:size(S.tasks, 1)
        o = S.outs{t};
        if isempty(o) || S.tasks{t, 3} ~= nCycles || o.maxConViol > 1e-4 || max(o.check.missKm) > 1, continue, end
        i = find(strcmp(names, S.tasks{t, 1}));
        if ~isempty(i) && list{i}.dvPerCycle <= o.dvPerCycle, continue, end
        if isempty(i), i = numel(list) + 1; end
        r = S.tasks{t, 4}; names{i} = S.tasks{t, 1}; %#ok<AGROW>
        list{i} = struct('name', names{i}, 'row', S.tasks{t, 5}, 'planets', r.planets(:)', ...
            'cycleNodes', r.cycleNodes(:)', 'dates', o.dates(:)', 'vd', o.vd, 'va', o.va, 'eta', o.eta(:)', ...
            'dsm', o.dsm(:)', 'flybyDV', o.flybyDV(:)', 'dvPerCycle', o.dvPerCycle, 'flybyMode', o.flybyMode); %#ok<AGROW>
    end
    best = [list{:}];
    [~, k] = sort([best.dvPerCycle]); best = best(k);
end


function animateCycler(b, file, step)
% One cycler over all its cycles, with the planets, the encounters and the DSMs.
    [fig, ax] = canvas(720, 720); lim(ax, 1.9);
    drawOrbits(ax, b.planets);
    jd = b.dates(1):step:b.dates(end); P = craftPath(b, b.dates(1):b.dates(end));
    [evT, evXY, evDV, evPl] = events(b);
    h = craftHandles(ax);
    hp = planetHandles(ax, b.planets);
    hfb = scatter(ax, nan, nan, 1, 'o', 'LineWidth', 1.2);
    hdsm = scatter(ax, nan, nan, 1, 'd', 'filled', 'MarkerFaceColor', [1 .3 .85], 'MarkerFaceAlpha', .8);
    text(ax, 1.85, -1.8, {'rings: flybys', 'diamonds: DSMs', 'size \propto \DeltaV'}, 'Color', [.7 .7 .7], ...
        'FontSize', 11, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
    title(ax, sprintf('%s cycler, %.0f m/s per cycle', b.name, 1000 * b.dvPerCycle), 'Color', 'w', 'FontSize', 15);
    txt = text(ax, -1.85, -1.8, '', 'Color', [.8 .8 .8], 'FontSize', 12, 'VerticalAlignment', 'bottom');
    for f = 1:numel(jd)
        n = round(jd(f) - b.dates(1)) + 1;
        setTrail(h, P(1:n, :), 150);
        setPlanets(hp, b.planets, jd(f));
        on = evT <= jd(f); fb = on & evPl > 0; ds = on & evPl == 0;
        set(hfb, 'XData', evXY(fb, 1), 'YData', evXY(fb, 2), 'SizeData', 30 + 4 * evDV(fb), 'CData', evColour(evPl(fb)));
        set(hdsm, 'XData', evXY(ds, 1), 'YData', evXY(ds, 2), 'SizeData', 15 + 4 * evDV(ds));
        cyc = min(numel(b.cycleNodes) - 1, sum(jd(f) >= b.dates(b.cycleNodes)));
        set(txt, 'String', sprintf('%s   cycle %d\n\\DeltaV so far: %.0f m/s', ...
            datestr(datetime(jd(f), 'ConvertFrom', 'juliandate'), 'mmm yyyy'), cyc, sum(evDV(on))));
        gifFrame(fig, file, f, numel(jd), 0.05, 540);
    end
    close(fig);
end


function animateGallery(best, file, step)
% All families side by side, each over its first cycle.
    fig = figure('Visible', 'off', 'Color', 'k', 'Position', [0 0 1280 680]);
    tl = tiledlayout(fig, 2, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
    T = 2335.5; nB = numel(best);
    for i = 1:nB
        b = best(i); ax(i) = nexttile(tl); styleAxes(ax(i)); lim(ax(i), 2.2); %#ok<AGROW>
        drawOrbits(ax(i), b.planets);
        P{i} = craftPath(b, b.dates(1):b.dates(1) + T); %#ok<AGROW>
        h(i) = craftHandles(ax(i)); hp{i} = planetHandles(ax(i), b.planets); %#ok<AGROW>
        title(ax(i), sprintf('%s  %.0f m/s', b.name, 1000 * b.dvPerCycle), 'Color', 'w', 'FontSize', 13);
    end
    ax(nB + 1) = nexttile(tl); styleAxes(ax(nB + 1)); lim(ax(nB + 1), 1);
    text(ax(nB + 1), 0, 0, {'One-synodic triple cyclers', 'Venus, Earth, Mars', '', 'DSM + flyby \DeltaV', 'per 6.4-year cycle'}, ...
        'Color', [.85 .85 .85], 'FontSize', 13, 'HorizontalAlignment', 'center');
    days = 0:step:T;
    for f = 1:numel(days)
        for i = 1:nB
            setTrail(h(i), P{i}(1:round(days(f)) + 1, :), 150);
            setPlanets(hp{i}, best(i).planets, best(i).dates(1) + days(f));
        end
        gifFrame(fig, file, f, numel(days), 0.06, 1080);
    end
    close(fig);
end


function animateRotating(b, file, step)
% The cycler in the frame that turns with the Earth about the Sun.
    [fig, ax] = canvas(720, 720); lim(ax, 1.9);
    jd = b.dates(1):b.dates(end);
    rot = @(X, t) rotateToEarth(X, t);
    P = rot(craftPath(b, jd), jd);
    pl = [2 4]; Q = cell(1, 2);
    for k = 1:2, Q{k} = rot(cell2mat(arrayfun(@(t) planetState(pl(k), t), jd(:), 'UniformOutput', false)) / au(), jd); end
    for k = 1:2, hq(k) = plot(ax, nan, nan, '-', 'Color', [planetColour(pl(k)) .35], 'LineWidth', 1); end %#ok<AGROW>
    plot(ax, 1, 0, 'o', 'MarkerSize', 9, 'MarkerFaceColor', planetColour(3), 'MarkerEdgeColor', 'none');
    h = craftHandles(ax);
    hp = arrayfun(@(k) plot(ax, nan, nan, 'o', 'MarkerSize', 8, 'MarkerFaceColor', planetColour(pl(k)), 'MarkerEdgeColor', 'none'), 1:2);
    title(ax, sprintf('%s cycler, frame turning with the Earth', b.name), 'Color', 'w', 'FontSize', 15);
    txt = text(ax, -1.85, -1.8, '', 'Color', [.8 .8 .8], 'FontSize', 12, 'VerticalAlignment', 'bottom');
    tq = 1:step:numel(jd);
    for f = 1:numel(tq)
        t = tq(f);
        setTrail(h, P(1:t, :), 150);
        for k = 1:2
            a = max(1, t - 400);
            set(hq(k), 'XData', Q{k}(a:t, 1), 'YData', Q{k}(a:t, 2));
            set(hp(k), 'XData', Q{k}(t, 1), 'YData', Q{k}(t, 2));
        end
        set(txt, 'String', datestr(datetime(jd(t), 'ConvertFrom', 'juliandate'), 'mmm yyyy'));
        gifFrame(fig, file, f, numel(tq), 0.05, 540);
    end
    close(fig);
end


function X = craftPath(b, jd)
% Spacecraft position (AU) at each date: Kepler arc to the DSM, then the arc into the next planet.
    p = defineParams(); d = b.dates(:); nL = numel(d) - 1;
    R = zeros(nL + 1, 3); V = R;
    for n = 1:nL + 1, [R(n, :), V(n, :)] = planetState(b.planets(n), d(n)); end
    X = zeros(numel(jd), 3);
    for q = 1:numel(jd)
        k = max(1, min(nL, find(d(1:nL) <= jd(q), 1, 'last')));
        tof = d(k + 1) - d(k); s = min(max(jd(q) - d(k), 0), tof);
        if s <= b.eta(k) * tof
            X(q, :) = keplerUV(R(k, :), V(k, :) + b.vd(k, :), s * 86400, p.muSun);
        else
            X(q, :) = keplerUV(R(k + 1, :), V(k + 1, :) + b.va(k, :), (s - tof) * 86400, p.muSun);
        end
    end
    X = X / au();
end


function [t, xy, dv, pl] = events(b)
% Times, places, dV (m/s) and planet (0 for a DSM) of each DSM and flyby.
    d = b.dates(:); nL = numel(d) - 1;
    tD = d(1:nL) + b.eta(:) .* diff(d);
    tF = d(2:nL);
    t = [tD; tF];
    dv = 1000 * [b.dsm(:); b.flybyDV(:)];
    pl = [zeros(nL, 1); b.planets(2:nL)'];
    xy = craftPath(b, t); xy = xy(:, 1:2);
end


function c = evColour(pl)
    c = repmat([1 .55 .1], numel(pl), 1);
    for i = find(pl(:)' > 0), c(i, :) = planetColour(pl(i)); end
end


function h = craftHandles(ax)
    h.all = plot(ax, nan, nan, '-', 'Color', [.4 .85 1 .35], 'LineWidth', 0.8);
    h.recent = plot(ax, nan, nan, '-', 'Color', [.5 .9 1], 'LineWidth', 2);
    h.dot = plot(ax, nan, nan, 'o', 'MarkerSize', 6, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'none');
end


function setTrail(h, P, n)
    a = max(1, size(P, 1) - n);
    set(h.all, 'XData', P(:, 1), 'YData', P(:, 2));
    set(h.recent, 'XData', P(a:end, 1), 'YData', P(a:end, 2));
    set(h.dot, 'XData', P(end, 1), 'YData', P(end, 2));
end


function hp = planetHandles(ax, planets)
    u = unique(planets);
    for k = 1:numel(u)
        hp(k) = plot(ax, nan, nan, 'o', 'MarkerSize', 8, 'MarkerFaceColor', planetColour(u(k)), ...
            'MarkerEdgeColor', 'none', 'UserData', u(k)); %#ok<AGROW>
    end
end


function setPlanets(hp, ~, jd)
    for k = 1:numel(hp)
        r = planetState(hp(k).UserData, jd) / au();
        set(hp(k), 'XData', r(1), 'YData', r(2));
    end
end


function drawOrbits(ax, planets)
    plot(ax, 0, 0, 'o', 'MarkerSize', 10, 'MarkerFaceColor', [1 .85 .3], 'MarkerEdgeColor', 'none');
    T = [224.7 365.25 687];
    for id = unique(planets)
        r = cell2mat(arrayfun(@(t) planetState(id, 2451545 + t), linspace(0, T(id - 1), 200)', 'UniformOutput', false)) / au();
        plot(ax, r(:, 1), r(:, 2), '-', 'Color', [planetColour(id) .45], 'LineWidth', 0.8);
    end
end


function c = planetColour(id)
    C = [.6 .6 .6; 1 .78 .35; .3 .6 1; 1 .4 .25];
    c = C(id, :);
end


function X = rotateToEarth(X, jd)
    E = cell2mat(arrayfun(@(t) planetState(3, t), jd(:), 'UniformOutput', false));
    a = atan2(E(:, 2), E(:, 1));
    X = [cos(a) .* X(:, 1) + sin(a) .* X(:, 2), -sin(a) .* X(:, 1) + cos(a) .* X(:, 2)];
end


function [fig, ax] = canvas(w, h)
    fig = figure('Visible', 'off', 'Color', 'k', 'Position', [0 0 w h]);
    ax = axes(fig, 'Position', [0.02 0.02 0.96 0.92]); styleAxes(ax);
end


function styleAxes(ax)
    set(ax, 'Color', 'k', 'XColor', 'none', 'YColor', 'none'); hold(ax, 'on'); axis(ax, 'equal');
end


function lim(ax, L)
    set(ax, 'XLim', [-L L], 'YLim', [-L L]);
end


function a = au()
    a = 149597870.7;
end


function gifFrame(fig, file, f, nF, delay, width)
% Add frame F of NF to the GIF at WIDTH pixels. Frame 0.7 * NF also goes to a PNG still.
    rgb = imresize(frame2im(getframe(fig)), [NaN width]);
    if f == round(0.7 * nF), imwrite(rgb, replace(file, '.gif', '.png')); end
    [im, map] = rgb2ind(rgb, 64, 'nodither');
    if f == 1
        imwrite(im, map, file, 'gif', 'LoopCount', Inf, 'DelayTime', delay);
    else
        imwrite(im, map, file, 'gif', 'WriteMode', 'append', 'DelayTime', delay);
    end
end

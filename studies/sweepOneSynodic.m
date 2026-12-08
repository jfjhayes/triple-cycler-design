%% Chained one-synodic cyclers with DSMs: all Earth-Mars opportunities from 2022 to 2039
% Stage 1: relaxed broad search, three cycles from each opportunity and five cycles from 2022.
% Stage 2: refineDSM (powered and ballistic) of the four chains with the smallest flyby dV.
out = @(f) repoPath('results', 'analytic', 'sweep', f);
if ~isfolder(out('')), mkdir(out('')); end
fams = {'EMEVE', 'EMEEVE', 'EMEVVE', 'MEVEM', 'MEVVEM', 'MEVEEM', 'MEVEMM'};
opts = struct('cyclePeriod', 2335.5, 'flybyTol', 3, 'flybyWeight', 10);
base = juliandate(datetime({'26-Sep-2022', '24-Jun-2022'}));
cases = {};
for k = 0:8, for f = fams, cases(end + 1, :) = {f{1}, k, 3}; end, end %#ok<SAGROW>
for f = {'EMEVE', 'MEVEM', 'MEVVEM'}, cases(end + 1, :) = {f{1}, 0, 5}; end %#ok<SAGROW>

tasks = {};
for i = 1:size(cases, 1)
    [fam, k, n] = cases{i, :};
    centre = opportunity(base(1 + (fam(1) == 'M')), k);
    file = out(sprintf('%s_%d_%dc.mat', fam, year(datetime(centre, 'ConvertFrom', 'juliandate')), n));
    if isfile(file)
        r = getfield(load(file, 'r'), 'r');
    else
        opts.nCycles = n;
        r = broadSearch(fam, centre + [-90 90], opts);
        r = rmfield(r, {'arcs', 'grids'}); save(file, 'r');
    end
    [~, order] = sort(r.solutions.sumFlybyDV);
    for j = order(1:min(4, end))'
        for m = {'powered', 'ballistic'}, tasks(end + 1, :) = {fam, centre, n, r, j, m{1}}; end %#ok<SAGROW>
    end
end

q = parallel.FevalFuture.empty;
for t = 1:size(tasks, 1)
    q(t) = parfeval(@refineDSM, 1, tasks{t, 4}, tasks{t, 5}, ...
        struct('flybyMode', tasks{t, 6}, 'ephemeris', 'analytic', 'restarts', 2));
end
outs = cell(size(tasks, 1), 1);
for done = 1:numel(q)
    try, [t, o] = fetchNext(q); catch, continue, end
    outs{t} = o;
    if ~mod(done, 50), save(out('refined.mat'), 'outs', 'tasks', '-v7.3'); end
end
save(out('refined.mat'), 'outs', 'tasks', '-v7.3');

ok = ~cellfun(@isempty, outs);
val = @(f) cellfun(@(o) f(o), outs(ok));
start = string(datetime(cellfun(@(o) o.dates(1), outs(ok)), 'ConvertFrom', 'juliandate', 'Format', 'dd-MMM-yyyy'));
R = table(string(tasks(ok, 1)), year(datetime([tasks{ok, 2}], 'ConvertFrom', 'juliandate'))', [tasks{ok, 3}]', ...
    [tasks{ok, 5}]', string(tasks(ok, 6)), val(@(o) 1000 * o.dvPerCycle), val(@(o) o.maxConViol), ...
    val(@(o) max(o.check.missKm)), val(@(o) mean(o.transitVinf)), start, ...
    'VariableNames', {'Family', 'Year', 'nCycles', 'Solution', 'Mode', 'DVperCycle_ms', 'ConViol', 'MissKm', ...
    'TransitVinf', 'Start'});
R.Valid = R.ConViol < 1e-4 & R.MissKm < 1;
B = groupsummary(R(R.Valid, :), {'Family', 'Year', 'nCycles', 'Mode'}, 'min', 'DVperCycle_ms');
save(out('sweep.mat'), 'R', 'B');
disp(sortrows(B, 'min_DVperCycle_ms'))


function c = opportunity(jd0, k)
% Date near JD0 + k Earth-Mars synodic periods with the same Mars-Earth phase angle as JD0.
    phase = @(jd) angle(lon(4, jd) / lon(3, jd));
    c = fzero(@(jd) angle(exp(1i * (phase(jd) - phase(jd0)))), jd0 + k * 779.94 + [-60 60]);
end


function z = lon(id, jd)
    r = planetState(id, jd); z = complex(r(1), r(2));
end

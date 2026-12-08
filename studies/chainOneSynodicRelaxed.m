%% Smallest flyby dV for three chained one-synodic cycles from 2022 (flyby dV <= 3 km/s)
out = @(f) repoPath('results', ephemerisModel(), f);
fams = {'EMEVE', 'EMEEVE', 'EMEVVE', 'EMEVEE', 'EMMEVE', 'MEVEM', 'MEEVEM', 'MEVVEM', 'MEVEEM', 'MEVEMM'};
opts = struct('cyclePeriod', 2335.5, 'nCycles', 3, 'flybyTol', 3, 'flybyWeight', 10);
rows = {};
for fam = fams
    c = datetime(2022, 9, 26);
    if fam{1}(1) == 'M', c = datetime(2022, 6, 24); end
    r = broadSearch(fam{1}, juliandate(c + days([-60 60])), opts);
    dv = min([r.solutions.sumFlybyDV; NaN]) / 3;
    rows(end + 1, :) = {fam{1}, height(r.solutions), 1000 * dv}; %#ok<SAGROW>
    if height(r.solutions), save(out(sprintf('chain1synRelaxed_%s.mat', fam{1})), 'r', '-v7.3'); end
end
C = cell2table(rows, 'VariableNames', {'Family', 'nChains', 'FlybyDVperCycle_ms'});
save(out('chainOneSynodicRelaxed.mat'), 'C'); disp(C)

%% One-synodic (2335.5 d) single cycles: all families, 2022-2026 opportunities
% Strict: flyby dV <= 0.2 km/s. Relaxed: flyby dV <= 3 km/s, to find the smallest flyby dV.
out = @(f) repoPath('results', ephemerisModel(), f);
fams = {'EMEVE', 'EMEEVE', 'EMEVVE', 'EMEVEE', 'EMMEVE'; 'MEVEM', 'MEEVEM', 'MEVVEM', 'MEVEEM', 'MEVEMM'};
centre = datetime({'26-Sep-2022', '28-Sep-2024', '05-Oct-2026'; '24-Jun-2022', '25-Jul-2024', '26-Aug-2026'});
strict = struct('cyclePeriod', 2335.5);
relax = struct('cyclePeriod', 2335.5, 'flybyTol', 3, 'flybyWeight', 10);

rows = {};
for y = 1:3
    for d = 1:2
        window = juliandate(centre(d, y) + days([-60 60]));
        for fam = fams(d, :)
            rs = broadSearch(fam{1}, window, strict);
            rr = broadSearch(fam{1}, window, relax);
            dv = min([rr.solutions.sumFlybyDV; NaN]);
            rows(end + 1, :) = {year(centre(d, y)), fam{1}, height(rs.solutions), height(rr.solutions), dv}; %#ok<SAGROW>
            save(out(sprintf('oneSyn_%s_%d.mat', fam{1}, year(centre(d, y)))), 'rs', 'rr', '-v7.3');
        end
    end
end
R = cell2table(rows, 'VariableNames', {'Year', 'Family', 'nStrict', 'nRelaxed', 'minSumFlybyDV'});
save(out('oneSynodicSurvey.mat'), 'R'); disp(R)

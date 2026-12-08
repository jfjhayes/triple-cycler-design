%% Do the one-synodic cycles repeat? Two and three strict cycles from 2022
out = @(f) repoPath('results', ephemerisModel(), f);
fams = {'EMEVE', 'EMEEVE', 'EMEVVE', 'MEVEM', 'MEVVEM', 'MEVEEM'};
rows = {};
for fam = fams
    c = datetime(2022, 9, 26);
    if fam{1}(1) == 'M', c = datetime(2022, 6, 24); end
    for n = 2:3
        r = broadSearch(fam{1}, juliandate(c + days([-60 60])), struct('cyclePeriod', 2335.5, 'nCycles', n));
        rows(end + 1, :) = {fam{1}, n, height(r.solutions)}; %#ok<SAGROW>
    end
end
C = cell2table(rows, 'VariableNames', {'Family', 'nCycles', 'nFeasible'});
save(out('chainOneSynodic.mat'), 'C'); disp(C)

%% Do the one-synodic studies again with DE430
% First, check the analytic-ephemeris single cycles at their original dates.
ephemerisModel('de430');
rows = {};
for f = dir(repoPath('results', 'analytic', 'oneSyn_*.mat'))'
    rs = getfield(load(fullfile(f.folder, f.name), 'rs'), 'rs');
    for i = 1:height(rs.solutions)
        chk = verifyChain(rs, i);
        rows(end + 1, :) = {rs.itinerary, rs.solutions.dates(i, 1), chk.feasible}; %#ok<SAGROW>
    end
end
S = cell2table(rows, 'VariableNames', {'Family', 'StartJD', 'FeasibleDE430'});
save(repoPath('results', 'de430', 'sameDates.mat'), 'S');
fprintf('Feasible with DE430 at the same dates: %d of %d\n', nnz(S.FeasibleDE430), height(S));

oneSynodicSurvey; verifyOneSynodic; chainOneSynodic; chainOneSynodicRelaxed
ephemerisModel('analytic');

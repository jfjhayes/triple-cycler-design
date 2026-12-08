%% Example: two chained EMEVVE cycles from the 2022 opportunity
res = broadSearch({'EMEVVE', 'EMEVVE'}, juliandate(datetime([2022 6 20; 2022 9 30]))');
save(repoPath('results', 'broadsearch_EMEVVEMEVVE.mat'), 'res', '-v7.3');
disp(res.solutions(1:min(10, end), {'dates', 'transitVinf', 'taxiMean', 'maxFlybyDV'}))
if height(res.solutions)
    chk = verifyChain(res);
    fprintf('Best chain: independent check feasible = %d\n', chk.feasible);
    disp(chk.table)
end

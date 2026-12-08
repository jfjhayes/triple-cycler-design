function kids = customMutation(parents, nvars, pop, p)
% GA mutation: move the flyby intervals at random, keep them positive and in the cycle.

    kids = pop(parents, :);
    cols = 2:p.maxFlybys + 1;
    for k = 1:size(kids, 1)
        d = kids(k, cols) + 100 * randn(1, numel(cols));
        d(d < 0) = 100 * rand(1, nnz(d < 0));
        if sum(d) >= p.cyclePeriod, d = d / sum(d) * (p.cyclePeriod - 100 * rand); end
        kids(k, cols) = d;
    end
    kids(:, p.maxFlybys + 2:nvars) = round(kids(:, p.maxFlybys + 2:nvars));
end

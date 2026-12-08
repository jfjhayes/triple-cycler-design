function f = fitnessFunction(x, p)
% GA fitness: evaluateCycler cost plus penalties on the planet sequence.

    nF = p.maxFlybys;
    planets = round(x(nF + 2:end));
    f = evaluateCycler(x(1), x(2:nF + 1), planets, p);
    s = [p.startPlanet, planets, p.startPlanet];
    triples = sum(s(1:end - 2) == s(2:end - 1) & s(2:end - 1) == s(3:end));
    missing = numel(setdiff(2:4, s));
    venusMars = sum(abs(diff(s)) == 2);
    f = f + 300 * (triples + missing + venusMars);
end

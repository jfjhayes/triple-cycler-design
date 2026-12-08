function dv = taxiDeltaV(vInf, id, p)
% Burn from a circular parking orbit at planet ID onto a hyperbola with excess speed VINF.

    pl = p.planets(id);
    r = pl.radius + p.parkingAltitude;
    dv = sqrt(vInf.^2 + 2 * pl.mu / r) - sqrt(pl.mu / r);
end

function fb = flyby(vIn, vOut, id, p)
% Powered flyby of planet ID that turns v_inf vector VIN onto VOUT.
% The flyby uses a tangential periapsis burn of fb.dV (km/s). The periapsis
% is in the altitude limits of P. Then fb.turnErrorDV estimates the turn
% that the limits cannot give.

    pl = p.planets(id);
    a = norm(vIn); b = norm(vOut);
    turn = @(rp) asin(1 / (1 + rp * a^2 / pl.mu)) + asin(1 / (1 + rp * b^2 / pl.mu));
    lim = pl.radius + [p.minAltitude, p.maxAltitude];

    fb.vInfIn = a; fb.vInfOut = b;
    fb.delta = acos(max(-1, min(1, dot(vIn, vOut) / (a * b))));
    fb.deltaMax = turn(lim(1)); fb.deltaMin = turn(lim(2));

    lo = log(lim(1)); hi = log(lim(2));
    for k = 1:50
        mid = (lo + hi) / 2;
        if turn(exp(mid)) > fb.delta, lo = mid; else, hi = mid; end
    end
    rp = exp((lo + hi) / 2);
    fb.altitude = rp - pl.radius;
    fb.dV = abs(sqrt(b^2 + 2 * pl.mu / rp) - sqrt(a^2 + 2 * pl.mu / rp));

    err = max(0, fb.delta - fb.deltaMax) + max(0, fb.deltaMin - fb.delta);
    fb.turnErrorDV = 2 * min(a, b) * sin(err / 2);
    fb.feasible = err == 0 && fb.dV <= p.maxFlybyDV;
end

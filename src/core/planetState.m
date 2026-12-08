function [r, v] = planetState(id, jd)
% Heliocentric state of planet ID at Julian date JD, in km and km/s.
% The frame is the J2000 ecliptic. Use ephemerisModel to select the source.

    if strcmp(ephemerisModel(), 'de430')
        [r, v] = de430State(id, jd);
        return
    end

    % Standish mean elements: a (AU), e, i, RAAN, long. perihelion, mean long. (deg)
    el = [0.38709893  0.20563069  7.00487  48.33167  77.45645 252.25084
          0.72333199  0.00677323  3.39471  76.68069 131.53298 181.97973
          1.00000011  0.01671022  0.00005 -11.26064 102.94719 100.46435
          1.52366231  0.09341233  1.85061  49.57854 336.04084 355.45332];
    % Rates per Julian century: AU, 1, arcsec x 4
    rate = [ 0.00000066  0.00002527 -23.51  -446.30  573.57 538101628.29
             0.00000092 -0.00004938  -2.86  -996.89 -108.80 210664136.06
            -0.00000005 -0.00003804 -46.94 -18228.25 1198.28 129597740.63
            -0.00007221  0.00011902 -25.47 -1020.19 1560.78  68905103.78];

    mu = 1.32712440018e11;
    T = (jd - 2451545) / 36525;
    x = el(id, :) + rate(id, :) .* [1 1 [1 1 1 1] / 3600] * T;
    a = x(1) * 149597871; e = x(2);
    inc = deg2rad(x(3)); raan = deg2rad(x(4));
    w = deg2rad(x(5) - x(4)); M = mod(deg2rad(x(6) - x(5)), 2 * pi);

    E = M + e * sin(M);
    for k = 1:20
        dE = (E - e * sin(E) - M) / (1 - e * cos(E));
        E = E - dE;
        if abs(dE) < 1e-12, break, end
    end
    nu = 2 * atan2(sqrt(1 + e) * sin(E / 2), sqrt(1 - e) * cos(E / 2));

    p = a * (1 - e^2);
    rpf = p / (1 + e * cos(nu)) * [cos(nu); sin(nu); 0];
    vpf = sqrt(mu / p) * [-sin(nu); e + cos(nu); 0];
    Q = rot3(raan) * rot1(inc) * rot3(w);
    r = (Q * rpf)'; v = (Q * vpf)';
end


function R = rot3(t)
    R = [cos(t) -sin(t) 0; sin(t) cos(t) 0; 0 0 1];
end


function R = rot1(t)
    R = [1 0 0; 0 cos(t) -sin(t); 0 sin(t) cos(t)];
end

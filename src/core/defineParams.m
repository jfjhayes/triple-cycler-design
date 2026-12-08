function p = defineParams()
% Settings and constants for all functions.

    p.muSun = 1.32712440018e11;     % km^3/s^2
    p.AU = 149597870.7;             % km

    % Cycle
    p.startPlanet = 3;              % 3 = Earth (outbound), 4 = Mars (inbound)
    p.cyclePeriod = 4671;           % days, two synodic periods
    p.maxFlybys = 4;
    p.launchWindow = juliandate(datetime([2025 1 1; 2032 1 1]))';
    p.minLegTOF = 30;               % days
    p.maxRevs = 10;

    % Flybys and transit
    p.minAltitude = 100;            % km
    p.maxAltitude = 100000;         % km
    p.maxFlybyDV = 0.2;             % km/s
    p.minVinf = 1;                  % km/s
    p.parkingAltitude = 100;        % km
    p.transitDirection = 'directional';   % or 'both'
    p.closeCycle = false;

    % Penalty weights for evaluateCycler
    p.flybyWeight = 10;
    p.minVinfWeight = 10;
    p.timingWeight = 0.1;           % km/s per day
    p.failCost = 100;
    p.failLegCost = 50;
    p.noTransitCost = 50;

    p.direction = 'outbound';
    if p.startPlanet == 4, p.direction = 'inbound'; end

    % Planets by ID: mu (km^3/s^2), radius (km), mass (kg), a (AU)
    names = {'Mercury', 'Venus', 'Earth', 'Mars'};
    data = [2.2032e4     2440  3.302e23   0.387098
            3.257e5      6052  4.8685e24  0.723332
            3.986004418e5 6378 5.97237e24 1.000000
            4.282837e4   3396  6.4171e23  1.523679];
    for i = 1:4
        p.planets(i) = struct('name', names{i}, 'mu', data(i, 1), 'radius', data(i, 2), ...
            'soi', data(i, 4) * p.AU * (data(i, 3) / 1.989e30)^0.4);
    end
end

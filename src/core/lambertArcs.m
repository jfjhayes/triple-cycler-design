function arcs = lambertArcs(r1, r2, tof, mu, maxRevs)
% All prograde Lambert arcs from R1 to R2 in TOF seconds, up to MAXREVS revolutions.
% Each arc has the fields nrev, ncase, v1 and v2.

    arcs = struct('nrev', {}, 'ncase', {}, 'v1', {}, 'v2', {});
    for nrev = 0:maxRevs
        found = false;
        for ncase = 0:(nrev > 0)
            [~, ~, ~, err, v1, v2] = lambertMR(r1, r2, tof, mu, 0, nrev, ncase, 0);
            if err == 0 && all(isfinite([v1, v2]))
                arcs(end + 1) = struct('nrev', nrev, 'ncase', ncase, 'v1', v1, 'v2', v2); %#ok<AGROW>
                found = true;
            end
        end
        if nrev > 0 && ~found, break, end
    end
end

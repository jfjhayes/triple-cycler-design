function [r, v] = de430State(id, jd, frame)
% State of body ID from JPL DE430 at Julian date JD (TDB), in km and km/s.
% ID: 1-9 planets (3 = Earth), 10 = Moon, 11 = Sun.
% FRAME: 'helioEcliptic' (default, J2000 ecliptic) or 'ssbICRF' (raw DE430).
% The JPL ASCII files must be in cache/de430 (see README).

    if nargin < 3, frame = 'helioEcliptic'; end
    E = loadData();
    [r, v] = ssbState(E, id, jd);
    if strcmp(frame, 'helioEcliptic')
        [rs, vs] = ssbState(E, 11, jd);
        r = (E.Recl * (r - rs)')'; v = (E.Recl * (v - vs)')';
    end
end


function [r, v] = ssbState(E, id, jd)
    if id == 3 || id == 10
        [rb, vb] = cheb(E, 3, jd); [rm, vm] = cheb(E, 10, jd);
        f = -1 / (1 + E.emrat);
        if id == 10, f = E.emrat / (1 + E.emrat); end
        r = rb + f * rm; v = vb + f * vm;
    else
        [r, v] = cheb(E, id, jd);
    end
end


function [r, v] = cheb(E, id, jd)
    k = floor((jd - E.jd0) / E.span) + 1;
    if k < 1 || k > size(E.rec, 1)
        error('de430State:range', 'JD %.1f is outside the DE430 data.', jd);
    end
    rec = E.rec(k, :);
    p = E.ptr(1, id); n = E.ptr(2, id); len = E.span / E.ptr(3, id);
    s = min(floor((jd - rec(1)) / len), E.ptr(3, id) - 1);
    t = 2 * (jd - rec(1) - s * len) / len - 1;
    T = [1; t; zeros(n - 2, 1)]; dT = [0; 1; zeros(n - 2, 1)];
    for j = 3:n
        T(j) = 2 * t * T(j - 1) - T(j - 2);
        dT(j) = 2 * T(j - 1) + 2 * t * dT(j - 1) - dT(j - 2);
    end
    c = reshape(rec(p + s * 3 * n + (0:3 * n - 1)), n, 3);
    r = (c' * T)';
    v = (c' * dT)' * 2 / len / 86400;
end


function E = loadData()
    persistent cached
    if isempty(cached)
        file = repoPath('cache', 'de430', 'de430.mat');
        if ~isfile(file)
            E = parseFiles(fileparts(file));
            save(file, '-struct', 'E');
        end
        cached = load(file);
    end
    E = cached;
end


function E = parseFiles(folder)
    hdr = fileread(fullfile(folder, 'header.430_572'));
    group = @(a, b) regexp(hdr, sprintf('GROUP   %d\\s+(.*?)GROUP   %d', a, b), 'tokens', 'once');
    nc = sscanf(char(regexp(hdr, 'NCOEFF=\s*(\d+)', 'tokens', 'once')), '%d');
    names = strsplit(strtrim(char(group(1040, 1041))));
    vals = sscanf(strrep(char(group(1041, 1050)), 'D', 'E'), '%f');
    ptr = reshape(sscanf(char(group(1050, 1070)), '%d'), [], 3)';

    rec = [];
    for f = dir(fullfile(folder, 'ascp*.430'))'
        x = sscanf(strrep(fileread(fullfile(folder, f.name)), 'D', 'E'), '%f');
        x = reshape(x, 2 + 3 * ceil(nc / 3), []);
        rec = [rec; x(3:2 + nc, :)']; %#ok<AGROW>
    end
    [~, i] = unique(rec(:, 1)); rec = rec(i, :);

    ob = deg2rad(84381.448 / 3600);
    E = struct('rec', rec, 'ptr', ptr, 'jd0', rec(1, 1), 'span', rec(1, 2) - rec(1, 1), ...
        'emrat', vals(strcmp(names, 'EMRAT')), ...
        'Recl', [1 0 0; 0 cos(ob) sin(ob); 0 -sin(ob) cos(ob)]);
end

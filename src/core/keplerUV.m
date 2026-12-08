function [r, v] = keplerUV(r0, v0, dt, mu)
% Two-body propagation over DT seconds (DT can be negative or many orbits).
% Universal-variable Kepler equation with Lagrange coefficients.

    r0n = norm(r0); smu = sqrt(mu);
    vr0 = dot(r0, v0) / r0n;
    alpha = 2 / r0n - dot(v0, v0) / mu;
    if alpha > 1e-12
        P = 2 * pi / sqrt(mu * alpha^3);
        dt = mod(dt + P / 2, P) - P / 2;
        chi = smu * alpha * dt;
    else
        chi = smu * dt / r0n;
    end

    for k = 1:100
        z = alpha * chi^2; [C, S] = stumpff(z);
        F = r0n * vr0 / smu * chi^2 * C + (1 - alpha * r0n) * chi^3 * S + r0n * chi - smu * dt;
        dF = r0n * vr0 / smu * chi * (1 - z * S) + (1 - alpha * r0n) * chi^2 * C + r0n;
        chi = chi - F / dF;
        if abs(F / dF) < 1e-12 * max(1, abs(chi)), break, end
    end

    z = alpha * chi^2; [C, S] = stumpff(z);
    r = (1 - chi^2 / r0n * C) * r0 + (dt - chi^3 / smu * S) * v0;
    rn = norm(r);
    v = smu / (rn * r0n) * (z * S - 1) * chi * r0 + (1 - chi^2 / rn * C) * v0;
end


function [C, S] = stumpff(z)
    if z > 1e-8
        s = sqrt(z); C = (1 - cos(s)) / z; S = (s - sin(s)) / s^3;
    elseif z < -1e-8
        s = sqrt(-z); C = (cosh(s) - 1) / -z; S = (sinh(s) - s) / s^3;
    else
        C = 1 / 2 - z / 24; S = 1 / 6 - z / 120;
    end
end

function [GG] = redata(i1234, GG)
    idx1 = 2*GG.ii - 1;
    idx2 = 2*GG.ii;

    % Calculate step modification based on i1234
    switch i1234
        case 1
            step_mod = GG.jj - 1;
        case 2
            step_mod = GG.jj - 0.5;
        case 4
            step_mod = GG.jj;
        otherwise
            step_mod = 0;  % Default or error handling case
    end

    % Perform calculations across all z-values
    % Interpolate each property across z-values
    GG.rhoi = GG.rho(idx1, :) + (GG.rho(idx2, :) - GG.rho(idx1, :)) / GG.ij * step_mod;
    GG.lami = GG.lamda(idx1, :) + (GG.lamda(idx2, :) - GG.lamda(idx1, :)) / GG.ij * step_mod;
    GG.mui = GG.mu(idx1, :) + (GG.mu(idx2, :) - GG.mu(idx1, :)) / GG.ij * step_mod;
    GG.gravi = GG.gravity(idx1, :) + (GG.gravity(idx2, :) - GG.gravity(idx1, :)) / GG.ij * step_mod;
    GG.radi = GG.radius(idx1, :) + (GG.radius(idx2, :) - GG.radius(idx1, :)) / GG.ij * step_mod;
    GG.step = (GG.radius(idx2, :) - GG.radius(idx1, :)) / GG.ij;

    % Normalize the interpolated values
    GG.radi = GG.radi / (GG.radis * 1e-5);
    GG.step = GG.step / (GG.radis * 1e-5);
    GG.lami = GG.lami / (GG.lamdac * 1e-9);
    GG.mui = GG.mui / (GG.lamdac * 1e-9);
    GG.rhoi = GG.rhoi / GG.rhoc;
    GG.gravi = GG.gravi / GG.gravis;
end

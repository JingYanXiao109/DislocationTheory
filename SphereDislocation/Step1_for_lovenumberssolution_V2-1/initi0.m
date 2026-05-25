function [inits, sums] = initi0(n, GG)
    num_z = numel(GG.z);  % Assuming GG.z is 1 x num_z
    inits0 = complex(zeros(2, num_z));  % Adjust inits to handle multiple z values

    % Calculate various parameters, vectorized over num_z scenarios
    alf = sqrt((GG.lami + 2 * GG.mui) ./ GG.rhoi * GG.gravis * GG.radis / GG.constc);
    bat = sqrt(GG.mui ./ GG.rhoi * GG.gravis * GG.radis / GG.constc);
    gam = GG.constb * GG.gravis * GG.rhoi / 3 / GG.radis;
    k = ((GG.freq.^2 + 4 * gam) ./ alf.^2 + (GG.freq ./ bat).^2 + ...
         sqrt(((GG.freq ./ bat).^2 - (GG.freq.^2 + 4 * gam) ./ alf.^2).^2 + ...
         4.0 * n * (n + 1.0) * gam.^2 ./ (alf .* bat).^2)) / 2;
    f = bat.^2 ./ gam .* (k - (GG.freq ./ bat).^2);
    h = f - (n + 1);
    x = k .* (GG.radis*GG.radi).^2;

    % Calculate fin, vectorized
    fin = ones(1, num_z);
    for ijk = 1:100
        hkk = prod(1:ijk);
        hjj = prod(2 * n + 1 + 2 * ijk : -2 : 2 * n + 1 + 1);
        fins = fin;
        fin = fin + (-x / 2).^ijk ./ (hkk * hjj);
        if all(abs(fin - fins) < 1e-15)
            break;
        end
    end

    % Calculate daf, vectorized
    daf = 2 * (2 * n + 3) ./ x .* (1 - fin);

    % Calculate fin1, vectorized
    nij = n + 1;
    fin1 = ones(1, num_z);
    for ijk = 1:100
        hkk = prod(1:ijk);
        hjj = prod(2 * nij + 1 + 2 * ijk: -2 :2 * nij + 1 + 1);
        fins = fin1;
        fin1 = fin1 + (-x / 2).^ijk ./ (hkk * hjj);
        if all(abs(fin1 - fins) < 1e-15)
            break;
        end
    end

    % Calculate inits, vectorized
    inits0(1, :) = -1 / (2 * n + 3) .* (n .* h .* daf / 2 + f .* fin1);
    inits0(2, :) = -(GG.lami + 2 * GG.mui) ./ GG.radi .* f .* fin + ...
                  GG.mui ./ GG.radi ./ (2 * n + 3) .* (-n .* (n - 1) .* h .* daf + ...
                  2 .* (2 .* f + n .* (n + 1)) .* fin1);

    inits = reshape(inits0, 2, 1, size(inits0, 2));

    % Call Unit function for sums
    sums = complex(repmat(eye(2), 1, 1, num_z));  % Ensure sums is correctly sized for vectorized operations
end

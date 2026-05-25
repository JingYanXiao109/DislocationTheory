function [inits, initst, sums, sumst] = initial(n, GG)
    num_z = numel(GG.z);  % Number of scenarios
    xn = repmat(double(n), 1, num_z);  % Convert harmonic degree to double precision and replicate
    
    % Initialize arrays for vectorized operations
    inits = complex(zeros(6, 3, num_z));  % 6 rows, 3 sets, multiple scenarios
    initst = complex(zeros(2, 1, num_z));  % 2 rows, 1 set, multiple scenarios
    

    % Calculate parameters vectorized across all z values
    alf = sqrt((GG.lami + 2 * GG.mui) ./ GG.rhoi .* GG.gravis .* GG.radis ./ GG.constc);
    bat = sqrt(GG.mui ./ GG.rhoi .* GG.gravis .* GG.radis ./ GG.constc);
    gam = GG.constb * GG.gravis .* GG.rhoi / 3 ./ GG.radis;
    k = ((GG.freq.^2 + 4 .* gam) ./ alf.^2 + (GG.freq ./ bat).^2 + sqrt(((GG.freq ./ bat).^2 - (GG.freq.^2 + 4 .* gam) ./ alf.^2).^2 + ...
         4.0 * xn .* (xn + 1.0) .* gam.^2 ./ (alf .* bat).^2)) / 2;
    f = bat.^2 ./ gam .* (k - (GG.freq ./ bat).^2);
    h = f - (xn + 1.0);
    x = k .* (GG.radis .* GG.radi).^2;

    % Calculate fin, daf, and fin1 for all z scenarios using vectorized series computation
    fin = computeSeries(x, xn, num_z);
    daf = 2 * (2 * xn + 3) ./ x .* (1 - fin);
    fin1 = computeSeries(x, xn + 1, num_z);

    % Set initial conditions using computed series expansions
    inits(1, 1, :) = xn;
    inits(2, 1, :) = 2 * GG.mui .* xn .* (xn - 1) ./ GG.radi;
    inits(3, 1, :) = 1;
    inits(4, 1, :) = 2 * GG.mui .* (xn - 1) ./ GG.radi;
    inits(5, 1, :) = (xn .* gam - GG.freq^2) ./ GG.gravis .* GG.radis .* GG.radi;
    inits51_reshaped = reshape(inits(5, 1, :), [1, numel(inits(5, 1, :))]);
    inits(6, 1, :) = (2 * xn + 1) .* inits51_reshaped ./ GG.radi - 3 * xn .* gam .* GG.radis ./ GG.gravis;

    inits(1, 2, :) = -1 ./ (2 * xn + 3) .* (xn .* h .* daf ./ 2 + f .* fin1);
    inits(2, 2, :) = -(GG.lami + 2 * GG.mui) ./ GG.radi .* f .* fin + GG.mui ./ GG.radi ./ (2 * xn + 3) .* (-xn .* (xn - 1) .* h .* daf + 2 .* (2 .* f + xn .* (xn + 1)) .* fin1);
    inits(3, 2, :) = -1 ./ (2 * xn + 3) .* (h .* daf ./ 2 - fin1);
    inits(4, 2, :) = GG.mui ./ GG.radi .* (fin - ((xn - 1) .* h .* daf + 2 .* (f + 1) .* fin1) ./ (2 * xn + 3));
    inits(5, 2, :) = GG.radis .* GG.radi ./ GG.gravis .* ((alf.^2 .* f - (xn + 1) .* bat.^2) ./ (GG.radis .* GG.radi).^2 - 3 .* gam .* f .* daf ./ 2 ./ (2 * xn + 3));
    inits52_reshaped = reshape(inits(5, 2, :), [1, numel(inits(5, 2, :))]);
    inits(6, 2, :) = (2 * xn + 1) ./ GG.radi .* inits52_reshaped + 3 * xn .* gam .* h .* GG.radis ./ 2 ./ (2 * xn + 3) ./ GG.gravis .* daf;

    % Calculate the third set of initial conditions after updating k, f, h, and x
    hk = 2 * k;  % Compute hk as double the initial k for normalization in the third set calculation
    k = (((GG.freq.^2 + 4 .* gam) ./ alf.^2 + (GG.freq ./ bat).^2).^2 - (((GG.freq ./ bat).^2 - (GG.freq.^2 + 4 .* gam) ./ alf.^2).^2 + ...
        4 .* xn .* (xn + 1) .* gam.^2 ./ (alf .* bat).^2)) ./ (2 .* hk);
    f = bat.^2 ./ gam .* (k - (GG.freq ./ bat).^2);
%     h = f - xn;
    h = f - xn + 1;
    x = k .* GG.radis .* GG.radi .* GG.radis .* GG.radi;
    
    % Recalculate fin, daf, and fin1 for the updated parameters using vectorized operations
    fin = computeSeries(x, xn, num_z);
    daf = 2 * (2 * xn + 3) ./ x .* (1 - fin);
    fin1 = computeSeries(x, xn + 1, num_z);
    
    % Set the third set of initial conditions
    inits(1, 3, :) = -1 ./ (2 * xn + 3) .* (xn .* h .* daf ./ 2 + f .* fin1);
    inits(2, 3, :) = -(GG.lami + 2 * GG.mui) ./ GG.radi .* f .* fin + GG.mui ./ GG.radi ./ (2 * xn + 3) .* (-xn .* (xn - 1) .* h .* daf + 2 .* (2 .* f + xn .* (xn + 1)) .* fin1);
    inits(3, 3, :) = -1 ./ (2 * xn + 3) .* (h .* daf ./ 2 - fin1);
    inits(4, 3, :) = GG.mui ./ GG.radi .* (fin - ((xn - 1) .* h .* daf + 2 .* (f + 1) .* fin1) ./ (2 * xn + 3));
    inits(5, 3, :) = GG.radis .* GG.radi ./ GG.gravis .* ((alf.^2 .* f - (xn + 1) .* bat.^2) ./ (GG.radis .* GG.radi).^2 - 3 .* gam .* f .* daf ./ 2 ./ (2 * xn + 3));
    inits53_reshaped = reshape(inits(5, 3, :), [1, numel(inits(5, 3, :))]);
    inits(6, 3, :) = (2 * xn + 1) ./ GG.radi .* inits53_reshaped + 3 * xn .* gam .* h .* GG.radis ./ 2 ./ (2 * xn + 3) ./ GG.gravis .* daf;


    % Initialize initst for scenarios
    initst(1, 1, :) = complex(ones(1, num_z));  % Use ones for a specific initialization
    initst(2, 1, :) = complex(zeros(1, num_z));  % Use zeros for a specific initialization

    sums = complex(repmat(eye(6), 1, 1, num_z));  % 6x6 identity matrices replicated across scenarios
    sumst = complex(repmat(eye(2), 1, 1, num_z));  % 2x2 identity matrices replicated across scenarios
end

function fin = computeSeries(x, n, num_z)
    % Compute series for each scenario z
    fin = ones(1, num_z);
    for ijk = 1:100
        term = (-x / 2).^ijk;
        for iij = 1:ijk
            term = term ./ iij;
        end
        delta = term;
        for iij = 2 * n + 1 + 2 * ijk:-2:2 * n + 1 + 1
            delta = delta ./ iij;
        end
        fins = fin;
        fin = fin + delta;
        if all(abs(fin - fins) < 1e-30)
            break;
        end
    end
end

function [inits, initst] = dislo(itype, n, GG)
    % Number of scenarios
    num_z = numel(GG.z);
    
    % Initialize inits and initst matrices with zeros
    inits = complex(zeros(6, 1, num_z));  % 6 rows, 1 set, multiple scenarios
    initst = complex(zeros(2, 1, num_z));  % 2 rows, 1 set, multiple scenarios
    
    % Calculate inits and initst based on itype
    if itype == 1
        inits(4, 1, :) = -(2 * n + 1) / 4 / pi / n / (n + 1) / 2 ./ GG.radi.^3 .* GG.mui;
        initst(2, 1, :) = -(2 * n + 1) / 4 / pi / n / (n + 1) / 2 ./ GG.radi.^3 .* GG.mui;
    elseif itype == 2
        inits(3, 1, :) = (2 * n + 1) / 4 / pi / n / (n + 1) / 2 ./ GG.radi.^2;
        initst(1, 1, :) = -(2 * n + 1) / 4 / pi / n / (n + 1) / 2 ./ GG.radi.^2;
    elseif itype == 3
        inits(1, 1, :) = (2 * n + 1) / 4 / pi ./ GG.radi.^2 .* GG.lami ./ (GG.lami + 2 .* GG.mui);
        inits(2, 1, :) = -(2 * n + 1) / 2 / pi ./ GG.radi.^3 .* GG.mui .* (3 .* GG.lami + 2 .* GG.mui) ./ (GG.lami + 2 .* GG.mui);
        inits(4, 1, :) = (2 * n + 1) / 4 / pi ./ GG.radi.^3 .* GG.mui .* (3 .* GG.lami + 2 .* GG.mui) ./ (GG.lami + 2 .* GG.mui);
    elseif itype == 4
        inits(1, 1, :) = (2 * n + 1) / 4 / pi ./ GG.radi.^2;
    end
end

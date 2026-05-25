function inits = dislo0(itype, GG)
    % 获取 num_z
    num_z = numel(GG.z);
    
    % Initialize the inits array
    inits = complex(zeros(2, 1, num_z));

    % Calculate values based on itype
    if itype == 3
        inits(1, 1, :) = 1 ./ (4 * pi .* GG.radi.^2) .* GG.lami ./ (GG.lami + 2 .* GG.mui);
        inits(2, 1, :) = -1 ./ (2 * pi .* GG.radi.^3) .* GG.mui .* (3 .* GG.lami + 2 .* GG.mui) ./ (GG.lami + 2 .* GG.mui);
    elseif itype == 4
        inits(1, 1, :) = 1 ./ (4 * pi .* GG.radi.^2);
        inits(2, 1, :) = 0;
    end
end

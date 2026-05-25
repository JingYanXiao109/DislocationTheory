function equil = coefil(n, GG)
    num_z = numel(GG.z);  % Assuming GG.z is 1 x num_z

    % Initialize equil matrix to accommodate all z values
    equil = complex(zeros(2, 2, num_z));

    % Vectorized calculation of the equil matrix for each scenario
    if n ~= 0
        equil(1, 1, :) = (GG.constb .* GG.rhoi ./ GG.gravi - (n + 1) ./ GG.radi) - n ./ GG.radi;
        equil(1, 2, :) = 1.0;  % Independent of scenario
        equil(2, 1, :) = 2.0 * (n - 1) ./ GG.radi .* GG.constb .* GG.rhoi ./ GG.gravi;
        equil(2, 2, :) = (n - 1) ./ GG.radi - GG.constb .* GG.rhoi ./ GG.gravi - n ./ GG.radi;
    end

    if n == 0
        equil(1, 1, :) = -2.0 ./ GG.radi;
        equil(1, 2, :) = 1.0 ./ GG.lami;
        equil(2, 1, :) = -4.0 * GG.constc .* GG.rhoi .* GG.gravi ./ GG.radi;
        equil(2, 2, :) = 0.0;  % Independent of scenario
    end

    % Reshape GG.step for broadcasting and apply to equil
    step_reshaped = reshape(GG.step, [1, 1, num_z]);
    equil = equil .* step_reshaped;
end

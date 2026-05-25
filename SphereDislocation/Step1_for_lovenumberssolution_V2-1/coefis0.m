function equis = coefis0(GG)
    num_z = numel(GG.z);  % Assuming GG.z is 1 x num_z

    % Initialize equis matrix to accommodate all z values
    equis = complex(zeros(2, 2, num_z));

    % Calculate the equis matrix for each z value, vectorized
    equis(1, 1, :) = -2 .* GG.lami ./ (GG.lami + 2 .* GG.mui) ./ GG.radi;
    equis(1, 2, :) = 1 ./ (GG.lami + 2 .* GG.mui);
    equis(2, 1, :) = (-4 .* GG.constc .* GG.rhoi .* GG.gravi .* GG.radi + ...
                       4 .* GG.mui .* (3 .* GG.lami + 2 .* GG.mui) ./ (GG.lami + 2 .* GG.mui)) ./ GG.radi.^2;
    equis(2, 2, :) = -4 .* GG.mui ./ (GG.lami + 2 .* GG.mui) ./ GG.radi;

    % Reshape GG.step to be compatible for matrix multiplication
    step_reshaped = reshape(GG.step, [1, 1, num_z]);

    % Scale equis matrix by the step size using broadcasting
    equis = equis .* step_reshaped;
end


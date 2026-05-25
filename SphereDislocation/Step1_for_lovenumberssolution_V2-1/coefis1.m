function [equis, equist] = coefis1(n, GG)
    num_z = numel(GG.z);  % Assuming GG.z is 1 x num_z

    % Initialize equis and equist matrices to accommodate all z values
    equis = complex(zeros(6, 6, num_z));
    equist = complex(zeros(2, 2, num_z));

    % Calculate the equis matrix for each z value, vectorized
    equis(1, 1, :) = -2 .* GG.lami ./ (GG.lami + 2 .* GG.mui) ./ GG.radi + n ./ GG.radi;
    equis(1, 2, :) = 1 ./ (GG.lami + 2 .* GG.mui);
    equis(1, 3, :) = n * (n + 1.0) * GG.lami ./ (GG.lami + 2 .* GG.mui) ./ GG.radi;
    
    equis(2, 1, :) = (-GG.freq^2 .* GG.rhoi .* GG.constc .* GG.radis .* GG.radi.^2 ./ GG.gravis - ...
                      4.0 .* GG.constc .* GG.rhoi .* GG.gravi .* GG.radi + ...
                      4.0 .* GG.mui .* (3.0 .* GG.lami + 2.0 .* GG.mui) ./ (GG.lami + 2.0 .* GG.mui)) ./ GG.radi.^2;
    equis(2, 2, :) = -4.0 .* GG.mui ./ (GG.lami + 2 .* GG.mui) ./ GG.radi + n ./ GG.radi;
    equis(2, 3, :) = n * (n + 1.0) .* (GG.constc .* GG.rhoi .* GG.gravi .* GG.radi - ...
                                      2.0 .* GG.mui .* (3.0 .* GG.lami + 2.0 .* GG.mui) ./ (GG.lami + 2.0 .* GG.mui)) ./ GG.radi.^2;
    equis(2, 4, :) = n * (n + 1.0) ./ GG.radi;
    equis(2, 5, :) = GG.constc .* GG.rhoi .* (n + 1.0) ./ GG.radi;
    equis(2, 6, :) = -GG.constc .* GG.rhoi;
    equis(3, 1, :) = -1.0 ./ GG.radi;
    equis(3, 3, :) = 1.0 ./ GG.radi + n ./ GG.radi;
    equis(3, 4, :) = 1.0 ./ GG.mui;
    equis(4, 1, :) = (GG.constc .* GG.rhoi .* GG.gravi .* GG.radi - ...
                      2.0 .* GG.mui .* (3.0 .* GG.lami + 2.0 .* GG.mui) ./ (GG.lami + 2.0 .* GG.mui)) ./ GG.radi.^2;
    equis(4, 2, :) = -GG.lami ./ (GG.lami + 2.0 .* GG.mui) ./ GG.radi;
    equis(4, 3, :) = -GG.freq^2 .* GG.rhoi .* GG.constc .* GG.radis ./ GG.gravis + ...
                     2.0 .* GG.mui ./ (GG.lami + 2.0 .* GG.mui) ./ GG.radi.^2 .* ...
                     (GG.lami .* (2.0 .* n^2 + 2.0 .* n - 1.0) + 2.0 .* GG.mui .* (n^2 + n - 1.0));
    equis(4, 4, :) = -3.0 ./ GG.radi + n ./ GG.radi;
    equis(4, 5, :) = -GG.constc .* GG.rhoi ./ GG.radi;
    equis(5, 1, :) = GG.constb .* GG.rhoi;
    equis(5, 5, :) = -(n + 1.0) ./ GG.radi + n ./ GG.radi;
    equis(5, 6, :) = 1.0;
    equis(6, 1, :) = GG.constb .* (n + 1.0) .* GG.rhoi ./ GG.radi;
    equis(6, 3, :) = -n * (n + 1.0) .* GG.constb .* GG.rhoi ./ GG.radi;
    equis(6, 6, :) = (n - 1.0) ./ GG.radi + n ./ GG.radi;

    % Calculate the equist matrix for each z value, vectorized
    equist(1, 1, :) = 1.0 ./ GG.radi + n ./ GG.radi;
    equist(1, 2, :) = 1.0 ./ GG.mui;
    equist(2, 1, :) = (n + 2.0) * (n - 1.0) .* GG.mui ./ GG.radi.^2;
    equist(2, 2, :) = -3.0 ./ GG.radi + n ./ GG.radi;
    
    % Apply GG.step directly to equis and equist matrices using broadcasting
    equis = equis .* reshape(GG.step, [1, 1, num_z]);  % Reshape step to 1x1xnum_z for broadcasting
    equist = equist .* reshape(GG.step, [1, 1, num_z]);  % Apply similarly for equist
end

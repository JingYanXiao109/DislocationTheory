 % ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
    %   !    this subroutine prepares initial values used for integration
    %   !    of the mantle, by transforming the integration results
    %   !    of the liquid core, through the core-mantle boundary conditions.
    %   !
    %   !    the 4 arguments are inputs and outputs:
    %   !
    %   !    inputs:
    %   !       initl(2,1) - initial values at the bottom of the liquid core
    %   !       suml(2,2)  - integration results of the liquid core
    %   !
    %   !    outputs:
    %   !       inits(6,3) - initial values at the bottom of the mantle
    %   !       sums(6,6)  - unit tensor to store the integration results
    %   !                    of the mantle
    %   !
    %   !  +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
function [inits, sums] = bndryls(suml, initl, GG)
    num_z = numel(GG.z);
    work = pagemtimes(suml, initl);

    % Initialize inits matrix with zeros
    inits = complex(zeros(6, 3, num_z));

    % Calculate initial values at the bottom of the mantle
    work11_reshaped = reshape(work(1, 1, :), [1,  numel(work(1, 1, :))]);
    work21_reshaped = reshape(work(2, 1, :), [1,  numel(work(2, 1, :))]);

    inits(2, 1, :) = -GG.constc .* GG.rhoi .*work11_reshaped;
    inits(5, 1, :) = work(1, 1, :);
    inits(6, 1, :) = work21_reshaped + GG.constb .* GG.rhoi ./ GG.gravi .* work11_reshaped;
    inits(1, 2, :) = 1.0;
    inits(2, 2, :) = GG.constc .* GG.rhoi .* GG.gravi;
    inits(6, 2, :) = -GG.constb .* GG.rhoi;
    inits(3, 3, :) = 1.0;

    % Initialize sums as a unit tensor
    sums = complex(repmat(eye(6), 1, 1, num_z));
end

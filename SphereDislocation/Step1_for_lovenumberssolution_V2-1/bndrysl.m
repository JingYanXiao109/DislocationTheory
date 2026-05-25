 % +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
    %   !    this subroutine prepares initial values used for integration
    %   !    of the liquid core, by transforming the integration results
    %   !    of the inner core, through the in-out core boundary conditions.
    %   !
    %   !    the 4 arguments are inputs and outputs:
    %   !
    %   !    inputs:
    %   !       inits(6,3) - initial values at the earth center
    %   !       sums(6,6)  - integration results of the inner core
    %   !
    %   !    outputs:
    %   !       initl(2,1) - initial values for liquid core
    %   !       suml(2,2)  - unit tensor to be instore integration results
    %   !
    %   !  +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
function [suml, initl] = bndrysl(inits, sums, GG)
    num_z = numel(GG.z);
    work = pagemtimes(sums, inits);

    % Initialize initl and suml for multiple z dimensions
    initl = complex(zeros(2, 1, num_z));
    suml = complex(repmat(eye(2), 1, 1, num_z));

    GG.consta_reshaped = reshape(GG.consta, [1, 1, numel(GG.consta)]);
    GG.constc_reshaped = reshape(GG.constc, [1, 1, numel(GG.constc)]);
    GG.rhoi_reshaped = reshape(GG.rhoi, [1, 1, numel(GG.rhoi)]);
    GG.gravi_reshaped = reshape(GG.gravi, [1, 1, numel(GG.gravi)]);

    % Calculate intermediate values
    a = work(2, 1, :) - GG.constc_reshaped .* GG.rhoi_reshaped .* (GG.gravi_reshaped .* work(1, 1, :) - work(5, 1, :));
    b = work(2, 2, :) - GG.constc_reshaped .* GG.rhoi_reshaped .* (GG.gravi_reshaped .* work(1, 2, :) - work(5, 2, :));
    c = work(2, 3, :) - GG.constc_reshaped .* GG.rhoi_reshaped .* (GG.gravi_reshaped .* work(1, 3, :) - work(5, 3, :));
    e = work(4, 1, :) ./ work(4, 3, :);
    f = work(4, 2, :) ./ work(4, 3, :);
    d = (a ./ c - e) ./ (b ./ c - f);
    g = -a ./ c + b ./ c .* d;
    h = GG.consta_reshaped ./ GG.gravi_reshaped;

    % Calculate initial values for liquid core
    initl(1, 1, :) = work(5, 1, :) - d .* work(5, 2, :) + g .* work(5, 3, :);
    initl(2, 1, :) = work(6, 1, :) - d .* work(6, 2, :) + g .* work(6, 3, :) + ...
                     (work(2, 1, :) - d .* work(2, 2, :) + g .* work(2, 3, :)) ./ h;

end

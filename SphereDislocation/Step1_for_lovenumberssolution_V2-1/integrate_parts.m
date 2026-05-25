function [GG, sums, sumst] = integrate_parts(part_type, n, sums, sumst, GG)
    % part_type: 'solid0', 'solidst', 'solidst1', 'liquid'
    if nargin < 5
        error('Not enough input arguments.');
    end
   
    % 
    switch part_type
        case 'solid0'
            coef_func = @coefis0;
        case 'solidst'
            coef_func = @coefis;
        case 'solidst1'
            coef_func = @coefis1;
        case 'liquid'
            coef_func = @coefil;
        otherwise
            error('Invalid part_type specified.');
    end
    

    work3 = sums;
    work3t = sumst;
    if strcmp(part_type, 'solid0')
        equis = coef_func(GG);
        equist = [];
    elseif strcmp(part_type, 'liquid')
        equis = coef_func(n, GG);
        equist = [];
    else
        [equis, equist] = coef_func(n, GG);
    end
    work6 = pagemtimes(equis,work3) / 2 + sums;
    work3 = work6;
    rongks = pagemtimes(equis,sums);
    if strcmp(part_type, 'solidst') || strcmp(part_type, 'solidst1')
        work6t = pagemtimes(equist,work3t) / 2 + sumst;
        work3t = work6t;
        rongkst = pagemtimes(equist,sumst);
    end
    [GG] = redata(2, GG);
    if strcmp(part_type, 'solid0')
        equis = coef_func(GG);
        equist = [];
    elseif strcmp(part_type, 'liquid')
        equis = coef_func(n, GG);
        equist = [];
    else
        [equis, equist] = coef_func(n, GG);
    end
    rongks = rongks + 2 * pagemtimes(equis,work6);
    work6 = pagemtimes(equis,work3) / 2 + sums;
    work3 = work6;
    if strcmp(part_type, 'solidst') || strcmp(part_type, 'solidst1')
        rongkst = rongkst + 2 * pagemtimes(equist,work6t);
        work6t =pagemtimes(equist,work3t) / 2 + sumst;
        work3t = work6t;
    end
    rongks = rongks + 2 * pagemtimes(equis,work6);
    work6 = pagemtimes(equis,work3) + sums;
    if strcmp(part_type, 'solidst') || strcmp(part_type, 'solidst1')
        rongkst = rongkst + 2 * pagemtimes(equist,work6t);
        work6t = pagemtimes(equist,work3t) + sumst;
    end
    [GG] = redata(4, GG);
    if strcmp(part_type, 'solid0')
        equis = coef_func(GG);
        equist = [];
    elseif strcmp(part_type, 'liquid')
        equis = coef_func(n, GG);
        equist = [];
    else
        [equis, equist] = coef_func(n, GG);
    end
    rongks = rongks + pagemtimes(equis,work6);
    if strcmp(part_type, 'solidst') || strcmp(part_type, 'solidst1')
        rongkst = rongkst + pagemtimes(equist,work6t);
    end

    % Update sums and sumst
    sums = sums + rongks / 6;
    if strcmp(part_type, 'solidst') || strcmp(part_type, 'solidst1')
        sumst = sumst + rongkst / 6;
    end
end
function [msum, icode] = wjng1(a, n, crt)
% Calculates sum of alternating series;
% sum = a(1) + a(2) + a(3) + ...
% icode = -1 : terms less than 20, direct sum instead of Euler transformation.
% icode = 0 : converged (alternating series)
% icode = 1 : not yet converged (alternating series)

    if n < 20
        icode = -1;
        msum = sum(a(1:n));
        return;
    end

    ratio = 1e7;
    m = 0;
    l = 0;

    work = zeros(30005, 1);
    work(1) = a(1);
    msum = 0.5 * a(1);

    while true
        mm = m + 2;
        jj = l + mm;
        if jj > n || mm > 30005
            icode = 1;
            return;
        end

        fnext = a(jj);
        for i = 1:mm
            tt = 0.5 * (work(i) + fnext);
            work(i) = fnext;
            fnext = tt;
        end
%         fnext = a(jj);
%         work_shifted = [fnext; work(1:end-1)];
%         work = 0.5 * (work + work_shifted);%0.5*(work(i) + workupdat(i))

        sold = msum;
        if abs(work(mm)) > abs(work(mm - 1))
            l = l + 1;
            msum = msum + work(mm);
        else
            m = m + 1;
            msum = msum + 0.5 * work(mm);
        end

        if sold == 0
            continue;
        end
        ratio = msum / sold - 1.0;

        if abs(ratio) >= crt
            continue; 
        end

        icode = 0;
        return;
    end
end

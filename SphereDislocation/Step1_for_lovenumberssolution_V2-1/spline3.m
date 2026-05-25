function u = spline3(n, x, y, m, t)
    % 
    a = zeros(n, 1);
    b = zeros(n, 1);
    c = zeros(n, 1);
    d = zeros(n, 1);
    u = zeros(m, 1);

    a(1) = 0.0;
    a(n) = 1.0;
    d(1) = 0.0;
    d(n) = 0.0;
    c(1) = -1.0;
    c(n) = 0.0;
    b(1) = 1.0;
    b(n) = -1.0;
    l = n - 1;

    for i = 2:l
        a(i) = (x(i) - x(i - 1)) / 6.0;
        c(i) = (x(i + 1) - x(i)) / 6.0;
        b(i) = 2.0 * (a(i) + c(i));
        d(i) = (y(i + 1) - y(i)) / (x(i + 1) - x(i)) - (y(i) - y(i - 1)) / (x(i) - x(i - 1));
    end
    c(1) = c(1) / b(1);
    d(1) = d(1) / b(1);

    for i = 2:n
        c(i) = c(i) / (b(i) - a(i) * c(i - 1));
        d(i) = (d(i) - a(i) * d(i - 1)) / (b(i) - a(i) * c(i - 1));
    end
    a(n) = d(n);

    for i = 1:l
        j = n - i;
        a(j) = d(j) - c(j) * a(j + 1);
    end

    for j1 = 1:m
        f = t(j1);
        for j2 = 1:n - 1
            if x(j2) <= f && f <= x(j2 + 1)
                break;
            end
        end
        e = x(j2 + 1) - x(j2);
        rr = (a(j2) * (x(j2 + 1) - f)^3 + a(j2 + 1) * (f - x(j2))^3) / 6.0 / e;
        ss = (x(j2 + 1) - f) * (y(j2) / e - a(j2) * e / 6.0);
        tt = (f - x(j2)) * (y(j2 + 1) / e - a(j2 + 1) * e / 6.0);
        u(j1) = rr + ss + tt;
    end

end

function green(depth, nup, sl, sm, dir)
    % Parameters
    maxn = 100005;
%     mlove = 100005;
    mangle = 105;
    sl = sl / 13080.0;
    sm = sm / 13080.0;
    g = 981.56;
    radis = 6371.0;
    beta = 2 * g *  radis;

    sr = (radis - depth) / radis;

    % Initialize arrays
    ni = (1:nup)';

    loveh = zeros(maxn, 1);
    loveh1 = zeros(maxn, 1);
    lovel = zeros(maxn, 1);
    lovel1 = zeros(maxn, 1);
    lovek = zeros(maxn, 1);
    lovek1 = zeros(maxn, 1);
    lovet = zeros(maxn, 1);
    lovet1 = zeros(maxn, 1);

    angle = [0.001, 0.002, 0.003, 0.004, 0.005, ...
         0.006, 0.007, 0.008, 0.009, 0.010, ...
         0.020, 0.030, 0.040, 0.050, 0.060, ...
         0.070, 0.080, 0.090, 0.100, 0.110, ...
         0.120, 0.130, 0.140, 0.150, 0.160, ...
         0.170, 0.180, 0.190, 0.200, 0.210, ...
         0.220, 0.230, 0.240, 0.250, 0.260, ...
         0.270, 0.280, 0.290, 0.300, 0.310, ...
         0.320, 0.330, 0.340, 0.350, 0.360, ...
         0.370, 0.380, 0.390, 0.400, 0.410, ...
         0.420, 0.430, 0.440, 0.450, 0.460, ...
         0.470, 0.480, 0.490, 0.500, 0.550, ...
         0.600, 0.650, 0.700, 0.750, 0.800, ...
         0.850, 0.900, 0.950, 1.000, 1.100, ...
         1.200, 1.300, 1.400, 1.500, 1.600, ...
         2.000, 2.500, 3.000, 4.000, 5.000, ...
         6.000, 7.000, 8.000, 9.000, 10.000, ...
         12.000, 16.000, 20.000, 25.000, 30.000, ...
         40.000, 50.000, 60.000, 70.000, 80.000, ...
         90.000, 100.000, 110.000, 120.000, 130.000, ...
         140.000, 150.000, 160.000, 170.000, 179.900];

    mangle = numel(angle);

    terr = 0;
    tecc = 0;
    teff = 0;
    tecf = 0;
    twcf = 0;
    twrc = 0;
    twrf = 0;


    % Define file paths
    inputfile = {fullfile(dir, 'dslov12.dat'), ...
                 fullfile(dir, 'dslov32.dat'), ...
                 fullfile(dir, 'dslov220.dat'), ...
                 fullfile(dir, 'dslov33.dat')};

    outputfile = {fullfile(dir, 'grnfn12.dat'), ...
                  fullfile(dir, 'grnfn32.dat'), ...
                  fullfile(dir, 'grnfn220.dat'), ...
                  fullfile(dir, 'grnfn33.dat')};



    

    for itype = 1:4
        % Open files
        fid_in = fopen(inputfile{itype}, 'r');
        fid_out = fopen(outputfile{itype}, 'w');
        
        % Read specific data for ITYPE 3 and 4
        if itype == 3 || itype == 4
            first_line = fgetl(fid_in);
            data = sscanf(first_line, '%d %f %f %f %f %f %f');
            nl = data(1);
            hn0 = data(2);
            hn01 = data(3);
            sl3 = data(4);
            sl4 = data(5);
            sl5 = data(6);
            sl6 = data(7);
        end

        % Read all data from the file into a matrix
        data = readmatrix(inputfile{itype});


        % Assign data to variables based on ITYPE
        if itype == 1 
            ni(2:nup) = data(:, 1);
            loveh(2:nup) = data(:, 2);
            loveh1(2:nup) = data(:, 3);
            lovel(2:nup) = data(:, 4);
            lovel1(2:nup) = data(:, 5);
            lovek(2:nup) = data(:, 6);
            lovek1(2:nup) = data(:, 7);
            lovet(2:nup) = data(:, 8);
            lovet1(2:nup) = data(:, 9);
        elseif itype == 2
            ni = data(:, 1);
            loveh = data(:, 2);
            loveh1 = data(:, 3);
            lovel = data(:, 4);
            lovel1 = data(:, 5);
            lovek = data(:, 6);
            lovek1 = data(:, 7);
            lovet = data(:, 8);
            lovet1 = data(:, 9);
        elseif itype == 3 || itype == 4 % Skip the first line for ITYPE=3 or 4
            ni = data(2:end, 1);
            loveh = data(2:end, 2);
            loveh1 = data(2:end, 3);
            lovel = data(2:end, 4);
            lovel1 = data(2:end, 5);
            lovek = data(2:end, 6);
            lovek1 = data(2:end, 7);
        end


        % Process angles
        for iangle = 1:mangle
            anglei = angle(iangle);

%             if anglei ~= 170.0
%                 continue;  % 跳过 anglei 为 0.4 时的计算
%             end

            err = 0.0;
            ecc = 0.0;
            eff = 0.0;
            ecf = 0.0;
            wcf = 0.0;
            wrc = 0.0;
            wrf = 0.0;

            % Initial values for Legendre functions
            ct = anglei * pi / 180.0;
            d = cos(ct / 30.0);
            x = cos(ct);
            y = sin(ct);
            c2 = cos(ct / 2.0);
            s2 = sin(ct / 2.0);
            co2 = cos(ct * 2.0);

            p = 0.0;
            pa = 1.0;
            pb = x;
            p1 = 1.0;
            p2 = d;
            pj = 0.0;

        
            yy1 = zeros(maxn, 1);
            yy2 = zeros(maxn, 1);
            yy3 = zeros(maxn, 1);
            yy4 = zeros(maxn, 1);

            yy6 = zeros(maxn, 1);
            yy7 = zeros(maxn, 1);
            yy8 = zeros(maxn, 1);


            iy1 = 1; iy2 = 1; iy3 = 1; iy4 = 1;
            iy6 = 1; iy7 = 1; iy8 = 1;

            if itype == 1
                kkk = 2;
            else
                kkk = 1;
            end

            % Summing up for every degree 'n'
            for n = kkk:nup
                % Since love numbers are nomalized, they should be
                % unnomalized. The following are unnomalizing factors, to
                % be used below:

                xn = n;

                h0   = loveh(n);
                hl0  = lovel(n);
                hk0  = lovek(n);
                hlt  = lovet(n);
                h01  = loveh1(n);
                hl01 = lovel1(n);
                hk01 = lovek1(n);
                hlt1 = lovet1(n);

               % Special treatment for Legendre functions begining with n = 2
                if kkk == 2 && n == 2
                    p = 1.0;
                    pa = x;
                    pb = 1.0 / 2.0 * (3.0 * x^2 - 1.0);
                    p1 = d;
                    p2 = 1.0 / 2.0 * (3.0 * d^2 - 1.0);
                    pii = 1.0;%substituting pi use pii
                    pj = -(2.0 * (1.0 + co2) / (1.0 - co2) + 2.0) * pa ...
                        + 4.0 * x / (1.0 - co2) * p;
                end

                % Calculating Legendre functions
                if anglei > 0.005%hinder strain skip
                    % for m = 0 :
                    pp = p;
                    p = pa;
                    pa = pb;
                    pb = ((2.0 * xn + 1.0) * x * pa - xn * p) / (xn + 1.0);
                    pd = xn / y * (x * pa - p);
                    pdd = xn / y^2 * (x * p - (xn * y^2 + 1.0) * pa);

                    % for m = 1 :
                    pn1 = -pd;
                    pn1d = 1.0 / y^2 * (-xn^2 * x^2 * pa ...
                        + (2.0 * xn^2 - 1.0) * x * p - (xn^2 - 1.0) * pp);
%                     pn1dd = xn / y^3 * (x * (-2.0 + xn^2 * y^2) * pa ...
%                         + (1.0 - xn - xn^2 + (1.0 + xn + xn^2) * x^2) * p);
                    pn1dd= xn / y^3 * (x * (-2.0 + xn * xn * y * y) * pa...
                            + (1.0 - xn - xn * xn + (1.0 + xn + xn * xn) *x *x) *p);



                    % for m = 2 :
                    pii = pj;
                    pj = -(2.0 * xn * (1.0 + co2) / (1.0 - co2) + xn * (xn + 1.0)) * pa ...
                        + 4.0 * xn * x / (1.0 - co2) * p;
                    pjd = 1.0 / y * (-(xn + 2.0) * pii + xn * x * pj);
                    pjdd = xn / y^4 * ((-4 * (xn + 1) + xn * (xn + 1)^2 * y^2 + 4 * (xn - 2) * x^2 ...
                        - xn^2 * (xn - 1) * x^2 * y^2) * pa + (2.0 * (1 + 3 * xn - xn^2) + (8 - 9 * xn - xn^2) * y^2 ...
                        + 2 * (xn^2 - 3 * xn + 5) * x^2) * x * p);
                end

                if anglei < 0.006
                    % for m = 0 :
                    pz1 = 1 - (xn * (1 + xn)) / 4.0 * ct^2 ...
                        + xn * (-2 + xn * (1 + 3 * xn * (2 + xn))) / 192.0 * ct^4;
                    pz2 = -(xn * (1 + xn)) / 2.0 * ct ...
                        + xn * (-2 + xn * (1 + 3 * xn * (2 + xn))) / 48.0 * ct^3;
                    pz3 = -xn * (1 + xn) / 2.0 + xn * (1 + xn) * (2 + xn + xn^2) / 16.0 * ct^2 ...
                        - (xn * (1 + xn) * (-8 + xn * (1 + xn) * (6 + xn + xn^2))) / 384.0 * ct^4;
                    pz4 = -xn * (1 + xn) / 2.0 + xn * (-2 + xn * (1 + 3 * xn * (2 + xn))) / 16.0 * ct^2 ...
                        - (xn * (1 + xn) * (8 + 5 * (-1 + xn) * xn * (1 + xn) * (2 + xn))) / 384.0 * ct^4;

                    % for m = 1 :
                    po1 = xn * (1 + xn) / 2.0 * ct - (xn * (-2 + xn * (1 + 3 * xn * (2 + xn)))) / 48.0 * ct^3;
                    po2 = xn * (1 + xn) / 2.0 - (xn * (-2 + xn * (1 + 3 * xn * (2 + xn)))) / 16.0 * ct^2 ... 
                        + xn * (1 + xn) * (8 + 5 * (-1 + xn) * xn * (1 + xn) * (2 + xn)) / 384.0 * ct^4;
                    po3 = -(xn * (-2 + xn * (1 + 3 * xn * (2 + xn)))) / 8.0 * ct ...
                        + xn * (1 + xn) * (8 + 5 * (-1 + xn) * xn * (1 + xn) * (2 + xn)) / 96.0 * ct^3;
                    po4 = (xn * (1 + xn)) / (2.0 * ct) ...
                        - (xn * (1 + xn) * (-2 + 3 * xn) * (5 + 3 * xn)) / 48.0 * ct ...
                        + xn * (1 + xn) * (296 + 15 * xn * (1 + xn) * (-22 + 5 * xn * (1 + xn))) / 5760.0 * ct^3;
                    po5 = (xn * (1 + xn)) / (2.0 * ct) ...
                        - (xn * (1 + xn) * (1 + 3 * xn) * (2 + 3 * xn)) / 48.0 * ct ...
                        + xn * (1 + xn) * (-184 + 15 * xn * (1 + xn) * (14 + 5 * xn * (1 + xn))) / 5760.0 * ct^3;
                    po6 = xn * (1 + xn) / 2.0 - ((-1 + xn) * xn * (1 + xn) * (2 + xn)) / 16.0 * ct^2 ...
                        + (-1 + xn) * xn * (1 + xn) * (2 + xn) * (-4 + xn + xn^2) / 384.0 * ct^4;
                    po7 = xn * (1 + xn) / 2.0 - (xn * (1 + xn) * (2 + xn + xn^2)) / 16.0 * ct^2 ...
                        + xn * (1 + xn) * (-8 + xn * (1 + xn) * (6 + xn + xn^2)) / 384.0 * ct^4;
                    po8 = (xn * (1 + xn)) / (2.0 * ct) ...
                        - (xn * (1 + xn) * (-10 + 3 * xn * (1 + xn))) / 48.0 * ct ...
                        + xn * (1 + xn) * (296 + 15 * xn * (1 + xn) * (-10 + xn + xn^2)) / 5760.0 * ct^3;
                    po9 = (xn * (1 + xn)) / (2.0 * ct) ...
                        - (xn * (1 + xn) * (2 + 3 * xn * (1 + xn))) / 48.0 * ct ...
                        + xn * (1 + xn) * (-184 + 15 * xn * (1 + xn) * (2 + xn + xn^2)) / 5760.0 * ct^3;
                    po10 = xn * (1 + xn) / 4.0 * ct - (xn * (1 + xn) * (-8 + 9 * xn * (1 + xn))) / 96.0 * ct^3;
                    po11 = xn * (1 + xn) / 4.0 * ct^2 + xn * (4 + xn - 6 * xn^2 - 3 * xn^3) / 96.0 * ct^4;
                    po12 = xn * (1 + xn) / 4.0 * ct - (xn * (1 + xn) * (-8 + 3 * xn * (1 + xn))) / 96.0 * ct^3;

                    % for m = 2 :
                    pt1 = (-1 + xn) * xn * (1 + xn) * (2 + xn) / 8.0 * ct^2 ...
                        - (xn * (1 + xn) * (-2 + xn + xn^2)^2) / 96.0 * ct^4;
                    pt2 = (-1 + xn) * xn * (1 + xn) * (2 + xn) / 4.0 * ct ...
                        - (xn * (1 + xn) * (-2 + xn + xn^2)^2) / 24.0 * ct^3;
                    pt3 = (-1 + xn) * xn * (1 + xn) * (2 + xn) / 4.0 ...
                        - (xn * (1 + xn) * (-2 + xn + xn^2)^2) / 8.0 * ct^2 ...
                        + (-1 + xn) * xn * (1 + xn) * (2 + xn) * (136 + 5 * xn * (1 + xn) * (-14 + 3 * xn * (1 + xn))) ...
                        / 1536.0 * ct^4;
                    pt4 = (-1 + xn) * xn * (1 + xn) * (2 + xn) / 4.0 ...
                        - ((-1 + xn) * xn * (1 + xn) * (2 + xn) * (-3 + xn + xn^2)) / 24.0 * ct^2 ...
                        + (-1 + xn) * xn * (1 + xn) * (2 + xn) * (168 + xn * (1 + xn) * (-74 + 9 * xn * (1 + xn))) ...
                        / 4608.0 * ct^4;
                    pt5 = (-1 + xn) * xn * (1 + xn) * (2 + xn) / 4.0 ...
                        - (xn^2 * (1 + xn)^2 * (-2 + xn + xn^2)) / 24.0 * ct^2 ...
                        + (-1 + xn) * xn * (1 + xn) * (2 + xn) * (-72 + xn * (1 + xn) ...
                        * (22 + 9 * xn * (1 + xn))) / 4608.0 * ct^4;
                    pt6 = (-1 + xn) * xn * (1 + xn) * (2 + xn) / 8.0 * ct ...
                        - ((-1 + xn) * xn * (1 + xn) * (2 + xn) * (-4 + xn + xn^2)) / 96.0 * ct^3;
                    pt7 = (-1 + xn) * xn * (1 + xn) * (2 + xn) / 8.0 * ct ...
                        - ((-1 + xn) * xn * (1 + xn) * (2 + xn) * (2 + xn + xn^2)) / 96.0 * ct^3;
                    pt8 = (-1 + xn) * xn * (1 + xn) * (2 + xn) / 8.0 ...
                        - ((-2 + xn) * (-1 + xn) * xn * (1 + xn) * (2 + xn) * (3 + xn)) / 96.0 * ct^2 ...
                        + (-2 + xn) * (-1 + xn) * xn * (1 + xn) * (2 + xn) * (3 + xn) * (-28 + 3 * xn * (1 + xn)) ...
                        / 9216.0 * ct^4;
                    pt9 = (-1 + xn) * xn * (1 + xn) * (2 + xn) / 8.0 ...
                        - (xn^2 * (1 + xn)^2 * (-2 + xn + xn^2)) / 96.0 * ct^2 ...
                        + (-1 + xn) * xn * (1 + xn) * (2 + xn) * (-72 + xn * (1 + xn) * (2 + 3 * xn * (1 + xn))) ...
                        / 9216.0 * ct^4;
                    pt10 = (-1 + xn) * xn * (1 + xn) * (2 + xn) / 8.0 * ct^2 ...
                        - ((-1 + xn) * xn * (1 + xn) * (2 + xn) * (-5 + 2 * xn * (1 + xn))) / 96.0 * ct^4;
                    pt11 = (-1 + xn) * xn * (1 + xn) * (2 + xn) / 16.0 * ct^3;
                    pt12 = (-1 + xn) * xn * (1 + xn) * (2 + xn) / 16.0 * ct^2 ...
                        - ((-1 + xn) * xn * (1 + xn) * (2 + xn) * (-5 + xn + xn^2)) / 192.0 * ct^4;
                end

                % for disk factor :
                p0 = p1;
                p1 = p2;
                p2 = ((2.0 * xn + 1.0) * d * p1 -xn * p0) / (xn + 1.0);
                if n > 0 
                    xx = (p2 - d * p1) / xn / (d - 1.0);
                end


                if anglei < 0.006%0.006strain
                    if itype == 1
                        % green strain
                        err = 2.0*sl/(sl+2.0*sm) * (2.0*h0 ...
                            - hl0*xn*(xn+1.0)) * pt1 * xx;
                        ecc = 2.0 * ( -hl0*pt3 - h0*pt1 ...
                            - 2.0*hlt*(pt2/y - x/y/y*pt1) ) * xx;
                        eff = 2.0 * ( -hl0*(x/y*pt2 - 4.0*pt1/y/y) ...
                            - h0*pt1 + 2.0*hlt/y*(pt2 - x/y*pt1) ) * xx;
                        ecf = ( 4.0*hl0/y*(-pt2 + x/y*pt1) ...
                            + hlt*(x/y*pt2 - 4.0*pt1/y/y - pt3) ) * xx;
                        % stokes strain
                        wcf = hlt * ( -4.0*pt1/y/y + x/y*pt2 + pt3 ) * xx;
                        wrc = 2.0 * ( (hl0-h0)*pt2 + 2.0*hlt*pt1/y ) * xx;
                        wrf = 2.0 * ( 2.0*(hl0-h0)*pt1/y + hlt*pt2 ) * xx;
                    elseif itype == 2
                        % green strain
                        err = 2.0*sl/(sl+2.0*sm) * (2.0*h0 ...
                            - hl0*xn*(xn+1.0)) * po1 * xx;
                        ecc = 2.0 * ( -hl0*po3 - h0*po1 ...
                            + hlt*(po2/y - x/y/y*po1) ) * xx;
                        eff = 2.0 * ( -hl0*(x/y*po2 - po1/y/y) ...
                            - h0*po1 - hlt/y*(po2 - x/y*po1) ) * xx;
                        ecf = ( 2.0*hl0/y*(-po2 + x/y*po1) ...
                            - hlt*(x/y*po2 - po1/y/y - po3) ) * xx;
                        % stokes strain
                        wcf = hlt * ( po1/y/y - x/y*po2 - po3 ) * xx;
                        wrc = 2.0 * ( (hl0-h0)*po2 - hlt*po1/y ) * xx;
                        wrf = 2.0 * ( (hl0-h0)*po1/y - hlt*po2 ) * xx;
                    elseif itype == 3 || itype == 4
                        % green strain
                        err = sl/(sl+2.0*sm) * ( -2.0*h0 ...
                            + hl0*xn*(xn+1.0) ) * pz1 * xx;
                        ecc = ( hl0*pz4 + h0*pz1 ) * xx;
                        eff = ( hl0*x/y*pz2 + h0*pz1 ) * xx;
                        ecf = 0.0;
                        % stokes strain
                        wcf = 0.0;
                        wrc = (h0 - hl0) * pz2 * xx;
                        wrf = 0.0;
                    end
                end

                if anglei > 0.005%0.005strain
                    if itype == 1
                        % green strain
                        err = 2.0*sl/(sl+2.0*sm) * (2.0*h0 - ...
                            hl0*xn*(xn+1.0)) * pj * xx;
                        ecc = 2.0 * ( -hl0*pjdd - h0*pj ...
                            - 2.0*hlt*(pjd/y - x/y/y*pj) ) * xx;
                        eff = 2.0 * ( -hl0*(x/y*pjd - 4.0*pj/y/y) ...
                            - h0*pj + 2.0*hlt/y*(pjd - x/y*pj) ) * xx;
                        ecf = ( 4.0*hl0/y*(-pjd + x/y*pj) ...
                            + hlt*(x/y*pjd - 4.0*pj/y/y - pjdd) ) * xx;
                        % stokes strain
                        wcf = hlt * ( -4.0*pj/y/y + x/y*pjd + pjdd ) * xx;
                        wrc = 2.0 * ( (hl0-h0)*pjd + 2.0*hlt*pj/y ) * xx;
                        wrf = 2.0 * ( 2.0*(hl0-h0)*pj/y + hlt*pjd ) * xx;
                    elseif itype == 2
                        % green strain
                        err = 2.0*sl/(sl+2.0*sm) * (2.0*h0 ...
                            - hl0*xn*(xn+1.0)) * pn1 * xx;
                        ecc = 2.0 * ( -hl0*pn1dd - h0*pn1 ...
                            + hlt*(pn1d/y - x/y/y*pn1) ) * xx;
                        eff = 2.0 * ( -hl0*(x/y*pn1d - pn1/y/y) ...
                            - h0*pn1 - hlt/y*(pn1d - x/y*pn1) ) * xx;
                        ecf = ( 2.0*hl0/y*(-pn1d + x/y*pn1) ...
                            - hlt*(x/y*pn1d - pn1/y/y - pn1dd) ) * xx;
                        % stokes strain
                        wcf = hlt * ( pn1/y/y - x/y*pn1d - pn1dd ) * xx;
                        wrc = 2.0 * ( (hl0-h0)*pn1d - hlt*pn1/y ) * xx;
                        wrf = 2.0 * ( (hl0-h0)*pn1/y - hlt*pn1d ) * xx;
                    elseif itype == 3 || itype == 4
                        % green strain
                        err = sl/(sl+2.0*sm) * ( -2.0*h0 ...
                            + hl0*xn*(xn+1.0) ) * pa * xx;
                        ecc = ( hl0*pdd + h0*pa ) * xx;
                        eff = ( hl0*x/y*pd + h0*pa ) * xx;
                        ecf = 0.0;
                        % stokes strain
                        wcf = 0.0;
                        wrc = (h0 - hl0) * pd * xx;
                        wrf = 0.0;
                    end
                end
                
                
                skipTo777 = false;

                % Update sums
                if (iy1 + 2) >= maxn || (iy2 + 2) >= maxn || (iy3 + 2) >= maxn 
                    skipTo777 = true;
                end

                if ~skipTo777
                   % Continue with calculations if conditions are not met
                    if err >= 0.0 && dsign(1.0, terr) ~= dsign(1.0, err)
                        iy1 = iy1 + 2;
                    end
                    if ecc >= 0.0 && dsign(1.0, tecc) ~= dsign(1.0, ecc)
                        iy2 = iy2 + 2;
                    end
                    if eff >= 0.0 && dsign(1.0, teff) ~= dsign(1.0, eff)
                        iy3 = iy3 + 2;
                    end
                    if ecf >= 0.0 && dsign(1.0, tecf) ~= dsign(1.0, ecf)
                        iy4 = iy4 + 2;
                    end

                    if wcf >= 0.0 && dsign(1.0, twcf) ~= dsign(1.0, wcf)
                        iy6 = iy6 + 2;
                    end
                    if wrc >= 0.0 && dsign(1.0, twrc) ~= dsign(1.0, wrc)
                        iy7 = iy7 + 2;
                    end
                    if wrf >= 0.0 && dsign(1.0, twrf) ~= dsign(1.0, wrf)
                        iy8 = iy8 + 2;
                    end


                    if err >= 0.0
                        yy1(iy1) = yy1(iy1) + err;
                    else
                        yy1(iy1 + 1) = yy1(iy1 + 1) + err;
                    end
                    if ecc >= 0.0
                        yy2(iy2) = yy2(iy2) + ecc;
                    else
                        yy2(iy2 + 1) = yy2(iy2 + 1) + ecc;
                    end
                    if eff >= 0.0
                        yy3(iy3) = yy3(iy3) + eff;
                    else
                        yy3(iy3 + 1) = yy3(iy3 + 1) + eff;
                    end
                    if ecf >= 0.0
                        yy4(iy4) = yy4(iy4) + ecf;
                    else
                        yy4(iy4 + 1) = yy4(iy4 + 1) + ecf;
                    end

                    if wcf >= 0.0
                        yy6(iy6) = yy6(iy6) + wcf;
                    else
                        yy6(iy6 + 1) = yy6(iy6 + 1) + wcf;
                    end
                    if wrc >= 0.0
                        yy7(iy7) = yy7(iy7) + wrc;
                    else
                        yy7(iy7 + 1) = yy7(iy7 + 1) + wrc;
                    end
                    if wrf >= 0.0
                        yy8(iy8) = yy8(iy8) + wrf;
                    else
                        yy8(iy8 + 1) = yy8(iy8 + 1) + wrf;
                    end

                    
    
                    terr = err;
                    tecc = ecc;
                    teff = eff;
                    tecf = ecf;

                    twcf = wcf;
                    twrc = wrc;
                    twrf = wrf;
                end

                
                if n == nup
                    % Euter's Transform to speed up convergence
                    [err, iepsi1] = wjng1(yy1, iy1 + 1, 1e-56);
                    [ecc, iepsi2] = wjng1(yy2, iy2 + 1, 1e-56);
                    [eff, iepsi3] = wjng1(yy3, iy3 + 1, 1e-56);
                    [ecf, iepsi4] = wjng1(yy4, iy4 + 1, 1e-56);

                    [wcf, iepsi6] = wjng1(yy6, iy6 + 1, 1e-56);
                    [wrc, iepsi7] = wjng1(yy7, iy7 + 1, 1e-56);
                    [wrf, iepsi8] = wjng1(yy8, iy8 + 1, 1e-56);

                    err2 = err;
                    ecc2 = ecc;
                    eff2 = eff;
                    ecf2 = ecf;

                    wcf2 = wcf;
                    wrc2 = wrc;
                    wrf2 = wrf;


                    % Note that: 0 degree of love number (hn0) for types 3,4 is considered
                    % In the following : (I. E. u = u + hn0).

                    if itype == 3 || itype == 4
                        err2 = err - hn0;
                        ecc2 = ecc + hn0;
                        eff2 = eff + hn0;
                        ecf2 = ecf;

                        wcf2 = wcf;
                        wrc2 = wrc;
                        wrf2 = wrf;
                    end

                    errsum = err2/radis;
                    eccsum = ecc2/radis;
                    effsum = eff2/radis;
                    ecfsum = ecf2/radis;

                    wcfsum = wcf2/radis;
                    wrcsum = wrc2/radis;
                    wrfsum = wrf2/radis;

                    % Output results into files
                    outangle = anglei;
                    if iangle == mangle
                        outangle = 180.0;
                    end
                    fprintf(fid_out, '%7.3f %14.6e %14.6e %14.6e %14.6e %14.6e %14.6e %14.6e\n',...
                        outangle, errsum, eccsum, effsum, ecfsum, wcfsum, wrcsum, wrfsum);
                end
            end
        end
        fclose(fid_in);
        fclose(fid_out);
    end
end


function result = dsign(a, b)
    if b == 0 
        if  1/b < 0 % 判断 b 是 -0 的情况
             result = -abs(a);
        else
            result = abs(a);
        end
    else
        result = abs(a) * sign(b);
    end
end






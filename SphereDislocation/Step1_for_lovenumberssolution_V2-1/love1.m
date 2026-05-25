function love = love1(course_folder, GG, ndepth, depth, deform)

  % 
   file1 = fullfile(course_folder, 'model1_incore.dat');
   file2 = fullfile(course_folder, 'model2_outcore.dat');
   file3 = fullfile(course_folder, 'model3_mantle.dat');

    % Constants
%    mstep = 200;
%    msdep = 20;
     num_z = numel(GG.z);     
     svdd = complex(zeros(ndepth, 6, 1, num_z));
     svtd = complex(zeros(ndepth, 6, 1, num_z));
     shtd = complex(zeros(ndepth, 6, 1, num_z));
     sums2d = complex(zeros(ndepth, 6, 6, num_z));
     sums3d = complex(zeros(ndepth, 6, 6, num_z));
     surinitst = complex(zeros(2, 1, num_z));
     love = complex(zeros(ndepth, 4, 8, num_z));

     n=1;

    % Read and process data for the inner core
    fid1 = fopen(file1, 'r');
    m = fscanf(fid1, '%d', 1); % Read the number of layers in the inner core
    data1 = fscanf(fid1, '%f', [8, 2*m])'; % Read data for each layer and transpose the matrix
    fclose(fid1);
    
    % Assign data to the mglobal structure
    GG.radius = data1(:, 1);
    GG.gravity = data1(:, 2);
    GG.rho = data1(:, 3);
    GG.lamdam = data1(:, 4);
    GG.mum = data1(:, 5);
    GG.muk = data1(:, 6);
    GG.etam = data1(:, 7);
    GG.etak = data1(:, 8);

     % Expand each parameter to (1:2*m, num_z)
    GG.radius = repmat(GG.radius, 1, num_z);
    GG.gravity = repmat(GG.gravity, 1, num_z);
    GG.rho = repmat(GG.rho, 1, num_z);
    GG.lamdam = repmat(GG.lamdam, 1, num_z);
    GG.mum = repmat(GG.mum, 1, num_z);
    GG.muk = repmat(GG.muk, 1, num_z);
    GG.etam = repmat(GG.etam, 1, num_z);
    GG.etak = repmat(GG.etak, 1, num_z);

    [GG] = elame2velame(2*m, GG);
        
    for ii = 1:m
        ij = round((GG.radius(2*ii, 1) - GG.radius(2*ii - 1, 1)) / 0.1);
        for jj = 1:ij
            GG.ii = ii;
            GG.jj = jj;
            GG.ij = ij;
            [GG] = redata(1, GG);
            if ii == 1 && jj == 1
               [inits, initst, sums, sumst] = initial(n,GG);
            end
            [GG, sums, sumst] = integrate_parts('solidst', n, sums, sumst, GG);
        end
    end

    % Read and process data for outer core
    fid2 = fopen(file2, 'r');
    m = fscanf(fid2, '%d', 1);  % Read the number of layers in the outer core
    data2 = fscanf(fid2, '%f', [8, 2*m])';  % Read data for each layer and transpose the matrix
    fclose(fid2);
    
    % Assign data to the mglobal structure
    GG.radius = data2(:, 1);
    GG.gravity = data2(:, 2);
    GG.rho = data2(:, 3);
    GG.lamdam = data2(:, 4);
    GG.mum = data2(:, 5);
    GG.muk = data2(:, 6);
    GG.etam = data2(:, 7);
    GG.etak = data2(:, 8);
    GG.lamda = complex(GG.lamdam(1:2*m), 0);  % Convert to complex
    GG.mu = complex(GG.mum(1:2*m), 0);       % Convert to complex

     % Expand each parameter to (1:2*m, num_z)
    GG.radius = repmat(GG.radius, 1, num_z);
    GG.gravity = repmat(GG.gravity, 1, num_z);
    GG.rho = repmat(GG.rho, 1, num_z);
    GG.lamdam = repmat(GG.lamdam, 1, num_z);
    GG.mum = repmat(GG.mum, 1, num_z);
    GG.muk = repmat(GG.muk, 1, num_z);
    GG.etam = repmat(GG.etam, 1, num_z);
    GG.etak = repmat(GG.etak, 1, num_z);
    GG.lamda = repmat(GG.lamda, 1, num_z);
    GG.mu = repmat(GG.mu, 1, num_z);

    for ii = 1:m
        ij = round((GG.radius(2*ii, 1) - GG.radius(2*ii - 1, 1)) / 0.1);
        for jj = 1:ij
            GG.ii = ii;
            GG.jj = jj;
            GG.ij = ij;
            [GG] = redata(1, GG);
            if ii == 1 && jj == 1
               [suml, initl] = bndrysl(inits, sums,GG);
            end
            [GG, suml] = integrate_parts('liquid', n, suml, [], GG);
        end
    end

    [inits1, sums] = bndryls(suml, initl, GG);
        
    % Read and process data from the core-mantle boundary to the surface
    fid3 = fopen(file3, 'r');
    m = fscanf(fid3, '%d', 1);  % Read the number of layers
    data3 = fscanf(fid3, '%f', [8, 2*m])';  % Read data for each layer and transpose the matrix
    fclose(fid3);
    
    % Assign data to the mglobal structure
    GG.radius = data3(:, 1);
    GG.gravity = data3(:, 2);
    GG.rho = data3(:, 3);
    GG.lamdam = data3(:, 4);
    GG.mum = data3(:, 5);
    GG.muk = data3(:, 6);
    GG.etam = data3(:, 7);
    GG.etak = data3(:, 8);

     % Expand each parameter to (1:2*m, num_z)
    GG.radius = repmat(GG.radius, 1, num_z);
    GG.gravity = repmat(GG.gravity, 1, num_z);
    GG.rho = repmat(GG.rho, 1, num_z);
    GG.lamdam = repmat(GG.lamdam, 1, num_z);
    GG.mum = repmat(GG.mum, 1, num_z);
    GG.muk = repmat(GG.muk, 1, num_z);
    GG.etam = repmat(GG.etam, 1, num_z);
    GG.etak = repmat(GG.etak, 1, num_z);

    [GG] = elame2velame(2*m, GG);
        
    for ii = 1:m
        ij = round((GG.radius(2*ii, 1) - GG.radius(2*ii - 1, 1)) / 0.1);
        for jj = 1:ij
            GG.ii = ii;
            GG.jj = jj;
            GG.ij = ij;
            [GG] = redata(1, GG);
            if ii == 1 && jj == 1
                [inits, initst, sums, sumst] = initial(n, GG);
            end
            [GG, sums, sumst] = integrate_parts('solidst', n, sums, sumst, GG);
            if abs(6371.0 - GG.radi * 6371.0 - deform) < 0.01
                sums4 = sums;
                sumst4 = sumst;
            end
            for idepth = 1:ndepth
                if abs(6371.0 - GG.radi * 6371.0 - depth(idepth)) < 0.01
                    [svd, svdt] = dislo(2, n ,GG);
                    [svt, svtt] = dislo(3, n ,GG);
                    [sht, shtt] = dislo(4, n ,GG);
                 
                    sums2d(idepth, :, :, :) = sums;
                    svdd(idepth, :, :, :) = svd;
                    svtd(idepth, :, :, :) = svt;
                    shtd(idepth, :, :, :) = sht;
                end
            end
        end
    end

    % Read and process data from the core-mantle boundary to the surface
    fid4 = fopen(file3, 'r');
    m = fscanf(fid4, '%d', 1);  % Read the number of layers
    data4 = fscanf(fid4, '%f', [8, 2*m])';  % Read data for each layer and transpose the matrix
    fclose(fid4);
    
    % Reverse the order of the rows
    data4 = flipud(data4);
    
    % Assign data to the mglobal structure
    GG.radius = data4(:, 1);
    GG.gravity = data4(:, 2);
    GG.rho = data4(:, 3);
    GG.lamdam = data4(:, 4);
    GG.mum = data4(:, 5);
    GG.muk = data4(:, 6);
    GG.etam = data4(:, 7);
    GG.etak = data4(:, 8);

    % Expand each parameter to (1:2*m, num_z)
    GG.radius = repmat(GG.radius, 1, num_z);
    GG.gravity = repmat(GG.gravity, 1, num_z);
    GG.rho = repmat(GG.rho, 1, num_z);
    GG.lamdam = repmat(GG.lamdam, 1, num_z);
    GG.mum = repmat(GG.mum, 1, num_z);
    GG.muk = repmat(GG.muk, 1, num_z);
    GG.etam = repmat(GG.etam, 1, num_z);
    GG.etak = repmat(GG.etak, 1, num_z);

    [GG] = elame2velame(2*m, GG);
    
    for ii = 1:m
        ij = round((GG.radius(2*ii - 1, 1) - GG.radius(2*ii, 1)) / 0.1);
        for jj = 1:ij
            GG.ii = ii;
            GG.jj = jj;
            GG.ij = ij;
            [GG] = redata(1, GG);
            if ii == 1 && jj == 1
                sums = complex(repmat(eye(6), 1, 1, num_z));
                sumst = complex(repmat(eye(2), 1, 1, num_z));
            end

            [GG, sums, sumst] = integrate_parts('solidst1', n, sums, sumst, GG);

            if abs(6371.0 - GG.radi(1) * 6371.0 - deform) < 0.01
                sums5 = sums;
                sumst5 = sumst;
            end

            if deform < 0.01
                sums5 = complex(repmat(eye(6), 1, 1, num_z));
                sumst5 = complex(repmat(eye(2), 1, 1, num_z));
            end
            for idepth = 1:ndepth
                if abs(6371.0 - GG.radi(1) * 6371.0 - depth(idepth)) < 0.01
                    sums3d(idepth, :, :, :) = sums;
                end
            end
        end
    end

    % Solve the constant coefficient
    for idepth = 1:ndepth
        sums2(1:6, 1:6, :) = sums2d(idepth, 1:6, 1:6, :);
        sums3(1:6, 1:6, :) = sums3d(idepth, 1:6, 1:6, :);  
        svd(1:6, 1:1, :) = svdd(idepth, 1:6, 1:1, :);
        svt(1:6, 1:1, :) = svtd(idepth, 1:6, 1:1, :);
        sht(1:6, 1:1, :) = shtd(idepth, 1:6, 1:1, :);

        surfa1 = pagemtimes(sums2, inits1);
        surinits = complex(zeros(6, 3, num_z));
        surinits(1, 1, :) = 1.0;
        surinits(3, 2, :) = 1.0;
        surinits(5, 3, :) = 1.0;
        surfa2 = pagemtimes(sums3, surinits);
      
        surfa3(1:6, 1:3, :) = surfa1(1:6, 1:3, :);
        surfa3(1:6, 4:6, :) = surfa2(1:6, 1:3, :);
       
        for ijs = 2:4
            switch ijs
                case 2
                      source = svd;
                case 3
                      source = svt;
                case 4
                      source = sht;
            end

            aaa = surfa3(1:5, 1:5, :);
            bbb = source(1:5, 1, :);

            [bbb,kwji] = gs4c(aaa, bbb, 1e-30);
        
            coefs1 = -1.0 * bbb(1:3, :, :);
            coefs2 = [bbb(4:5, :, :); zeros(1, 1, num_z)];
        
            if depth(idepth) < deform
                values = ((6371.0 - deform) / (6371.0 - depth(idepth)))^n;
                surfa4 = pagemtimes(sums4, inits1);
                surfat4 = pagemtimes(sumst4, initst);
                ylove = pagemtimes(surfa4, coefs1) .* values;
            else
                values = ((6371.0 - deform) / (6371.0 - depth(idepth)))^n;
                surfa5 = pagemtimes(sums5, surinits);
                surfat5 = pagemtimes(sumst5, surinitst);
                ylove = pagemtimes(surfa5, coefs2) ./ values;
            end
    
            ylovet1 = zeros(1, num_z);
            ylovet2 =  zeros(1, num_z);

            if ijs == 2
                sb = 3438.3 / 6371.0;
                dpth = (6371.0 - depth(idepth)) / 6371.0;
                tor = -3.0 / 16.0 / pi / dpth^3 * (dpth^5 - sb^5) / (1.0 - sb^5);
                c1 = tor / 6371.0;
                c2 = (1 - dpth^5) / (sb^5 - dpth^5) * c1;
                if depth(idepth) >= deform
                    ylovet1 = c1 * (6371.0 - deform);
                else
                    ylovet1 = c2 * (6371.0 - deform);
                end
                ylovet1 = repmat(ylovet1, 1, num_z);
                ylovet2 =  zeros(1, num_z);
            end
            love(idepth, ijs, 1:6, :) = ylove;
            love(idepth, ijs, 7, :) = ylovet1;
            love(idepth, ijs, 8, :) = ylovet2;
        end
            love(idepth, 1, 1:8, :) = 0;
    end
end

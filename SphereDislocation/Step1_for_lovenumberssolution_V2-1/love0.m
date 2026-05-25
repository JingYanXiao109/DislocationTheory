function love = love0(course_folder, GG, ndepth, depth, deform)

  % 
   file1 = fullfile(course_folder, 'model1_incore.dat');
   file2 = fullfile(course_folder, 'model2_outcore.dat');
   file3 = fullfile(course_folder, 'model3_mantle.dat');

   % Constants
%   mstep = 200;
%   msdep = 20;
    num_z = numel(GG.z);
    source = complex(zeros(2, 1, num_z));
    sums2d = complex(zeros(ndepth, 2, 2, num_z));
    sums3d = complex(zeros(ndepth, 2, 2, num_z));
    svtd = complex(zeros(ndepth, 2, 1, num_z));
    shtd = complex(zeros(ndepth, 2, 1, num_z));
    love = complex(zeros(ndepth, 4, 8, num_z));

    n = 0;

    % Read and process inner core data
    fid1 = fopen(file1, 'r');
    m = fscanf(fid1, '%d', 1);  % Read the number of layers
    data1 = fscanf(fid1, '%f', [8, 2*m])';  % Read data for each layer and transpose the matrix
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

    [GG] = elame2velame(2*m,GG);  
    
    % Process inner core data
    for ii = 1:m
        ij = round((GG.radius(2*ii, 1) - GG.radius(2*ii - 1, 1)) / 0.1);
        for jj = 1:ij
            GG.ii = ii;
            GG.jj = jj;
            GG.ij = ij;
            [GG] = redata(1, GG);
            if ii == 1 && jj == 1
                [inits,sums] = initi0(n,GG);
            end
            [GG, sums] = integrate_parts('solid0', n, sums, [], GG);
        end
    end

    initl =  pagemtimes(sums, inits);
    suml = complex(repmat(eye(2), 1, 1, num_z));
    
    % Read and process outer core data
    fid2 = fopen(file2, 'r');
    m = fscanf(fid2, '%d', 1);  % Read the number of layers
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
    GG.lamda = complex(GG.lamdam(1:2*m), 0);
    GG.mu = complex(GG.mum(1:2*m), 0);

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
        ij = round((GG.radius(2*ii,1) - GG.radius(2*ii - 1,1)) / 0.1);
        for jj = 1:ij
            GG.ii = ii;
            GG.jj = jj;
            GG.ij = ij;
            [GG]  = redata(1, GG);
            [GG, suml] = integrate_parts('liquid', n, suml, [], GG);
        end
    end
    
    inits1 = pagemtimes(suml, initl);
    
    % Read mantle data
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
        
    [GG] = elame2velame(2*m,GG);

    % Process mantle data
    for ii = 1:m
        ij = round((GG.radius(2*ii,1) - GG.radius(2*ii - 1,1)) / 0.1);
        for jj = 1:ij
            GG.ii = ii;
            GG.jj = jj;
            GG.ij = ij;
            [GG]   = redata(1, GG);
            if ii == 1 && jj == 1
                [inits,sums] = initi0(n,GG);
            end
            [GG, sums] = integrate_parts('solid0', n, sums, [], GG);
            if abs(6371.0 - GG.radi * 6371.0 - deform) < 0.01
                sums4 = sums;
            end
            for idepth = 1:ndepth
                if abs(6371.0 - GG.radi(1) * 6371.0 - depth(idepth)) < 0.01
                    sums2d(idepth, :, :, :) = sums;
                    svt = dislo0(3, GG);
                    sht = dislo0(4, GG);
                    svtd(idepth, :, :, :) = svt;
                    shtd(idepth, :, :, :) = sht;
                end
            end
        end
    end

   % Read mantle data (from surface to core-mantle boundary)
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
        
    [GG] = elame2velame(2*m , GG);

    % Process data from surface to core-mantle boundary
    for ii = 1:m
        ij = round((GG.radius(2*ii - 1, 1) - GG.radius(2*ii, 1)) / 0.1);
        for jj = 1:ij
            GG.ii = ii;
            GG.jj = jj;
            GG.ij = ij;
            [GG]  = redata(1,GG);
            if ii == 1 && jj == 1
                sums = complex(repmat(eye(2), 1, 1, num_z));
            end
            [GG, sums] = integrate_parts('solid0', n, sums, [], GG);
            if abs(6371.0 - GG.radi(1) * 6371.0 - deform) < 0.01
                sums5 = sums;
            end
            if deform < 0.01
                sums5 = complex(repmat(eye(2), 1, 1, num_z));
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
        sums2(1:2, 1:2, :) = sums2d(idepth, 1:2, 1:2, : );
        sums3(1:2, 1:2, :) = sums3d(idepth, 1:2, 1:2, :);
        svt(1:2, 1:1, :) = svtd(idepth, 1:2, 1:1, :);
        sht(1:2, 1:1, :) = shtd(idepth, 1:2, 1:1, :);
         
        surfa1 = pagemtimes(sums2, inits1);
        surinits = complex(repmat(zeros(2, 1), 1, 1, num_z));
        surinits(1, 1, :) = 1.0;
        surfa2 = pagemtimes(sums3, surinits);                                                                
    
        surfa3(1:2, 1, :) = surfa1(1:2, 1, :);
        surfa3(1:2, 2, :) = surfa2(1:2, 1, :);

        for ijs = 3:4
            switch ijs
                case 3
                      source = svt;
                case 4
                      source = sht;
            end
            aaa = surfa3;
            bbb = source;
            [bbb, kwji] = gs4c(aaa, bbb, 1e-30);
    
            coefs1 = -1.0 * bbb(1, 1, :);
            coefs2 = bbb(2, 1, :);

            if depth(idepth) < deform
                surfa4 = pagemtimes(sums4, inits1);
                ylove1 = pagemtimes(surfa4(1, 1, :) , coefs1);
                ylove2 = pagemtimes(surfa4(2, 1, :) , coefs1);
            else
                surfa5 = pagemtimes(sums5, surinits);
                ylove1 = pagemtimes(surfa5(1, 1), coefs2);
                ylove2 = pagemtimes(surfa5(2, 1), coefs2);
            end  
            love(idepth, ijs, 1, :) = ylove1;
            love(idepth, ijs, 2, :) = ylove2;
            love(idepth, ijs, 3:8, :) = 0;
        end
        love(idepth, 1, 1:8,  :) = 0;
        love(idepth, 2, 1:8, :) = 0;
    end
end

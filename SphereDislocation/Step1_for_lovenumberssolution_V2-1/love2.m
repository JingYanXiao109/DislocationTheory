function love = love2(course_folder, nd, GG, ndepth, depth, deform)

   file1 = fullfile(course_folder, 'model1_incore.dat');
   file2 = fullfile(course_folder, 'model2_outcore.dat');
   file3 = fullfile(course_folder, 'model3_mantle.dat');

    % Constants
%     msdep = 20;
    num_z = numel(GG.z);
    sums2d = complex(zeros(ndepth, 6, 6, num_z));
    sumst2d = complex(zeros(ndepth, 6, 6, num_z));
    sums3d = complex(zeros(ndepth, 6, 6, num_z));
    sumst3d = complex(zeros(ndepth, 6, 6, num_z));
    sssd = complex(zeros(ndepth, 6, 1, num_z));
    svdd = complex(zeros(ndepth, 6, 1, num_z));
    svtd = complex(zeros(ndepth, 6, 1, num_z));
    shtd = complex(zeros(ndepth, 6, 1, num_z));
    ssstd = complex(zeros(ndepth, 2, 1, num_z));
    svdtd = complex(zeros(ndepth, 2, 1, num_z));
    svttd = complex(zeros(ndepth, 2, 1, num_z));
    shttd = complex(zeros(ndepth, 2, 1, num_z));
    source = complex(zeros(6, 1, num_z));
    sourcet = complex(zeros(2, 1, num_z));
    ylove = complex(zeros(6, 1, num_z));
    ylovet1 = zeros(1, num_z);
    ylovet2 = zeros(1, num_z);
    love = complex(zeros(ndepth, 4, 8, num_z));


    n = nd;

    % Read and process data for inner core
    fid1 = fopen(file1, 'r');
    m = fscanf(fid1, '%d', 1);
    data1 = fscanf(fid1, '%f', [8, 2*m])';
    fclose(fid1);
    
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
   
    % Vectorized loop
    for ii = 1:m
        ij = round((GG.radius(2*ii, 1) - GG.radius(2*ii - 1, 1)) / 0.1);
        for jj = 1:ij
         GG.ii = ii;
         GG.jj = jj;
         GG.ij = ij;
         [GG] = redata(1,GG);
         if ii == 1 && jj == 1
            [inits, initst, sums, sumst] = initial(n,GG);
         end
         [GG, sums, sumst] = integrate_parts('solidst', n, sums, sumst, GG);
        end
    end

    % Read and process data for outer core
    fid2 = fopen(file2, 'r');
    m = fscanf(fid2, '%d', 1);
    data2 = fscanf(fid2, '%f', [8, 2*m])';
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
                [suml, initl] = bndrysl(inits, sums ,GG);
            end
            [GG, suml] = integrate_parts('liquid', n, suml, [], GG);
        end
    end
    [inits1, sums] = bndryls(suml, initl, GG);

    % Read and process data from the core-mantle boundary to the surface
    fid3 = fopen(file3, 'r');
    m = fscanf(fid3, '%d', 1);
    data3 = fscanf(fid3, '%f', [8, 2*m])';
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
        ij = round((GG.radius(2 * ii, 1) - GG.radius(2 * ii - 1, 1)) / 0.1);  
        for jj = 1:ij
            GG.ii = ii;
            GG.jj = jj;
            GG.ij = ij;
            [GG] = redata(1, GG);
            if ii == 1 && jj == 1
                [inits, initst, sums, sumst] = initial(n ,GG);
            end
            [GG, sums, sumst] = integrate_parts('solidst', n, sums, sumst, GG);
            if abs(6371.0 - GG.radi(1) * 6371.0 - deform) < 0.01
                sums4 = sums;
                sumst4 = sumst;
            end
            for idepth = 1:ndepth
                if abs(6371.0 - GG.radi(1) * 6371.0 - depth(idepth)) < 0.01
                    [sss, ssst] = dislo(1, n, GG);
                    [svd, svdt] = dislo(2, n, GG);
                    [svt, svtt] = dislo(3, n, GG);
                    [sht, shtt] = dislo(4, n, GG);
                    sums2d(idepth, :, :, :) = sums;
                    sssd(idepth, :, :, :) = sss;
                    svdd(idepth, :, :, :) = svd;
                    svtd(idepth, :, :, :) = svt;
                    shtd(idepth, :, :, :) = sht;
                    sumst2d(idepth,1:2,1:2, :) = sumst(1:2, 1:2, :); 
                    ssstd(idepth, :, :, :) = ssst;
                    svdtd(idepth, :, :, :) = svdt;
                    svttd(idepth, :, :, :) = svtt;
                    shttd(idepth, :, :, :) = shtt;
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
                    sumst3d(idepth,1:2,1:2, :) = sumst(1:2, 1:2, :);
                end
            end
         end
     end


    % SOLVE THE CONSTANT COEFFICIENT    
     for idepth = 1:ndepth
         sums2(1:6, 1:6, :) = sums2d(idepth, 1:6, 1:6, :);
         sums3(1:6, 1:6, :) = sums3d(idepth, 1:6, 1:6, :);
         sss(1:6, 1:1, :) = sssd(idepth, 1:6, 1:1, :);
         svd(1:6, 1:1, :) = svdd(idepth, 1:6, 1:1, :);
         svt(1:6, 1:1, :) = svtd(idepth, 1:6, 1:1, :);
         sht(1:6, 1:1, :) = shtd(idepth, 1:6, 1:1 , :); 

         sumst2(1:2, 1:2, :) = sumst2d(idepth, 1:2, 1:2, :);
         sumst3(1:2, 1:2, :) = sumst3d(idepth, 1:2, 1:2, :);

         ssst(1:2, 1:1, :) = ssstd(idepth, 1:2, 1:1, :);
         svdt(1:2, 1:1, :) = svdtd(idepth, 1:2, 1:1, :);
         svtt(1:2, 1:1, :) = svttd(idepth, 1:2, 1:1, :);
         shtt(1:2, 1:1, :) = shttd(idepth, 1:2, 1:1, :);

        % 
        if n <= 1000
            surfa1 = pagemtimes(sums2, inits1);
        else
            surfa1 = pagemtimes(sums2, inits);
        end
        surfat1 = pagemtimes(sumst2, initst);
    
        surinits = complex(zeros(6, 3, num_z));
        surinitst = complex(zeros(2, 1, num_z));
        surinits(1, 1, :) = 1.0;
        surinits(3, 2, :) = 1.0;
        surinits(5, 3, :) = 1.0;
        surinitst(1, 1, :) = 1.0;

        surfa2 = pagemtimes(sums3, surinits);
        surfat2 = pagemtimes(sumst3, surinitst);
    
        % 合并 surfa1, surfa2 和 surfat1, surfat2
        surfa3 = [surfa1, surfa2];
        surfat3 = [surfat1, surfat2];
        
        % 遍历每个ijs值
        for ijs = 1:4
            % 根据ijs的值选择对应的源项
            switch ijs
                case 1
                    source = sss;
                    sourcet = ssst;
                case 2
                    source = svd;
                    sourcet = svdt;
                case 3
                    source = svt;
                    sourcet = svtt;
                case 4
                    source = sht;
                    sourcet = shtt;
            end

            aaa = surfa3(1:6, 1:6, :);
            bbb = source(1:6, 1, :);

            [bbb, ~] = gs4c(aaa, bbb, 1e-50);    

            coefs1 = -1.0 * bbb(1:3, :, :);
            coefs2 = bbb(4:6, :, :);

            aaat = surfat3(1:2, 1:2, :);
            bbbt = sourcet(1:2, 1, :);

            [bbbt, ~] = gs4c(aaat, bbbt, 1e-50);

            coefst1 = -1.0 * bbbt(1, 1, :);
            coefst2 = bbbt(2, 1, :);

            if depth(idepth) < deform
                values = ((6371.0 - deform) / (6371.0 - depth(idepth)))^n;
                if n <= 1000
                    surfa4 = pagemtimes(sums4, inits1);
                else
                    surfa4 = pagemtimes(sums4, inits);
                end
                surfat4 = pagemtimes(sumst4, initst);
                ylove = pagemtimes(surfa4, coefs1) .* values;  
                ylovet1 = pagemtimes(surfat4(1, 1, :), coefst1) .* values;
                ylovet2 = pagemtimes(surfat4(2, 1, :), coefst1) .* values;
            elseif depth(idepth) >= deform
                values = ((6371.0 - deform) / (6371.0 - depth(idepth)))^n;
                surfa5 = pagemtimes(sums5, surinits);
                surfat5 = pagemtimes(sumst5, surinitst);
                ylove = pagemtimes(surfa5, coefs2) ./ values;
                ylovet1 = pagemtimes(surfat5(1, 1, :), coefst2) ./ values;
                ylovet2 = pagemtimes(surfat5(2, 1, :), coefst2) ./ values;
            end
            
            love(idepth, ijs, 1:6, :) = ylove;
            love(idepth, ijs, 7, :) = ylovet1;
            love(idepth, ijs, 8, :) = ylovet2;
        end
     end

end

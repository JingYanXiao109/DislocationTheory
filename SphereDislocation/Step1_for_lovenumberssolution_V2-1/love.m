function love(base_folder)
    % 
    input_folder1 = fullfile(base_folder, 'input');
    input_folder2 = fullfile(base_folder, 'output');
    output_folder = fullfile(base_folder, 'output');


    % input.dat
    input_file = fullfile(input_folder1, 'input.dat');
    fid = fopen(input_file, 'r');

    % 
    if fid == -1
        error('file cannot be opened');
    end
    
    % ndepth
    fgetl(fid); 
    line = fgetl(fid);
    ndepth0 = line;
    ndepth = str2double(ndepth0);
    
    % depth 
    fgetl(fid);
    depth = zeros(ndepth, 1);
    for i = 1:ndepth
        line = fgetl(fid);
        depth(i) = str2double(line);
    end
    
    % deform
    fgetl(fid);
    line = fgetl(fid);
    deform0 = line;
    deform = str2double(deform0);
    
    %  nup
    fgetl(fid);
    line = fgetl(fid);
    nup0 = line;
    nup = str2double(nup0);
    
    fclose(fid);

    % 
    mdeg = zeros(1000, 1);
    degm = zeros(1000, 1);
    y = zeros(1000, ndepth, 8);
    y0 = zeros(ndepth, 8);

    % m;md
    for j = 0:385
        if j <= 100
            n = j;
        elseif j <= 195
            n = 100 + 20 * (j - 100);
        elseif j <= 255
            n = 2000 + 50 * (j - 195);
        elseif j <= 305
            n = 5000 + 100 * (j - 255);
        else
            n = 10000 + 500 * (j - 305);
        end
        if nup >= n
            m = j;
            md = n;
        end
    end

    m1 = m;
    n1 = md;

    love_files = {'love12.dat', 'love32.dat', 'love220.dat', 'love33.dat'};
    ds_files = {'dslov12.dat', 'dslov32.dat', 'dslov220.dat', 'dslov33.dat'};

    for k = 1:length(love_files)
        love_file_path = fullfile(input_folder2, love_files{k});
        data = readmatrix(love_file_path, 'FileType', 'text');
        
        if k == 1
            m_range = m - 1;
            n_range = n - 1;
        elseif k == 2
            m_range = m;
            n_range = n;
        end

        if k <= 2
            for i = 1:m_range
                mdeg(i) = data((i-1)*ndepth + 1, 1);
            end

            for i = 1:m_range
                for j = 1:ndepth
                    for l = 1:8
                        y(i, j, l) = data((i-1)*ndepth + j, 2 + l);
                    end
                end
            end
        
            % degm
            degm = mdeg;
            
            % ndeg  degn
            if k == 1
                ndeg = (1:n_range) + 1;
            else
                ndeg = 1:n_range;
            end
            degn = ndeg;

            % 
            ds_output_path = fullfile(output_folder, ds_files{k});
            fid_output = fopen(ds_output_path, 'w');
            for j = 1:ndepth
                if depth(j) >= deform
                    factor = (6371.0 - deform) / (6371.0 - depth(j));
                else
                    factor = (6371.0 - depth(j)) / (6371.0 - deform);
                end
                fprintf(fid_output, '%10.2f%10.2f%10d%10d\n', depth(j), deform, m1, n1);

                switch love_files{k}
                    case 'love12.dat'
                        processLOVE12(fid_output, m1, n1, degm, degn, y, j, factor);
                    case 'love32.dat'
                        processLOVE32(fid_output, m1, n1, degm, degn, y, j, factor);
                end
            end
            fclose(fid_output);
        else
            % 
            for j = 1:ndepth
                m0 = data(j, 1);
                depth(j) = data(j, 2);
                for l = 1:6
                    y0(j, l) = data(j, 2 + l);
                end
            end

            % 

            for i = 1:m
                for j = 1:ndepth
                    mdeg(i) = data(i*ndepth + j, 1);
                    depth(j) = data(i*ndepth + j, 2);
                    for l = 1:6
                        y(i, j, l) = data(i*ndepth + j, 2 + l);
                    end
                end
                degm(i) = mdeg(i);
            end

            % 
            ndeg = 1:n;
            degn = ndeg;

            % 
            ds_output_path = fullfile(output_folder, ds_files{k});
            fid_output = fopen(ds_output_path, 'w');
            for j = 1:ndepth
                if depth(j) >= deform
                    factor = (6371.0 - deform) / (6371.0 - depth(j));
                else
                    factor = (6371.0 - depth(j)) / (6371.0 - deform);
                end
                fprintf(fid_output, '%10.2f%10.2f%10d%10d\n', depth(j), deform, m1, n1);
                fprintf(fid_output, '%d %18.10e%18.10e%18.10e%18.10e%18.10e%18.10e\n', 0, y0(j, 1:6));
                processLOVE220_33(fid_output, m1, n1, degm, degn, y, j, factor);
            end
            fclose(fid_output);
        end
    end
end



function processLOVE12(fid, m1, n1, degm, degn, y, j, factor)
    y1 = y(1:m1-1, j, 1) .* factor .^ degm(1:m1-1);
    y2 = y(1:m1-1, j, 2) .* factor .^ degm(1:m1-1) ./ degm(1:m1-1);
    y3 = y(1:m1-1, j, 3) .* factor .^ degm(1:m1-1) .* degm(1:m1-1);
    y4 = y(1:m1-1, j, 4) .* factor .^ degm(1:m1-1);
    y5 = y(1:m1-1, j, 5) .* factor .^ degm(1:m1-1) .* degm(1:m1-1);
    y6 = y(1:m1-1, j, 6) .* factor .^ degm(1:m1-1);
    yt1 = y(1:m1-1, j, 7) .* factor .^ degm(1:m1-1) .* degm(1:m1-1) .^ 2;
    yt2 = y(1:m1-1, j, 8) .* factor .^ degm(1:m1-1) .* degm(1:m1-1);

    yy1 = spline3(m1-1, degm, y1, n1-1, degn);
    yy2 = spline3(m1-1, degm, y2, n1-1, degn);
    yy3 = spline3(m1-1, degm, y3, n1-1, degn);
    yy4 = spline3(m1-1, degm, y4, n1-1, degn);
    yy5 = spline3(m1-1, degm, y5, n1-1, degn);
    yy6 = spline3(m1-1, degm, y6, n1-1, degn);
    yyt1 = spline3(m1-1, degm, yt1, n1-1, degn);
    yyt2 = spline3(m1-1, degm, yt2, n1-1, degn);

    for i = 1:n1-1
        yy1(i) = yy1(i) / factor .^ degn(i);
        yy2(i) = yy2(i) / factor .^ degn(i) .* degn(i);
        yy3(i) = yy3(i) / factor .^ degn(i) ./ degn(i);
        yy4(i) = yy4(i) / factor .^ degn(i);
        yy5(i) = yy5(i) / factor .^ degn(i) ./ degn(i);
        yy6(i) = yy6(i) / factor .^ degn(i);
        yyt1(i) = yyt1(i) / factor .^ degn(i) ./ degn(i) .^ 2;
        yyt2(i) = yyt2(i) / factor .^ degn(i) ./ degn(i);
        fprintf(fid, '%10d%18.10e%18.10e%18.10e%18.10e%18.10e%18.10e%18.10e%18.10e\n', ...
            degn(i), yy1(i), yy2(i), yy3(i), yy4(i), yy5(i), yy6(i), yyt1(i), yyt2(i));
    end
end

function processLOVE32(fid, m1, n1, degm, degn, y, j, factor)
    y1 = y(1:m1, j, 1) .* factor .^ degm(1:m1) ./ degm(1:m1);
    y2 = y(1:m1, j, 2) .* factor .^ degm(1:m1) ./ degm(1:m1) .^ 2;
    y3 = y(1:m1, j, 3) .* factor .^ degm(1:m1);
    y4 = y(1:m1, j, 4) .* factor .^ degm(1:m1) ./ degm(1:m1);
    y5 = y(1:m1, j, 5) .* factor .^ degm(1:m1);
    y6 = y(1:m1, j, 6) .* factor .^ degm(1:m1) ./ degm(1:m1);
    yt1 = y(1:m1, j, 7) .* factor .^ degm(1:m1) .* degm(1:m1);
    yt2 = y(1:m1, j, 8) .* factor .^ degm(1:m1);

    yy1 = spline3(m1, degm, y1, n1, degn);
    yy2 = spline3(m1, degm, y2, n1, degn);
    yy3 = spline3(m1, degm, y3, n1, degn);
    yy4 = spline3(m1, degm, y4, n1, degn);
    yy5 = spline3(m1, degm, y5, n1, degn);
    yy6 = spline3(m1, degm, y6, n1, degn);
    yyt1 = spline3(m1, degm, yt1, n1, degn);
    yyt2 = spline3(m1, degm, yt2, n1, degn);

    for i = 1:n1
        yy1(i) = yy1(i) / factor .^ degn(i) .* degn(i);
        yy2(i) = yy2(i) / factor .^ degn(i) .* degn(i) .^ 2;
        yy3(i) = yy3(i) / factor .^ degn(i);
        yy4(i) = yy4(i) / factor .^ degn(i) .* degn(i);
        yy5(i) = yy5(i) / factor .^ degn(i);
        yy6(i) = yy6(i) / factor .^ degn(i) .* degn(i);
        yyt1(i) = yyt1(i) / factor .^ degn(i) ./ degn(i);
        yyt2(i) = yyt2(i) / factor .^ degn(i);
        fprintf(fid, '%10d%18.10e%18.10e%18.10e%18.10e%18.10e%18.10e%18.10e%18.10e\n', ...
            degn(i), yy1(i), yy2(i), yy3(i), yy4(i), yy5(i), yy6(i), yyt1(i), yyt2(i));
    end
end

function processLOVE220_33(fid, m1, n1, degm, degn, y, j, factor)
    y1 = y(1:m1, j, 1) .* factor .^ degm(1:m1) ./ degm(1:m1) .^ 2;
    y2 = y(1:m1, j, 2) .* factor .^ degm(1:m1) ./ degm(1:m1) .^ 3;
    y3 = y(1:m1, j, 3) .* factor .^ degm(1:m1);
    y4 = y(1:m1, j, 4) .* factor .^ degm(1:m1) ./ degm(1:m1) .^ 2;
    y5 = y(1:m1, j, 5) .* factor .^ degm(1:m1);
    y6 = y(1:m1, j, 6) .* factor .^ degm(1:m1) ./ degm(1:m1) .^ 2;

    yy1 = spline3(m1, degm, y1, n1, degn);
    yy2 = spline3(m1, degm, y2, n1, degn);
    yy3 = spline3(m1, degm, y3, n1, degn);
    yy4 = spline3(m1, degm, y4, n1, degn);
    yy5 = spline3(m1, degm, y5, n1, degn);
    yy6 = spline3(m1, degm, y6, n1, degn);

    for i = 1:n1
        yy1(i) = yy1(i) / factor .^ degn(i) .* degn(i) .^ 2;
        yy2(i) = yy2(i) / factor .^ degn(i) .* degn(i) .^ 3;
        yy3(i) = yy3(i) / factor .^ degn(i);
        yy4(i) = yy4(i) / factor .^ degn(i) .* degn(i) .^ 2;
        yy5(i) = yy5(i) / factor .^ degn(i);
        yy6(i) = yy6(i) / factor .^ degn(i) .* degn(i) .^ 2;
        fprintf(fid, '%10d%18.10e%18.10e%18.10e%18.10e%18.10e%18.10e\n', ...
            degn(i), yy1(i), yy2(i), yy3(i), yy4(i), yy5(i), yy6(i));
    end
end

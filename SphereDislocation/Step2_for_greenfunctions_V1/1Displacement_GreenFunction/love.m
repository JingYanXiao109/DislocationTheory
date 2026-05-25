function nup = love(dep, deform, dir)
    % Define file paths
    inputfile = {fullfile(dir, 'love12.dat'), ...
                 fullfile(dir, 'love32.dat'), ...
                 fullfile(dir, 'love220.dat'), ...
                 fullfile(dir, 'love33.dat')};

    outputfile = {fullfile(dir, 'dslov12.dat'), ...
                  fullfile(dir, 'dslov32.dat'), ...
                  fullfile(dir, 'dslov220.dat'), ...
                  fullfile(dir, 'dslov33.dat')};

%     data0 = cell(1,4);
    data = cell(1, 4);
    R = 6371.0;
    depth_eff = max(1e-6,abs(dep));
    ncut = max(2, floor(10*R/depth_eff));

    for ii = 1:4
        data{ii} = readmatrix(inputfile{ii});
%         data0{ii} = readmatrix(inputfile{ii});
%         data{ii} = [data0{ii}(:, 1), data0{ii}(:, 3:end)];
    end

  
    degree01 = [0, data{3}(1, 3:8);  % degree01 
                1, data{2}(2, 3:8)];
        
    
     % Read and write the first two lines of degree 0 and 1 data
     for itype = 1 : 4
         fid_out = fopen(outputfile{itype}, 'w');
        if itype == 2
            degree1 = [1, data{itype}(1, 3:end)]; %  degree1 
            fprintf(fid_out, '%10d %18.10e %18.10e %18.10e %18.10e %18.10e %18.10e %18.10e %18.10e\n', ...
                degree1); 
        elseif itype == 3 || itype == 4  
            degree01 = [0, data{itype}(1, 3:8);  %  degree01 
                        1, data{itype}(2, 3:8)];
            for j = 1:size(degree01, 1)
                fprintf(fid_out, '%10d %18.10e %18.10e %18.10e %18.10e %18.10e %18.10e\n', ...
                    degree01(j, :)); 
            end
        end
         % degree > = 2
         if itype == 1
             mdegree0 = data{itype}(:, 1);
             depth = data{itype}(:, 2);
             y1 = data{itype}(:, 3);
             y2 = data{itype}(:, 4);
             y3 = data{itype}(:, 5);
             y4 = data{itype}(:, 6);
             y5 = data{itype}(:, 7);
             y6 = data{itype}(:, 8);
             yt1 = data{itype}(:, 9);
             yt2 = data{itype}(:, 10);

             Yall = [y1 y2 y3 y4 y5 y6 yt1 yt2 mdegree0 depth];
             idx_keep = 1:min([find(mdegree0 >= ncut, 1, 'first') numel(mdegree0)]);
             depth = Yall(idx_keep,10);
             mdegree0 = Yall(idx_keep,9);

             y1  = Yall(idx_keep,1);y2 = Yall(idx_keep,2);y3 = Yall(idx_keep,3);
             y4  = Yall(idx_keep,4);y5 = Yall(idx_keep,5);y6 = Yall(idx_keep,6);
             yt1 = Yall(idx_keep,7);yt2 = Yall(idx_keep,8);

             mdegree = double(mdegree0);
             fact1 = (6371.0 ./ (6371.0 - abs(dep - deform))) .^ mdegree;
                y1 = y1 .* fact1;
                y2 = y2 ./ mdegree .* fact1;
                y3 = y3 .* mdegree .* fact1;
                y4 = y4 .* fact1;
                y5 = y5 .* mdegree .* fact1;
                y6 = y6 .* fact1;
                yt1 = yt1 .* (mdegree .^ 2) .* fact1;
                yt2 = yt2 .* mdegree .* fact1;

%                 n = mdegree(end - 1);
                n = mdegree(end);
                ndegree = (2 : n)';
                degreen = double(ndegree);

                yy1 = spline(mdegree, y1, degreen);
                yy2 = spline(mdegree, y2, degreen);
                yy3 = spline(mdegree, y3, degreen);
                yy4 = spline(mdegree, y4, degreen);
                yy5 = spline(mdegree, y5, degreen);
                yy6 = spline(mdegree, y6, degreen);
                yyt1 = spline(mdegree, yt1, degreen);
                yyt2 = spline(mdegree, yt2, degreen);

                fact2 = ((6371.0 - abs(dep - deform)) ./ 6371.0) .^ ndegree;
                yy1 = yy1 .* fact2;
                yy2 = yy2 .* ndegree .* fact2;
                yy3 = yy3 ./ ndegree .* fact2;
                yy4 = yy4 .* fact2;
                yy5 = yy5 ./ ndegree .* fact2;
                yy6 = yy6 .* fact2;
                yyt1 = yyt1 ./ (ndegree .^ 2) .* fact2;
                yyt2 = yyt2 ./ ndegree .* fact2;

                output_data = [ndegree, yy1, yy2, yy3, yy4, yy5, yy6, yyt1, yyt2];

                fprintf(fid_out, '%10d% 18.10e%18.10e%18.10e%18.10e%18.10e%18.10e%18.10e%18.10e\n', ...
                    output_data');

         elseif itype == 2
             mdegree0 = data{itype}(2:end, 1);
             depth = data{itype}(2:end, 2);
             y1 = data{itype}(2:end, 3);
             y2 = data{itype}(2:end, 4);
             y3 = data{itype}(2:end, 5);
             y4 = data{itype}(2:end, 6);
             y5 = data{itype}(2:end, 7);
             y6 = data{itype}(2:end, 8);
             yt1 = data{itype}(2:end, 9);
             yt2 = data{itype}(2:end, 10);

             Yall = [y1 y2 y3 y4 y5 y6 yt1 yt2 mdegree0 depth];
             idx_keep = 1:min([find(mdegree0 >= ncut, 1, 'first') numel(mdegree0)]);
             depth = Yall(idx_keep,10);
             mdegree0 = Yall(idx_keep,9);
             
             y1  = Yall(idx_keep,1);y2 = Yall(idx_keep,2);y3 = Yall(idx_keep,3);
             y4  = Yall(idx_keep,4);y5 = Yall(idx_keep,5);y6 = Yall(idx_keep,6);
             yt1 = Yall(idx_keep,7);yt2 = Yall(idx_keep,8);             

             mdegree = double(mdegree0);
             fact1 = (6371.0 ./ (6371.0 - abs(dep - deform))) .^ mdegree;
             y1 = y1 ./ mdegree .* fact1;
                y2 = y2 ./ (mdegree .^ 2) .* fact1;
                y3 = y3 .* fact1;
                y4 = y4 ./ mdegree .* fact1;
                y5 = y5 .* fact1;
                y6 = y6 ./ mdegree .* fact1;
                yt1 = yt1 .* mdegree .* fact1;
                yt2 = yt2 .* fact1;

                n = mdegree(end);
                ndegree = (2 : n)';
                degreen = double(ndegree);

                yy1 = spline(mdegree, y1, degreen);
                yy2 = spline(mdegree, y2, degreen);
                yy3 = spline(mdegree, y3, degreen);
                yy4 = spline(mdegree, y4, degreen);
                yy5 = spline(mdegree, y5, degreen);
                yy6 = spline(mdegree, y6, degreen);
                yyt1 = spline(mdegree, yt1, degreen);
                yyt2 = spline(mdegree, yt2, degreen);

                fact2 = ((6371.0 - abs(dep - deform)) ./ 6371.0) .^ ndegree;

                yy1 = yy1 .* ndegree .* fact2;
                yy2 = yy2 .* (ndegree .^ 2) .* fact2;
                yy3 = yy3 .* fact2;
                yy4 = yy4 .* ndegree .* fact2;
                yy5 = yy5 .* fact2;
                yy6 = yy6 .* ndegree .* fact2;
                yyt1 = yyt1 ./ ndegree .* fact2;
                yyt2 = yyt2 .* fact2;

                output_data = [ndegree, yy1, yy2, yy3, yy4, yy5, yy6, yyt1, yyt2];

              fprintf(fid_out, '%10d%18.10e%18.10e%18.10e%18.10e%18.10e%18.10e%18.10e%18.10e\n', ...
                output_data');

         elseif itype == 3 ||itype == 4
             mdegree0 = data{itype}(3:end, 1);
             depth = data{itype}(3:end, 2);
             y1 = data{itype}(3:end, 3);
             y2 = data{itype}(3:end, 4);
             y3 = data{itype}(3:end, 5);
             y4 = data{itype}(3:end, 6);
             y5 = data{itype}(3:end, 7);
             y6 = data{itype}(3:end, 8);

             Yall = [y1 y2 y3 y4 y5 y6 mdegree0 depth];
             idx_keep = 1:min([find(mdegree0 >= ncut, 1, 'first') numel(mdegree0)]);
             depth = Yall(idx_keep,8);
             mdegree0 = Yall(idx_keep,7);

             y1  = Yall(idx_keep,1);y2 = Yall(idx_keep,2);y3 = Yall(idx_keep,3);
             y4  = Yall(idx_keep,4);y5 = Yall(idx_keep,5);y6 = Yall(idx_keep,6);

             mdegree = double(mdegree0);

            fact1 = (6371.0 ./ (6371.0 - abs(dep - deform))) .^ mdegree;
            y1 = y1 ./ (mdegree .^ 2) .* fact1;
            y2 = y2 ./ (mdegree .^ 3) .* fact1;
            y3 = y3 ./ mdegree .* fact1;
            y4 = y4 ./ (mdegree .^ 2) .* fact1;
            y5 = y5 ./ mdegree .* fact1;
            y6 = y6 ./ (mdegree .^ 2) .* fact1;

             n = mdegree(end);
            ndegree = (2 : n)';
            degreen = double(ndegree);

            yy1 = spline(mdegree, y1, degreen);
            yy2 = spline(mdegree, y2, degreen);
            yy3 = spline(mdegree, y3, degreen);
            yy4 = spline(mdegree, y4, degreen);
            yy5 = spline(mdegree, y5, degreen);
            yy6 = spline(mdegree, y6, degreen);

            fact2 = ((6371.0 - abs(dep - deform)) ./ 6371.0) .^ ndegree;

            yy1 = yy1 .* (ndegree .^ 2) .* fact2;
            yy2 = yy2 .* (ndegree .^ 3) .* fact2;
            yy3 = yy3 .* ndegree .* fact2;
            yy4 = yy4 .* (ndegree .^ 2) .* fact2;
            yy5 = yy5 .* ndegree .* fact2;
            yy6 = yy6 .* (ndegree .^ 2) .* fact2;

            output_data = [ndegree, yy1, yy2, yy3, yy4, yy5, yy6];
             fprintf(fid_out, '%10d%18.10e%18.10e%18.10e%18.10e%18.10e%18.10e\n', ...
                 output_data');
         end
         fclose(fid_out);
         nup = ndegree(end);
     end

    



       
    clear;
    format long e

    deform = 0.0;% 0.0 representive surface deformation
    sm = 266.0; %surface mu 
    sl = 342.0;%surface lamda342-Tang2023
    g = 981.56;%surface g

    nd = 40000;%nup
    
    Model = 1;%layer=1,nolayer=0;
    
    % need set routine 
    filenames = sprintf('Tang2023_Strain_GF_%d', Model);
    dir_original = fullfile('.','in_out_put',filenames);  

    ndepth = 20;

    folderNames = {
        '0.1km', '1.0km', '2.0km', '4.0km', '5.0km',...
        '6.0km', '7.0km', '8.0km', '9.0km','10.0km',  ...
        '14.0km', '20.0km',  '32.0km',   '50.0km',  '70.0km', ...
        '100.0km', '150.0km', '200.0km', '300.0km', '420.0km' };

    dep_original = [0.1, 1.0, 2.0, 4.0, 5.0 ...
                    6.0, 7.0, 8.0, 9.0, 10.0, ...
                    14.0, 20.0,  32.0,  50.0,  70.0, ...
                    100.0, 150.0, 200.0, 300.0, 420.0];
        
    % 遍历深度并处理
    for j = 1:ndepth
        % 设置文件夹路径
        dir = fullfile(dir_original, folderNames{j}); % 拼接完整路径
        if ~exist(dir, 'dir') % 检查文件夹是否存在，不存在则创建
            mkdir(dir);
        end
        
        % 当前深度
        dep = dep_original(j);
        
        % 输出深度信息
        fprintf('Processing depth: %s, folder: %s\n', folderNames{j}, dir);
        
        % 调用 love 和 green 函数
        ncut = love(dep, deform, dir); % 
        fprintf('%6d\n', ncut); % 
        green(deform, ncut, sl, sm, dir); % 
    end


                



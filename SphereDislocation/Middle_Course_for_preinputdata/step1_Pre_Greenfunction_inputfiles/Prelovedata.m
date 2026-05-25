clear;close all; clc;
format long e
% 定义文件名
filenames = {'love12.dat', 'love32.dat', 'love220.dat', 'love33.dat'};

% 定义深度和文件夹名称
ndepth = 20;
folderNames = {
    '0.1km', '1.0km', '2.0km', '4.0km', ...
    '5.0km', '6.0km', '7.0km', '8.0km', ...
    '9.0km', '10.0km', '14.0km', '20.0km', ...
    '32.0km', '50.0km', '70.0km', '100.0km', ...
    '150.0km', '200.0km', '300.0km', '420.0km'
};
Model = 0;

folderName = sprintf('40000_Model%d_Tang2023', Model);   
inputFolder = fullfile('.', 'input', 'EarthModelTang2023', folderName);
outputFolder = fullfile('.', 'output', sprintf('Tang2023_Strain_GF_%d', Model));


% 确保输出路径存在
if ~exist(outputFolder, 'dir')
    mkdir(outputFolder);
end

% 遍历深度文件夹
for j = 1:ndepth
    % 创建文件夹路径
    folderName = fullfile(outputFolder, folderNames{j});
    if ~exist(folderName, 'dir')
        mkdir(folderName); % 创建子文件夹
    end
    
    % 遍历文件
    for ii = 1:length(filenames)
        % 读取数据文件
        inputFilePath = fullfile(inputFolder, filenames{ii});
        data = readmatrix(inputFilePath);
        
        % 获取每隔20行的数据
        numRows = size(data, 1); % 获取总行数
        rowsToSave = j:20:numRows; % 每隔20行的索引
        dataToSave = data(rowsToSave, :);
        
        % 保存到对应子文件夹
        outputFilePath = fullfile(folderName, filenames{ii});
        fileID = fopen(outputFilePath, 'w'); % 打开文件写入
        for row = 1:size(dataToSave, 1)
            fprintf(fileID, '%d %.1f %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e\n', dataToSave(row, :));
        end
        fclose(fileID); % 关闭文件
    end
end

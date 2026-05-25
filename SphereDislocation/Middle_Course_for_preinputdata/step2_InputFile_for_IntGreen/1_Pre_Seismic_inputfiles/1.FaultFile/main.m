% read USGS data
% LAT LON X==EW Y==NS Z SLIP RAKE TRUP RISE SF_MOMENT
% X,Y,Z coordinates in km; SLIP in cm
% if applicable: RAKE in deg, 
clear;
format long e

% #Lat. Lon. depth slip rake strike dip t_rup t_ris t_fal mo

% 文件路径
filePath = 'input\Para_QingSen7.6.txt';
outputDir = 'output';
if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end
% 指定需要识别的字段
fieldIdentifier = [
    "#Lat. Lon. depth slip rake strike dip t_rup t_ris t_fal mo", ...
    "#Another_Field_Header" % 如果还有其他字段表头，可以在这里添加
];

% 1 Lat
% 2 Lon. 
% 3 depth 
% 4 slip 
% 5 rake  
% 6 strike 
% 7 dip 


allData = read_file_with_multiple_headers(filePath, fieldIdentifier);
allData = allData.Field_Lat_Lon_DepthSlipRakeStrikeDipT_rupT_risT_falMo;


n = 15*15; % nx*ny


% lon.(0.~360.) lat.(-90.~90.) slip(m)    rake(0.~360.) depth(km)   ...
% strike(0.~360.0)  dip(0.0~90.0)   Lenth(km)       Wedth(km)
lon    = allData(:, 2); 
lat    = allData(:, 1);
slip   = allData(:, 4).*0.01;
rake   = allData(:, 5);
depth  = allData(:, 3);
strike = allData(:, 6);
dip    = allData(:, 7);%
L = ones(n,1).* 6; % DX=40KM
W = ones(n,1).* 6; % DY=40KM

fault_matrix = [lat, lon, slip, rake, depth, strike, dip, L, W];

fault_matrix_sorted = sortrows(fault_matrix, 5);
first_line = "lat.(-90.~90.) lon.(0.~360.) slip(m) rake(0.~360.) depth(km) strike(0.~360.0)  dip(0.0~90.0) Lenth(km) Wedth(km)";


% 文件名
outputFile = fullfile(outputDir, 'Fault-QingSen7.6.dat');


% 打开文件以写入模式
fileID = fopen(outputFile, 'w');

% 写入第一行说明文字
fprintf(fileID, '%s\n', first_line);

% 写入矩阵数据，使用格式化输出对齐列
formatSpec = '%10.6f %10.6f %10.6f %10.6f %10.6f %10.6f %10.6f %10.6f %10.6f \n';
for i = 1:size(fault_matrix, 1)
    fprintf(fileID, formatSpec, fault_matrix_sorted(i, :));
end

% 关闭文件
fclose(fileID);

% 提取 lon 和 lat 列
lon = fault_matrix(:, 1); % lon 是 fault_matrix 的第一列
lat = fault_matrix(:, 2); % lat 是 fault_matrix 的第二列

% 计算范围和平均值
lon_min = min(lon);
lon_max = max(lon);
lon_mean = mean(lon);

lat_min = min(lat);
lat_max = max(lat);
lat_mean = mean(lat);

% 显示结果
disp('Longitude (lon) 的范围和平均值:');
disp(['最小值: ', num2str(lon_min)]);
disp(['最大值: ', num2str(lon_max)]);
disp(['平均值: ', num2str(lon_mean)]);

disp('Latitude (lat) 的范围和平均值:');
disp(['最小值: ', num2str(lat_min)]);
disp(['最大值: ', num2str(lat_max)]);
disp(['平均值: ', num2str(lat_mean)]);





 
% % 读取数据
% fault = readmatrix('fault.txt');
% 
% % 设置经度、纬度和步长
% lon_Ran = [75.0, 115.0];
% lat_Ran = [18.0, 18.0];
% lon_step = 0.01;
% lat_step = 0.1;
% lon = 75.0:0.01:115.0;  % 经度从 75 到 115，步长为 0.01
% lat = 18.0;  % 纬度为常数 18.0
% depth = zeros(length(lon), 1);  % 创建深度矩阵，暂时初始化为 0
% 
% % 提取断层数据
% lon_fault = fault(:, 1);
% lat_fault = fault(:, 2);
% depth_fault = -fault(:, 5);  % 假设深度数据在第 5 列
% 
% % 绘制断层的三维散点图
% figure;
% scatter3(lon_fault, lat_fault, depth_fault, 'filled');
% hold on;
% 
% % 绘制一个经度范围为 75 到 115，纬度为 18，深度为 0 的三维散点图
% scatter3(lon, lat*ones(size(lon)), depth, 'filled');
% 
% % 设置坐标轴标签和图标题
% xlabel('Longitude');
% ylabel('Latitude');
% zlabel('Depth');
% title('3D Scatter Plot of Fault Data');
% 
% grid on;  % 打开网格
% 
% Read the data
% 读取数据
fault = readmatrix('fault.txt');

% 提取断层数据 (蓝色点)
lon_fault = fault(:, 1);
lat_fault = fault(:, 2);
depth_fault = -fault(:, 5);  % 假设深度数据在第5列

% 确定断层数据的经纬度范围
lon_min = min(lon_fault);
lon_max = max(lon_fault);
lat_min = min(lat_fault);
lat_max = max(lat_fault);

% 设置稀疏的经度和纬度数组
lon_step = 0.5;  % 经度步长（稀疏控制：增大此值可减少点数）
lat_step = 0.5;  % 纬度步长
lon = 89:lon_step:101;  % 稀疏经度范围
lat = 0:lat_step:18;  % 稀疏纬度范围


% 创建稀疏的观测点网格（深度为0的红色点）
[lon_grid, lat_grid] = meshgrid(lon, lat);
depth = zeros(size(lon_grid));  % 观测点深度为0

% 绘制断层数据（蓝色点）
figure;
scatter3(lon_fault, lat_fault, depth_fault, 'filled');
hold on;

% 绘制稀疏的观测点数据（红色点，深度=0）
scatter3(lon_grid(:), lat_grid(:), depth(:), 'filled', 'r');

% 设置坐标轴标签和标题
xlabel('Longitude');
ylabel('Latitude');
zlabel('Depth');
title('3D Scatter Plot of Fault Data with Sparse Observation Points');

grid on;  % 打开网格

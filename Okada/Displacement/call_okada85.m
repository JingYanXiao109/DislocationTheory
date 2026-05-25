% === 生成观测点网格 ===
[E,N] = meshgrid(linspace(-125,125,100));

% === 使用 Okada85 计算位移 ===
% 12型参数: depth, strike, dip, L, W, rake, slip, tensile
[uE,uN,uZ] = okada85(E, N, 32, 90, 90, 20, 15, 180, 1, 0);

% % 32型参数: depth, strike, dip, L, W, rake, slip, tensile
% [uE,uN,uZ] = okada85(E, N, 32, 90, 90, 20, 15, -90, 1, 0);

% %220型
% [uE,uN,uZ] = okada85(E, N, 32, 90, 90, 20, 15, -90, 0, 1);
% 
% %33
% [uE,uN,uZ] = okada85(E, N, 32, 0, 0, 20, 15, 0, 0, 1);


% % === 计算水平位移大小 (km) 和方位角 (°) ===
% uu = sqrt(uE.^2 + uN.^2); % 水平位移大小
% AA = atan2d(uN, uE);      % 计算方位角 (°)
% AA(AA < 0) = 360 + AA(AA < 0); % 确保角度在 0-360° 之间

% === 观测点转换为经纬度 ===
% 假设局部坐标原点在 (0°, 90°E)
lat0 = 0; lon0 = 90; % 设定局部坐标原点 (赤道, 90°E)
R_earth = 6371; % 地球半径 (km)
dlat = (N / R_earth) * (180/pi); % 由 km 转换为纬度
dlon = (E / (R_earth * cosd(lat0))) * (180/pi); % 由 km 转换为经度
lat = lat0 + dlat;
lon = lon0 + dlon;

% === 以科学计数法 (e格式) 保存结果到 Fortran 兼容文件 ===
fileID = fopen('okada_results_scientific.dat', 'w');
fprintf(fileID, '%10.4f %10.4f %10.4f %13.6e %13.6e\n', [lon(:), lat(:), uE(:), uN(:), uZ(:)]');
fclose(fileID);


% === 读取 Okada85 计算结果 ===
okada_data = readmatrix("okada_results_scientific.dat");
x1 = okada_data(:,1);  % 经度
y1 = okada_data(:,2);  % 纬度
ux1 = okada_data(:,2);
uy1 = okada_data(:,4); 
uz1 = okada_data(:,5); % 垂直位移



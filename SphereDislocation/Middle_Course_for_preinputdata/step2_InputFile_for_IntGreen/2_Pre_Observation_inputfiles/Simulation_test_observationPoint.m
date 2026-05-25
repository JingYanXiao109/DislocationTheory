clc; clear;

%% ===================== 1. 源中心 =====================
lon0 = 90.0;
lat0 = 0.0;
R = 6371.0;   % km

%% ===================== 2. 当前深度设置 =====================
depth_km = 100;

% 原始 32 km 设置
depth_ref = 32;
half_ref  = 125;

% 按深度比例放大范围
halfWidth = half_ref * depth_km / depth_ref;
halfWidth = round(halfWidth / 50) * 50;   % 取整到 50 km，100 km 时为 400 km

% 保持原来的网格间距
dx_ref = 2 * half_ref / (100 - 1);        % 约 2.525 km
npts = round(2 * halfWidth / dx_ref) + 1;

%% ===================== 3. 生成 Okada 平面网格 =====================
[E,N] = meshgrid(linspace(-halfWidth, halfWidth, npts));

%% ===================== 4. E/N 转换为经纬度 =====================
Lon = lon0 + E ./ (R * cosd(lat0)) * 180/pi;
Lat = lat0 + N ./ R * 180/pi;

%% ===================== 5. 保存 Okada 观测点 =====================
Obs_okada = [E(:), N(:)];

fid = fopen(sprintf('observation_okada_EN_%dkm.dat', depth_km), 'w');
assert(fid > 0, 'Cannot open Okada observation file.');
fprintf(fid, '%.6f %.6f\n', Obs_okada.');
fclose(fid);

%% ===================== 6. 保存 Sphere 观测点：第一列 lat，第二列 lon =====================
Obs_sphere = [Lat(:), Lon(:)];

fid = fopen(sprintf('observation_sphere_latlon_%dkm.dat', depth_km), 'w');
assert(fid > 0, 'Cannot open sphere observation file.');
fprintf(fid, '%.6f %.6f\n', Obs_sphere.');
fclose(fid);

%% ===================== 7. 输出检查信息 =====================
fprintf('Depth = %d km\n', depth_km);
fprintf('E/N range = %.1f to %.1f km\n', -halfWidth, halfWidth);
fprintf('Grid size = %d x %d\n', npts, npts);
fprintf('Grid spacing = %.3f km\n', 2*halfWidth/(npts-1));
fprintf('Lon range = %.4f to %.4f\n', min(Lon(:)), max(Lon(:)));
fprintf('Lat range = %.4f to %.4f\n', min(Lat(:)), max(Lat(:)));
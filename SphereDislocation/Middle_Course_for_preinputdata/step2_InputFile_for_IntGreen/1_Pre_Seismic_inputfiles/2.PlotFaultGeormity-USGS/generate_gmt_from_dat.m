function generate_gmt_from_dat(input_dat_file, output_prefix, output_dir)
%
% input:
%   input_dat_file :  .dat path
%   output_prefix  :  USGS/Hayes
%   output_dir     :  output path
%
% output:
%   1) <prefix>_fault_patches.txt     : slip value
%   2) <prefix>_fault_boundaries.txt  : mesh
%   3) <prefix>_bbox_corners.txt      : range
%
%   generate_gmt_from_dat('input/USGSfault.dat', 'USGS')
%   generate_gmt_from_dat('input/Hayesfault.dat', 'Hayes', 'output')
% 用于累积所有 patch 角点的 lon/lat（用于计算整体网格范围 bbox）
all_lon = [];
all_lat = [];

    
    if nargin < 3
        output_dir = 'output';
    end
    
    if ~exist(output_dir, 'dir')
        mkdir(output_dir);
        fprintf('mkdir: %s\n', output_dir);
    end
    
    fid = fopen(input_dat_file, 'r');
    if fid == -1
        error('cant open file: %s', input_dat_file);
    end
    
    header = fgetl(fid); %#ok<NASGU>
    
    data = [];
    
    while ~feof(fid)
        line = fgetl(fid);                  % 读一行文本
        if isempty(line) || ~ischar(line)   % 空行或非字符行直接跳过
            continue;
        end
    
        vals = sscanf(line, '%f');          % 从该行解析所有浮点数
        if length(vals) >= 9                % 至少需要 9 个字段
            data = [data; vals(1:9)'];      %#ok<AGROW>  % 只取前 9 列，追加到 data
        end
    end
    
    fclose(fid);
    
    fprintf('读取了 %d 个断层单元\n', size(data, 1));
    
    % 
    if isempty(data)
        error('未读取到有效数据行，请检查文件格式或标题行处理逻辑。');
    end
    
    lat     = data(:, 1);  % 经度 (deg)
    lon     = data(:, 2);  % 纬度 (deg)
    slip    = data(:, 3);  % 滑动量 (m)
    rake    = data(:, 4);  % 滑动角 (deg)  % 当前未用于几何，但保留
    depth   = data(:, 5);  % 深度 (km)
    strike  = data(:, 6);  % 走向 (deg, 从北顺时针)
    dip     = data(:, 7);  % 倾角 (deg)
    flength = data(:, 8);  % 长度 (km)  % 避免与 length() 函数冲突
    fwidth  = data(:, 9);  % 宽度 (km)  % 避免与 width() 函数冲突
    
    fprintf('滑动量范围: %.2f - %.2f m\n', min(slip), max(slip));
    
    % 断层单元数量
    n_patches = size(data, 1);
    
    % ----------------------------
    % 3) 打开输出文件（patch/boundary/bbox）
    % ----------------------------
    
    patch_file = fullfile(output_dir, sprintf('%s_fault_patches.txt', output_prefix));
    
    boundary_file = fullfile(output_dir, sprintf('%s_fault_boundaries.txt', output_prefix));
    
    
    % 
    gmt_patch_fid = fopen(patch_file, 'w');
    gmt_boundary_fid = fopen(boundary_file, 'w');
    
    %
    if gmt_patch_fid == -1
        error('无法创建文件: %s', patch_file);
    end
    if gmt_boundary_fid == -1
        error('无法创建文件: %s', boundary_file);
    end

    for i = 1:n_patches
        corners = compute_fault_corners(lon(i), lat(i), depth(i), ...
                                        strike(i), dip(i), flength(i), fwidth(i));
    
        fprintf(gmt_patch_fid, '> -Z%.6f\n', slip(i));
    
        for k = 1:4
            fprintf(gmt_patch_fid, '%.6f %.6f\n', corners(k,1), corners(k,2));
        end
    
        fprintf(gmt_boundary_fid, '>\n');
    
        for k = 1:4
            fprintf(gmt_boundary_fid, '%.6f %.6f\n', corners(k,1), corners(k,2));
        end
    
        fprintf(gmt_boundary_fid, '%.6f %.6f\n', corners(1,1), corners(1,2));
        all_lon = [all_lon; corners(:,1)];
        all_lat = [all_lat; corners(:,2)];
    end
    
    fclose(gmt_patch_fid);
    fclose(gmt_boundary_fid);

end


function corners = compute_fault_corners(lon, lat, depth, strike, dip, len_km, wid_km)
%
% input:
%   lat, lon : 断层中心点纬度/经度 (deg)
%   depth    : 中心点深度 (km)  % 此处用于输出深度角点，不影响经纬偏移计算
%   strike   : 走向 (deg, 从北顺时针)
%   dip      : 倾角 (deg)
%   len_km   : 沿走向长度 (km)
%   wid_km   : 沿倾向宽度 (km)
%
% output:
%   corners : 4x3 矩阵 [lon, lat, depth]
%             顺序: 左上(浅), 右上(浅), 右下(深), 左下(深)


R = 6371.0;                  % 地球平均半径 (km)
strike_rad = deg2rad(strike);% 走向转弧度
dip_rad    = deg2rad(dip);   % 倾角转弧度
lat_rad    = deg2rad(lat);   % 纬度转弧度（用于经度缩放 cos(lat)）

% ----------------------------
% 2) 走向方向单位向量（东、北分量）
% ----------------------------
% 走向从北顺时针：
%   东向分量 = sin(strike)
%   北向分量 = cos(strike)
strike_east  = sin(strike_rad);
strike_north = cos(strike_rad);

% ----------------------------
% 3) 倾向方向（走向+90°）在水平面的分量
% ----------------------------
% 倾向方位角 = strike + 90°
dip_dir = strike_rad + pi/2;

% 倾向方向在水平面上的投影长度 = cos(dip)
% 分解到东/北：
dip_east  = sin(dip_dir) * cos(dip_rad);   % 倾向的水平东分量
dip_north = cos(dip_dir) * cos(dip_rad);   % 倾向的水平北分量

% 倾向方向的竖直向下分量（用于角点深度输出）
dip_down = sin(dip_rad);

% ----------------------------
% 4) 四角点在“走向-倾向”坐标中的偏移组合
% ----------------------------
% 以中心点为原点：
%   左上(浅): (-len/2, -wid/2)
%   右上(浅): (+len/2, -wid/2)
%   右下(深): (+len/2, +wid/2)
%   左下(深): (-len/2, +wid/2)
corner_offsets = [
    -len_km/2, -wid_km/2;
    +len_km/2, -wid_km/2;
    +len_km/2, +wid_km/2;
    -len_km/2, +wid_km/2
];

corners = zeros(4, 3);

% ----------------------------
% 5) 对每个角点：计算 ENU(东、北、下)偏移 -> 经纬度偏移 -> 坐标
% ----------------------------

for k = 1:4
    along_strike = corner_offsets(k, 1);  % 沿走向偏移(km)
    along_dip    = corner_offsets(k, 2);  % 沿倾向偏移(km)

    % 计算东向位移 de (km)：走向贡献 + 倾向贡献
    de = along_strike * strike_east + along_dip * dip_east;

    % 计算北向位移 dn (km)
    dn = along_strike * strike_north + along_dip * dip_north;

    % 计算下向位移 dd (km)，用于更新角点深度
    dd = along_dip * dip_down;

    % 将北向位移转为纬度增量（小角度近似）
    dlat = (dn / R) * (180 / pi);

    % 将东向位移转为经度增量（考虑纬度上的经线收敛 cos(lat)）
    dlon = (de / (R * cos(lat_rad))) * (180 / pi);

    % 角点经纬深
    corners(k, 1) = lon + dlon;    % 经度（lon）
    corners(k, 2) = lat + dlat;    % 纬度（lat）
    corners(k, 3) = depth + dd;    % 深度（km）
end

end

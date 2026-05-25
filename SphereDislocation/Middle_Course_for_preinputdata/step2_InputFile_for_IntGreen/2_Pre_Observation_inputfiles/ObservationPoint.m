clc; clear; close all;

lonmin = 141.7207;  lonmax = 142.7468;
latmin = 40.6535;   latmax = 41.4580;

dlon = lonmax - lonmin;
dlat = latmax - latmin;

% 5x span -> extend 2*span each side
lon_min_ext = lonmin - 2*dlon;
lon_max_ext = lonmax + 2*dlon;
lat_min_ext = latmin - 2*dlat;
lat_max_ext = latmax + 2*dlat;

% --- Make final bounds integer degrees (outward) ---
lon_start = floor(lon_min_ext);   % integer
lon_end   = ceil (lon_max_ext);   % integer
lat_start = floor(lat_min_ext);   % integer
lat_end   = ceil (lat_max_ext);   % integer

% --- Sampling 0.1° ---
Lon = lon_start:0.1:lon_end;
Lat = lat_start:0.1:lat_end;

[Lo, La] = meshgrid(Lon, Lat);

% Save: first column lat, second column lon
fid = fopen('observation.dat','w');
assert(fid>0, 'Cannot open observation.dat for writing.');
fprintf(fid, '%.4f %.4f\n', [La(:), Lo(:)].');  % each line: lat lon
fclose(fid);


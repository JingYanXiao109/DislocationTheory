clc;clear;
format long e
%
F = readmatrix('Fault-311-USGS.dat');
O = readmatrix('observation point_R0.1.dat');

%%
fault_lat   = F(:,1);
fault_lon   = F(:,2);
fault_slip  = F(:,3)*0.001;     % slip m
fault_rake  = F(:,4);     % rake angle (deg)
fault_depth = F(:,5);     % depth (km or m, below)
fault_strk  = F(:,6);     % strike (deg, clockwise from North)
fault_dip   = F(:,7);     % dip (deg)
fault_L     = F(:,8);     % Length (km)
fault_W     = F(:,9);     % Width  (km)

obs_lat = O(:,1);
obs_lon = O(:,2);

%% caculate en
R=6371;
tensile = 0;
%give lat0 lon0 from mean fault and obs
lat0 = mean([fault_lat; obs_lat]);
lon0 = mean([fault_lon;fault_lon]);
%get en
[Eo,No] = ll2en(obs_lat,obs_lon,lat0,lon0,6371);   % obs
[Ef,Nf] = ll2en(fault_lat,fault_lon,lat0,lon0,6371);   % fault patch refs

uE = zeros(size(Eo)); uN=uE; uZ=uE;
Ezz=uE;Enn=uE;Eee=uE;Ene=uE; Ezn=uE; Eze=uE;
Wne=uE; Wzn=uE; Wze=uE;
for i = 1:numel(Ef)
    [duE,duN,duZ,...
        dEzz, dEnn, dEee, dEne, dEzn, dEze, ...
        dWne, dWzn, dWze] = okada85(Eo-Ef(i),No-Nf(i),...
                    fault_depth(i),fault_strk(i),fault_dip(i),fault_L (i),fault_W(i),...
                    fault_rake(i),fault_slip(i),tensile);

    uE = uE + duE; uN = uN + duN; uZ = uZ + duZ;
    Ezz = Ezz + dEzz;
    Enn = Enn + dEnn;
    Eee = Eee + dEee;
    Ene = Ene + dEne;
    Ezn = Ezn + dEzn;
    Eze = Eze + dEze;
    Wne = Wne + dWne;
    Wzn = Wzn + dWzn; 
    Wze = Wze + dWze;
end

D = [obs_lon, obs_lat, uE, uN, uZ];
fid = fopen('Okada311_Diaplacement_ENU.txt','w');
fprintf(fid,'%.6f %.6f %.6e %.6e %.6e\n', D.');
fclose(fid);
SR = [obs_lon, obs_lat,Ezz, Enn, Eee, Ene, Wne, Wzn, Wze];
fid = fopen('Okada311_Strain_Rotation_ENU.txt','w');
fprintf(fid,'%.6f %.6f %.6e %.6e %.6e %.6e %.6e %.6e %.6e\n', SR.');
fclose(fid);

%% caculate ll2enu
function [E,N] = ll2en(lat,lon,lat0,lon0,R)
    lat=deg2rad(lat); lon=deg2rad(lon);
    lat0=deg2rad(lat0); lon0=deg2rad(lon0);
    N = R*(lat-lat0);
    E = R*cos(lat0).*(lon-lon0);
end
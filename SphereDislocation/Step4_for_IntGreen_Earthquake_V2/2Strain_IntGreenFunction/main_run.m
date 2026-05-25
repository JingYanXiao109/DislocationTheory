clear;clc;
% read me:
% faultname mean sourcetype give which type source fault file
% Model=0 mean nolayer;model=1 mean layer
% sourceType=00 is shear source;sourceType=11 is tensile

faultnames   = 'Tohoku';
sourceTypes  = 00;
Earthname ='Tang2023';
%Earthname = '1066B';
faultsource = 'ARIA';

Model = [0,1];

for j = 1:2
	run_Tang2023_strain_rotation(faultnames, Model(j), sourceTypes, Earthname,faultsource);
end


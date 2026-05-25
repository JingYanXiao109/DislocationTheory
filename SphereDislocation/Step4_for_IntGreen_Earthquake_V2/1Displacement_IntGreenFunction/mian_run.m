clear;clc;
% read me:
% faultname mean sourcetype give which type source fault file
% Model=0 mean nolayer;model=1 mean layer
% sourceType=00 is shear source;sourceType=11 is tensile

faultnames   = 'Tohoku';
sourceTypes  = 00;
Model = 1;
Earthname ='Tang2023';
%Earthname = '1066B';
faultsource = 'ARIA';

run_Tang2023_displacement(faultnames, Model, sourceTypes, Earthname,faultsource);
clear;clc;
% read me:
% faultname mean fault file
% Model=0 mean nolayer;model=1 mean layer
% sourceType=00 is shear source;sourceType=11 is tensile

faultnames   = 'Sample';
sourceTypes  = 00;
Model = 1;

run_Tang2023_gravity_geoid(faultnames, Model, sourceTypes);
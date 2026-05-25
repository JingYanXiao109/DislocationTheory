% Step1_for_lovenumberssolution/
% │── input/
% │   ├── input.dat
% │   ├── model.dat
% │── course/
% │   ├── model1_incore.dat
% │   ├── model2_outcore.dat
% │   ├── model3_mantle.dat
% │── output/
% │   ├──  love*.dat 
% │── main_script.m  

%EarthModel--Modify main.m  & model.m & input.dat & model.dat

clear;clc;close all;

format long e

% 
base_folder = pwd;
input_folder = fullfile(base_folder, 'input');
course_folder = fullfile(base_folder, 'course_1066B_1');
output_folder = fullfile(base_folder, 'output');

% 
if ~exist(input_folder, 'dir'), mkdir(input_folder); end
if ~exist(course_folder, 'dir'), mkdir(course_folder); end
if ~exist(output_folder, 'dir'), mkdir(output_folder); end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
ihomo = 1; %0-homo sphere;1-layer sphere

% %%%%%%%%%%%%%%prem%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%     GG.rhoc   = 13.08848; % core rho
%     GG.lamdac = 13080.0e9;% core lamda
%     GG.gravis = 981.56;
%     GG.radis  = 6371.0e5;
%     GG.gnewtn = 6.67e-8;
%     GG.freq   = 0.0;
%     GG.lamdas = 342.0e9; % surface lame
%     GG.mus    = 266.0e9; % surface lame
%%%%%%%%%%%%%1066B%%%%%%%%%%%%%%%%%%%%%%%%%
    GG.rhoc   = 13.077; % core rho
    GG.lamdac = 13345.0e9; % core lamda
    GG.gravis = 981.56;
    GG.radis  = 6371.0e5;
    GG.gnewtn = 6.67e-8;
    GG.freq   = 0.0;
    GG.lamdas = 429.0e9; % surface lame
    GG.mus    = 323.0e9; % surface lame
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    GG.consta = GG.gravis^2/(4.0*pi*GG.lamdac*GG.gnewtn);
    GG.constb = 4.0*pi*GG.gnewtn*GG.rhoc*GG.radis/GG.gravis;
    GG.constc = GG.rhoc*GG.gravis*GG.radis/GG.lamdac;
    
input_file = fullfile(input_folder, 'input.dat');
fid = fopen(input_file, 'r');

if fid == -1
    error('file cannot be opened');
end
    
    % ndepth
    fgetl(fid); 
    line = fgetl(fid);
    ndepth0 = line;
    ndepth = str2double(ndepth0);
    fprintf('number of source depth= %8d\n', ndepth);
    
    % depth 
    fgetl(fid);
    depth = zeros(ndepth, 1);
    for i = 1:ndepth
        line = fgetl(fid);
        depth(i) = str2double(line);
    end
    
    fprintf('%8.2f\n', depth);
    
    % deform
    fgetl(fid);
    line = fgetl(fid);
    deform0 = line;
    deform = str2double(deform0);
    fprintf('depth of deformation = %8.2f\n', deform);
    
    %  nup
    fgetl(fid);
    line = fgetl(fid);
    nup0 = line;
    nup = str2double(nup0);
    fprintf('maximun degree of dln = %8d\n', nup);
    
    % fmodel
    fgetl(fid);
    line = fgetl(fid);
    fmodel = line;
    
%  lovess, lovevd, lovevt, loveht 
fgetl(fid);
lovess = fullfile(output_folder, fgetl(fid));
lovevd = fullfile(output_folder, fgetl(fid));
lovevt = fullfile(output_folder, fgetl(fid));
loveht = fullfile(output_folder, fgetl(fid));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
model(fullfile(input_folder), fullfile(course_folder), fmodel, GG, ihomo)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 
fileid_ss = fopen(lovess, 'w');
fileid_vd = fopen(lovevd, 'w');
fileid_vt = fopen(lovevt, 'w');
fileid_ht = fopen(loveht, 'w');
    
    % t0
    fgetl(fid);
    line = fgetl(fid);
    t00 = line;
    t0 = str2double(t00);
    fprintf('deformation at time = %8.3f\n', t0);
    % % 
    fclose(fid);
    
    for j=0:385
        if j <= 100
            n = j;
        elseif j>100 && j<=195
            n = 100+20*(j-100);
        elseif j>195 && j<=255
            n = 2000+50*(j-195);
        elseif j>255 && j<=305
            n = 5000+100*(j-255);
        elseif j>305 && j<=385
            n = 10000+500*(j-305);
        end
    
        if n > nup
            break;
        end
      
%         if n~=60000
%            continue;
%         end
    
    
        fprintf(' degree of integral = %d\n', n);

    %  dis_invlap_im  tlove
    tlove = dis_invlap_im(fullfile(course_folder),t0, n, GG, ndepth, depth, deform);

        for i=1:ndepth
            if j >= 2
                 fprintf(fileid_ss, '%d %.1f %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e\n', n, depth(i), tlove(i, 1, :));
            end
            if j >= 1
                 fprintf(fileid_vd, '%d %.1f %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e\n', n, depth(i), tlove(i, 2, :));
            end
            fprintf(fileid_vt, '%d %.1f %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e\n', n, depth(i), tlove(i, 3, :));
            fprintf(fileid_ht, '%d %.1f %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e\n', n, depth(i), tlove(i, 4, :)); 
        end
        m = j;
        md = n;   
    
    end
    
    % Close files
    fclose(fileid_ss);
    fclose(fileid_vd);
    fclose(fileid_vt);
    fclose(fileid_ht);
    
    %%
% 
love(fullfile(base_folder));

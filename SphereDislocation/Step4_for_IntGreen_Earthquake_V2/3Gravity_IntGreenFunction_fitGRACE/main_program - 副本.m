clear;clc;
tic;
faultname = 'Sample';
Model = 1;

base_folder   = pwd;                         % 当前工作目录
input_folder  = fullfile(base_folder, 'input');
output_folder = fullfile(base_folder, 'output', sprintf('Tang2023_M%d_Displacement',Model));

fault_file = fullfile(input_folder,'Earthquake_Fault', sprintf('Fault-%s.dat', faultname));
obs_file   = fullfile(input_folder,'Earthquake_Fault', 'observation point.dat');
 File  = readmatrix(fault_file, 'FileType','text');     % 读取 fault.dat
 FileI = readmatrix(obs_file,   'FileType','text');     % 读取 observation point.dat



    latitude=FileI(:,1);
    longtitude=FileI(:,2);
    lat=File(:,1);
    long=File(:,2);
%     dislocation=File(:,3)*0.001;
    dislocation=File(:,3);
    slip=File(:,4);
    dep1=File(:,5);
    azimuth=File(:,6);
    dip=File(:,7);
    l1=File(:,8);
    w1=File(:,9);

n1 = size(File, 1);
n2 = size(FileI, 1);
n3=105;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%ndepth
n4=20;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
n7=7;

potential2=zeros(n2,1);
gravity2=zeros(n2,1);

    % part one
    base_path = fullfile(input_folder, sprintf('Tang2023_Strain_GF_%d',Model));
  
    % green-function -depth (km)%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    depths = [0.1, 1.0, 2.0, 4.0, 5.0,...
              6.0, 7.0, 8.0, 9.0, 10.0,...
              14.0, 20.0, 32.0, 50.0, 70.0, ...
              100.0, 150.0, 200.0, 300.0, 420.0];

   depth_dirs = ["0.1","1.0","2.0","4.0","5.0", ...
                 "6.0","7.0","8.0","9.0","10.0", ...
                 "14.0","20.0","32.0","50.0","70.0", ...
                 "100.0","150.0","200.0","300.0","420.0"];
    
    % 
    file_types = ["grnfn12", "grnfn32", "grnfn33", "grnfn220"];
    
    % 预分配 g1, g2, g3 以提高效率
    num_types = length(file_types);
    num_depths = length(depths);
    g1 = zeros(num_types, num_depths, 105); 
    g2 = zeros(num_types, num_depths, 105);
    
    %
    for t = 1:num_types
        for d = 1:num_depths
           
%             filename = fullfile(base_path, sprintf('%dkm/%s.dat', depths(d), file_types(t)));
            filename = fullfile(base_path, depth_dirs(d) + "km", file_types(t) + ".dat");

    
    
            if exist(filename, 'file')
               data = readmatrix(filename, 'FileType','text');
                if d == 1 % 只在第 1 次迭代中读取角距数据
                    anglar = data(:,1);
                end
                g1(t, d, :) = data(:,2);
                g2(t, d, :) = data(:,3);
            else
                fprintf('file lost: %s\n', filename);
            end
        end
    end

  for i=1:n2
      seita2=(90.0-latitude(i))*pi/180.0;
      myu2=longtitude(i)*pi/180.0;
      potential=0.0;
      gravity=0.0;
      parfor j=1:n1        
%        for j=1:n1
          seita1=90.0-lat(j);
          myu1=long(j);
          depth1=dep1(j);
          z1=azimuth(j);
          namuta=slip(j);
          delta=dip(j);
          dsr=sqrt(((seita2*180.0/pi-seita1)^2+(myu2*180.0/pi-myu1)^2)*111.19^2 +depth1^2)/l1(j);
          if dsr>10.0
              z1=z1*pi/180.0;
              seita1=seita1*pi/180.0;
              myu1=myu1*pi/180.0;
              namuta=namuta*pi/180.0;
              delta=delta*pi/180.0;
              [fai,z0,z3]=coordinate_transformation(seita1,myu1,seita2,myu2,z1);
              %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
              %% part one
              ar=g1(1,:,:);
              ur1=reshape(ar,n4,n3);
              ur1=ur1';
              ac=g2(1,:,:);
              uc1=reshape(ac,n4,n3);
              uc1=uc1';
              
              dep=[0.1, 1.0, 2.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 14.0, 20.0, 32.0, 50.0, 70.0, ...
                   100.0, 150.0, 200.0, 300.0, 420.0];
%                anglar=FileI1(:,1);
              anglar = data(:,1);
              xi=depth1;
              hi=fai;
              %temps=interp2(dep, anglar, ur1, xi, hi, 'cubic');
              %mesh(xi,hi,temps);
              value1=interp2(dep, anglar, ur1, xi, hi, 'spline');
              value2=interp2(dep, anglar, uc1, xi, hi, 'spline');

              ur12=sin(2.0*z0)*value1;
              uc12=sin(2.0*z0)*value2;

              urr12=value1;
              ucc12=value2;
              %% part two
              ar = g1(2,:,:);
              ur2=reshape(ar,n4,n3);
              ur2=ur2';
              ac=g2(2,:,:);
              uc2=reshape(ac,n4,n3);
              uc2=uc2';

              %dep=[0.0,1.0,2.0,4.0,5.0,6.0,7.0,8.0,9.0,10.0,14.0,20.0,32.0,50.0,70.0,100.0];
              %anglar=FileI1(:,1);
              value1=interp2(dep, anglar, ur2, xi, hi, 'spline');
              value2=interp2(dep, anglar, uc2, xi, hi, 'spline');

              ur32=sin(z0)*value1;
              uc32=sin(z0)*value2;

              ur13=sin(z0+pi/2.0)*value1;
              uc13=sin(z0+pi/2.0)*value2;

              %% part three
              ar = g1(3,:,:);
              ur3=reshape(ar,n4,n3);
              ur3=ur3';
              ac=g2(3,:,:);
              uc3=reshape(ac,n4,n3);
              uc3=uc3';
              %dep=[0.0,1.0,2.0,4.0,5.0,6.0,7.0,8.0,9.0,10.0,14.0,20.0,32.0,50.0,70.0,100.0];
              %anglar=FileI1(:,1);
              value1=interp2(dep, anglar, ur3, xi, hi, 'spline');
              value2=interp2(dep, anglar, uc3, xi, hi, 'spline');
              %value1=spline(n3,n4,dep,anglar,ur3,depth1,fai);
              %value2=spline(n3,n4,dep,anglar,uc3,depth1,fai);
              %value3=interp2(dep,anglar,uf3,depth1,fai,'spline');
              ur33=value1;
              uc33=value2;

              %% part four
              ar = g1(4,:,:);
              ur4=reshape(ar,n4,n3);
              ur4=ur4';
              ac=g2(4,:,:);
              uc4=reshape(ac,n4,n3);
              uc4=uc4';

              %dep=[0.0,1.0,2.0,4.0,5.0,6.0,7.0,8.0,9.0,10.0,14.0,20.0,32.0,50.0,70.0,100.0];
              %anglar=FileI1(:,1);
              value1=interp2(dep, anglar, ur4, xi, hi, 'spline');
              value2=interp2(dep, anglar, uc4, xi, hi, 'spline');
              %value3=interp2(dep, anglar, uf4, xi, hi, 'cubic');
              %value1=spline(n3,n4,dep,anglar,ur4,depth1,fai);
              %value2=spline(n3,n4,dep,anglar,uc4,depth1,fai);
              %value3=spline(n3,n4,dep,anglar,uf4,depth1,fai);
              ur220=value1;
              uc220=value2;

              ur22=ur220+cos(2.0*z0)*urr12;
              uc22=uc220+cos(2.0*z0)*ucc12;
              
              %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
              %shearing dislocation
              urr=cos(namuta)*(ur12*sin(delta)-ur13*cos(delta))+sin(namuta)*(0.50*(ur33-ur22)*sin(2.d0*delta)-ur32*cos(2*delta));
	          ucc=cos(namuta)*(uc12*sin(delta)-uc13*cos(delta))+sin(namuta)*(0.50*(uc33-uc22)*sin(2.d0*delta)-uc32*cos(2*delta));

%               %tensile dislocation
%               urr=ur33*cos(delta)*cos(delta) + ur22*sin(delta)*sin(delta)+ur32*sin(2.0*delta);
%               ucc=uc33*cos(delta)*cos(delta) + uc22*sin(delta)*sin(delta)+uc32*sin(2.0*delta);
             

              tra1=-1.d0*(pi-z3-pi/2.d0);
              tra2=-1.d0*(pi-z3);

              u1=urr;
              u2=ucc;
  
              z1=z1*180.d0/pi;
              namuta=namuta*180.d0/pi;
              delta=delta*180.d0/pi;
              %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
              g = 9.82*10^8;
              u1=u1*dislocation(j)*l1(j)*w1(j)/6371.d0^2;
              u2=u2*g*dislocation(j)*0.001*l1(j)*w1(j)/6371.d0^3;

	          potential=potential+u1;
	          gravity=gravity+u2;
              
          else
              Dl1=l1(j);
              Dw1=w1(j);
              DIS=dislocation(j);
              [seita11,myu11,depth11]=subdivide(seita1,myu1,depth1,z1,namuta,delta,Dl1,Dw1,n7);
              for l=1:n7
                  for m=1:n7
                      seita13=seita11(l,m);
                      myu13=myu11(l,m);
                      depth13=depth11(l,m);
                      ds=sqrt(((seita2*180.0/pi-seita13)^2+(myu2*180.0/pi-myu13)^2)*111.19^2+depth1^2);
                      if ds>=0.1
                          %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                          z1=z1*pi/180.0;
                          seita13=seita13*pi/180.0;
                          myu13=myu13*pi/180.0;
                          namuta=namuta*pi/180.0;
                          delta=delta*pi/180.0;
                          [fai,z0,z3]=coordinate_transformation(seita13,myu13,seita2,myu2,z1);
                          %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                          %% part one
                          ar=g1(1,:,:);
                          ur1=reshape(ar,n4,n3);
                          ur1=ur1';
                          ac=g2(1,:,:);
                          uc1=reshape(ac,n4,n3);
                          uc1=uc1';

                          dep=[0.1, 1.0, 2.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 14.0, 20.0, 32.0, 50.0, 70.0, ...
                              100.0, 150.0, 200.0, 300.0, 420.0];
%                           anglar=FileI1(:,1);       
                          anglar = data(:,1);
                          xi=depth13;
                          hi=fai;
                          value1=interp2(dep, anglar, ur1, xi, hi, 'spline');
                          value2=interp2(dep, anglar, uc1, xi, hi, 'spline');
                          %value1=spline(n3,n4,dep,anglar,ur1,depth13,fai);
                          %value2=spline(n3,n4,dep,anglar,uc1,depth13,fai);
                          %value3=spline(n3,n4,dep,anglar,uf1,depth13,fai);
                          ur12=sin(2.0*z0)*value1;
                          uc12=sin(2.0*z0)*value2;

                          urr12=value1;
                          ucc12=value2;

                          %% part two
                          ar=g1(2,:,:);
                          ur2=reshape(ar,n4,n3);
                          ur2=ur2';
                          ac=g2(2,:,:);
                          uc2=reshape(ac,n4,n3);
                          uc2=uc2';

                          %dep=[0.0,1.0,2.0,4.0,5.0,6.0,7.0,8.0,9.0,10.0,14.0,20.0,32.0,50.0,70.0,100.0];
                          %anglar=FileI1(:,1);
                          value1=interp2(dep, anglar, ur2, xi, hi, 'spline');
                          value2=interp2(dep, anglar, uc2, xi, hi, 'spline');

                          %value1=spline(n3,n4,dep,anglar,ur2,depth13,fai);
                          %value2=spline(n3,n4,dep,anglar,uc2,depth13,fai);
                          %value3=interp2(dep,anglar,uf2,depth1,fai,'spline');
                          ur32=sin(z0)*value1;
                          uc32=sin(z0)*value2;

                          ur13=sin(z0+pi/2.0)*value1;
                          uc13=sin(z0+pi/2.0)*value2;

                          %% part three
                          ar=g1(3,:,:);
                          ur3=reshape(ar,n4,n3);
                          ur3=ur3';
                          ac=g2(3,:,:);
                          uc3=reshape(ac,n4,n3);
                          uc3=uc3';

                          %dep=[0.0,1.0,2.0,4.0,5.0,6.0,7.0,8.0,9.0,10.0,14.0,20.0,32.0,50.0,70.0,100.0];
                          %anglar=FileI1(:,1);
                          value1=interp2(dep, anglar, ur3, xi, hi, 'spline');
                          value2=interp2(dep, anglar, uc3, xi, hi, 'spline');
                          %value1=spline(n3,n4,dep,anglar,ur3,depth13,fai);
                          %value2=spline(n3,n4,dep,anglar,uc3,depth13,fai);
                          %value3=interp2(dep,anglar,uf3,depth1,fai,'spline');
                          ur33=value1;
                          uc33=value2;

                          %% part four
                          ar=g1(4,:,:);
                          ur4=reshape(ar,n4,n3);
                          ur4=ur4';
                          ac=g2(4,:,:);
                          uc4=reshape(ac,n4,n3);
                          uc4=uc4';

                          %dep=[0.0,1.0,2.0,4.0,5.0,6.0,7.0,8.0,9.0,10.0,14.0,20.0,32.0,50.0,70.0,100.0];
                          %anglar=FileI1(:,1);
                          value1=interp2(dep, anglar, ur4, xi, hi, 'spline');
                          value2=interp2(dep, anglar, uc4, xi, hi, 'spline');
%                           value3=interp2(dep, anglar, uf4, xi, hi, 'spline');
                          %value1=spline(n3,n4,dep,anglar,ur4,depth13,fai);
                          %value2=spline(n3,n4,dep,anglar,uc4,depth13,fai);
                          %value3=spline(n3,n4,dep,anglar,uf4,depth13,fai);
                          ur220=value1;
                          uc220=value2;

                          ur22=ur220+cos(2.0*z0)*urr12;
                          uc22=uc220+cos(2.0*z0)*ucc12;

                          %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                          %shearing dislocation
                          urr=cos(namuta)*(ur12*sin(delta)-ur13*cos(delta))+sin(namuta)*(0.50*(ur33-ur22)*sin(2.0*delta)-ur32*cos(2*delta));
	                      ucc=cos(namuta)*(uc12*sin(delta)-uc13*cos(delta))+sin(namuta)*(0.50*(uc33-uc22)*sin(2.0*delta)-uc32*cos(2*delta));
%                           %tensile dislocation
%                           urr=ur33*cos(delta)*cos(delta) + ur22*sin(delta)*sin(delta)+ur32*sin(2.0*delta);
%                           ucc=uc33*cos(delta)*cos(delta) + uc22*sin(delta)*sin(delta)+uc32*sin(2.0*delta);
%                           uff=uf33*cos(delta)*cos(delta) + uf22*sin(delta)*sin(delta)+uf32*sin(2.0*delta);

                          tra1=-1.d0*(pi-z3-pi/2.0);
                          tra2=-1.d0*(pi-z3);

                          u1=urr;
                          u2=ucc;
  
                          z1=z1*180.d0/pi;
                          namuta=namuta*180.d0/pi;
                          delta=delta*180.d0/pi;
                          %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                      else
                          u1=0.0;
                          u2=0.0;
                      end
                      d6=n7*n7*1.0;
                      g = 9.82*10^8;
                      u1=u1*dislocation(j)*l1(j)*w1(j)/d6/6371.0^2;
                      u2=u2*g*dislocation(j)*0.001*l1(j)*w1(j)/d6/6371.0^3;

                      potential=potential+u1;
	                  gravity=gravity+u2;
                  end
              end 
          end        
      end
     
    potential2(i)=potential;
    gravity2(i)=gravity;

%     count = i;      
  end

output_file = fullfile(output_folder, sprintf('grivity%s_M%d.dat', faultname,Model));
if ~exist(output_folder, 'dir')
    fprintf('输出目录不存在，正在创建: %s\n', output_folder);
    mkdir(output_folder);
end
fid = fopen(output_file, 'w');

for i=1:n2
    fprintf(fid,'%4.4f %4.4f %4.4e %4.4e\n',longtitude(i),latitude(i),potential2(i),gravity2(i)); 
end
fclose(fid); 

toc
f = msgbox('Operation Completed!');      

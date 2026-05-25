function run_Tang2023_displacement(faultname, Model, sourceType, Earthname,faultsource)
    base_folder   = pwd;                         % 
    input_folder  = fullfile(base_folder, 'input');
    output_folder = fullfile(base_folder, 'output', sprintf('%s_M%d_Displacement',Earthname, Model));
    if ~exist(output_folder, 'dir')
        mkdir(output_folder);
    end
    
    fault_file = fullfile(input_folder,'Earthquake_Fault', sprintf('%s_%s.dat', faultsource,faultname));
    obs_file   = fullfile(input_folder,'Earthquake_Fault', sprintf('observation point-%s.dat', faultname));
    File  = readmatrix(fault_file, 'FileType','text');     % fault.dat
    FileI = readmatrix(obs_file,   'FileType','text');     % observation point.dat
    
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
    n7=7;
    
    TAA=zeros(n2,1);
    Tuu=zeros(n2,1);
    Tuz=zeros(n2,1);
    
    base_path = fullfile(input_folder, sprintf('%s_Displacement_GF_%d',Earthname,Model));
    
    % green-function -depth (km)
    depths = [0.1, 1.0, 2.0, 4.0, 5.0,...
              6.0, 7.0, 8.0, 9.0, 10.0,...
              14.0, 20.0, 32.0, 50.0, 70.0, ...
              100.0, 150.0, 200.0, 300.0, 420.0];
    
    depth_dirs = ["0.1","1.0","2.0","4.0","5.0", ...
                 "6.0","7.0","8.0","9.0","10.0", ...
                 "14.0","20.0","32.0","50.0","70.0", ...
                 "100.0","150.0","200.0","300.0","420.0"];
    
    file_types = ["grnfn12", "grnfn32", "grnfn33", "grnfn220"];
    
    
    % greenfunction matrix
    num_types = length(file_types);
    num_depths = length(depths);
    g1 = zeros(num_types, num_depths, 105); 
    g2 = zeros(num_types, num_depths, 105);
    g3 = zeros(num_types, num_depths, 105);
        
    %read greenfunction
    for t = 1:num_types
        for d = 1:num_depths
           
            filename = fullfile(base_path, depth_dirs(d) + "km", file_types(t) + ".dat"); 
    
            if exist(filename, 'file')
               data = readmatrix(filename, 'FileType','text');
                if d == 1 % 
                    anglar = data(:,1);
                end
                g1(t, d, :) = data(:,2);
                g2(t, d, :) = data(:,3);
                g3(t, d, :) = data(:,4);
            else
                fprintf('file lost: %s\n', filename);
            end
        end
    end
    
    % give greenfunction for value
    dep=[0.1, 1.0, 2.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 14.0, 20.0, 32.0, 50.0, 70.0, ...
       100.0, 150.0, 200.0, 300.0, 420.0];
    %part one
    ar=g1(1,:,:);
    ur1=reshape(ar,n4,n3);
    ur1=ur1';
    ac=g2(1,:,:);
    uc1=reshape(ac,n4,n3);
    af=g3(1,:,:);
    uc1=uc1';
    uf1=reshape(af,n4,n3);
    uf1=uf1';
    %part two
    ar = g1(2,:,:);
    ur2=reshape(ar,n4,n3);
    ur2=ur2';
    ac=g2(2,:,:);
    uc2=reshape(ac,n4,n3);
    uc2=uc2';
    af=g3(2,:,:);
    uf2=reshape(af,n4,n3);
    uf2=uf2';
    %part three
    ar = g1(3,:,:);
    ur3=reshape(ar,n4,n3);
    ur3=ur3';
    ac=g2(3,:,:);
    uc3=reshape(ac,n4,n3);
    uc3=uc3';
    af=g3(3,:,:);
    uf3=reshape(af,n4,n3);
    uf3=uf3';
    %part four
    ar = g1(4,:,:);
    ur4=reshape(ar,n4,n3);
    ur4=ur4';
    ac=g2(4,:,:);
    uc4=reshape(ac,n4,n3);
    uc4=uc4';
    af=g3(4,:,:);
    uf4=reshape(af,n4,n3);
    uf4=uf4';
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    for i=1:n2
      seita2=(90.0-latitude(i))*pi/180.0;
      myu2=longtitude(i)*pi/180.0;
      ux_j = zeros(n1,1);
      uy_j = zeros(n1,1);
      uz_j = zeros(n1,1);
       parfor j=1:n1
          u1_sum = 0;
          u2_sum = 0;
          u3_sum = 0;
    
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
              xi=depth1;
              hi=fai;
              [u1,u2,u3] = compute_displacement(sourceType, xi, hi, dep, z0, z3, anglar, namuta, delta, ...
                                ur1, uc1, uf1, ur2, uc2, uf2, ...
                                ur3, uc3, uf3, ur4, uc4, uf4);
    
              z1=z1*180.0/pi;
              namuta=namuta*180.0/pi;
              delta=delta*180.0/pi;
              
              %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
              u1=u1*dislocation(j)*l1(j)*w1(j)/6371.0^2;
              u2=u2*dislocation(j)*l1(j)*w1(j)/6371.0^2;
              u3=u3*dislocation(j)*l1(j)*w1(j)/6371.0^2;
    
              u1_sum = u1_sum + u1;
              u2_sum = u2_sum + u2;
              u3_sum = u3_sum + u3;
              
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
                          xi=depth13;
                          hi=fai;
                          [u1,u2,u3] = compute_displacement(sourceType, xi, hi, dep, z0, z3, anglar, namuta, delta, ...
                                ur1, uc1, uf1, ur2, uc2, uf2, ...
                                ur3, uc3, uf3, ur4, uc4, uf4);
    
                          z1=z1*180.0/pi;
                          namuta=namuta*180.0/pi;
                          delta=delta*180.0/pi;
                          %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                      else
                          u1=0.0;
                          u2=0.0;
                          u3=0.0;
                      end
                      d6=n7*n7*1.0;
                      u1=u1*dislocation(j)*l1(j)*w1(j)/d6/6371.0^2;
                      u2=u2*dislocation(j)*l1(j)*w1(j)/d6/6371.0^2;
                      u3=u3*dislocation(j)*l1(j)*w1(j)/d6/6371.0^2;
    
                      u1_sum = u1_sum + u1;
                      u2_sum = u2_sum + u2;
                      u3_sum = u3_sum + u3; 
                  end
              end 
          end 
          ux_j(j) = u1_sum;
          uy_j(j) = u2_sum;
          uz_j(j) = u3_sum;
       end
    TAA(i)=sum(ux_j);
    Tuu(i)=sum(uy_j);
    Tuz(i)=sum(uz_j); 
    end
    
    output_file = fullfile(output_folder, sprintf('S1%-s_%s.dat', faultname,faultsource));

    
    fid = fopen(output_file, 'w');
    for i=1:n2
        fprintf(fid,'%4.4f %4.4f   %4.4e   %4.4e   %4.4e \n',longtitude(i),latitude(i),TAA(i),Tuu(i),Tuz(i)); 
    end
    fclose(fid); 
end
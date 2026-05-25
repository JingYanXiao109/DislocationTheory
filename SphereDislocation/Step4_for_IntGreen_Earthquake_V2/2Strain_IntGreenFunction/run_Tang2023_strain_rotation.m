function run_Tang2023_strain_rotation(faultname, Model, sourceType, Earthname,faultsource)

    base_folder   = pwd;                         % 
    input_folder  = fullfile(base_folder, 'input');
    output_folder = fullfile(base_folder, 'output', sprintf('%s_M%d_Strain-Rotation',Earthname, Model));
    if ~exist(output_folder, 'dir')
        mkdir(output_folder);
    end
    
    fault_file = fullfile(input_folder,'Earthquake_Fault', sprintf('%s_%s.dat', faultsource,faultname));
    obs_file   = fullfile(input_folder,'Earthquake_Fault', sprintf('observation point-%s.dat', faultname));
    File  = readmatrix(fault_file, 'FileType','text');     
    FileI = readmatrix(obs_file,   'FileType','text');     
    
    latitude=FileI(:,1);
    longtitude=FileI(:,2);
    lat=File(:,1);
    long=File(:,2);
    dislocation=File(:,3)*0.001;
    %     dislocation=File(:,3);
    slip=File(:,4);
    dep1=File(:,5);
    azimuth=File(:,6);
    dip=File(:,7);
    l1=File(:,8);
    w1=File(:,9);
    
    n1 = size(File, 1);
    n2 = size(FileI, 1);
    n3=105;
    
    %ndepth
    n4=20;
    n7=7;
    
    errsum2=zeros(n2,1);
    eccsum2=zeros(n2,1);
    effsum2=zeros(n2,1);
    ecfsum2=zeros(n2,1);
    wcfsum2=zeros(n2,1);
    wrcsum2=zeros(n2,1);
    wrfsum2=zeros(n2,1);
    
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
    
    file_types = ["grnfn12", "grnfn32", "grnfn33", "grnfn220"];
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    num_types = length(file_types);
    num_depths = length(depths);
    g1 = zeros(num_types, num_depths, 105); 
    g2 = zeros(num_types, num_depths, 105);
    g3 = zeros(num_types, num_depths, 105);
    g4 = zeros(num_types, num_depths, 105);
    g5 = zeros(num_types, num_depths, 105);
    g6 = zeros(num_types, num_depths, 105);
    g7 = zeros(num_types, num_depths, 105);
    
    % read strain rotation greenfuntion
    for t = 1:num_types
        for d = 1:num_depths
            filename = fullfile(base_path, depth_dirs(d) + "km", file_types(t) + ".dat");
            if exist(filename, 'file')
               data = readmatrix(filename, 'FileType','text');
                if d == 1 % 只在第 1 次迭代中读取角距数据
                    anglar = data(:,1);
                end
                g1(t, d, :) = data(:,2);
                g2(t, d, :) = data(:,3);
                g3(t, d, :) = data(:,4);
                g4(t, d, :) = data(:,5);
                g5(t, d, :) = data(:,6);
                g6(t, d, :) = data(:,7);
                g7(t, d, :) = data(:,8);
            else
                fprintf('file lost: %s\n', filename);
            end
        end
    end
    
    dep=[0.1, 1.0, 2.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 14.0, 20.0, 32.0, 50.0, 70.0, ...
           100.0, 150.0, 200.0, 300.0, 420.0];
    
    %% part one
    aerr=g1(1,:,:);
    err1=reshape(aerr,n4,n3);
    err1=err1';
    aecc=g2(1,:,:);
    ecc1=reshape(aecc,n4,n3);
    ecc1=ecc1';
    aeff=g3(1,:,:);
    eff1=reshape(aeff,n4,n3);
    eff1=eff1';
    aecf=g4(1,:,:);
    ecf1=reshape(aecf,n4,n3);
    ecf1=ecf1';
    awcf=g5(1,:,:);
    wcf1=reshape(awcf,n4,n3);
    wcf1=wcf1';
    awrc=g6(1,:,:);
    wrc1=reshape(awrc,n4,n3);
    wrc1=wrc1';
    awrf=g7(1,:,:);
    wrf1=reshape(awrf,n4,n3);
    wrf1=wrf1';
    
    %% part two
    aerr=g1(2,:,:);
    err2=reshape(aerr,n4,n3);
    err2=err2';
    aecc=g2(2,:,:);
    ecc2=reshape(aecc,n4,n3);
    ecc2=ecc2';
    aeff=g3(2,:,:);
    eff2=reshape(aeff,n4,n3);
    eff2=eff2';
    aecf=g4(2,:,:);
    ecf2=reshape(aecf,n4,n3);
    ecf2=ecf2';
    
    awcf=g5(2,:,:);
    wcf2=reshape(awcf,n4,n3);
    wcf2=wcf2';
    awrc=g6(2,:,:);
    wrc2=reshape(awrc,n4,n3);
    wrc2=wrc2';
    awrf=g7(2,:,:);
    wrf2=reshape(awrf,n4,n3);
    wrf2=wrf2';
    
    %% part three
    aerr=g1(3,:,:);
    err3=reshape(aerr,n4,n3);
    err3=err3';
    aecc=g2(3,:,:);
    ecc3=reshape(aecc,n4,n3);
    ecc3=ecc3';
    aeff=g3(3,:,:);
    eff3=reshape(aeff,n4,n3);
    eff3=eff3';
    aecf=g4(3,:,:);
    ecf3=reshape(aecf,n4,n3);
    ecf3=ecf3';
    
    awcf=g5(3,:,:);
    wcf3=reshape(awcf,n4,n3);
    wcf3=wcf3';
    awrc=g6(3,:,:);
    wrc3=reshape(awrc,n4,n3);
    wrc3=wrc3';
    awrf=g7(3,:,:);
    wrf3=reshape(awrf,n4,n3);
    wrf3=wrf3';
    
    %% part Four
    aerr=g1(4,:,:);
    err4=reshape(aerr,n4,n3);
    err4=err4';
    aecc=g2(4,:,:);
    ecc4=reshape(aecc,n4,n3);
    ecc4=ecc4';
    aeff=g3(4,:,:);
    eff4=reshape(aeff,n4,n3);
    eff4=eff4';
    aecf=g4(4,:,:);
    ecf4=reshape(aecf,n4,n3);
    ecf4=ecf4';
    
    awcf=g5(4,:,:);
    wcf4=reshape(awcf,n4,n3);
    wcf4=wcf4';
    awrc=g6(4,:,:);
    wrc4=reshape(awrc,n4,n3);
    wrc4=wrc4';
    awrf=g7(4,:,:);
    wrf4=reshape(awrf,n4,n3);
    wrf4=wrf4';
    
    for i=1:n2
        seita2=(90.0-latitude(i))*pi/180.0;
        myu2=longtitude(i)*pi/180.0;
      %
        errsum_j = zeros(n1,1);
        eccsum_j = zeros(n1,1);
        effsum_j = zeros(n1,1);
        ecfsum_j = zeros(n1,1);
        wcfsum_j = zeros(n1,1);
        wrcsum_j = zeros(n1,1);
        wrfsum_j = zeros(n1,1);

        parfor j=1:n1
%        for j=1:n1
            err1_sum = 0;
            ecc1_sum = 0;
            eff1_sum = 0;
            ecf1_sum = 0;
            wcf1_sum = 0;
            wrc1_sum = 0;
            wrf1_sum = 0;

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
                [err, ecc, eff, ecf, wcf, wrc, wrf] = compute_strain_rotation(sourceType, ...
                                xi, hi, dep, z0, z3, anglar, namuta, delta, ...
                                err1, ecc1, eff1, ecf1, wcf1, wrc1, wrf1, ...
                                err2, ecc2, eff2, ecf2, wcf2, wrc2, wrf2, ...
                                err3, ecc3, eff3, ecf3, wcf3, wrc3, wrf3, ...
                                err4, ecc4, eff4, ecf4, wcf4, wrc4, wrf4);
                
                z1=z1*180.0/pi;
                namuta=namuta*180.0/pi;
                delta=delta*180.0/pi;
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                err=err*dislocation(j)*l1(j)*w1(j)/6371.0^2;
                ecc=ecc*dislocation(j)*l1(j)*w1(j)/6371.0^2;
                eff=eff*dislocation(j)*l1(j)*w1(j)/6371.0^2;
                ecf=ecf*dislocation(j)*l1(j)*w1(j)/6371.0^2;
                
                wcf=wcf*dislocation(j)*l1(j)*w1(j)/6371.0^2;
                wrc=wrc*dislocation(j)*l1(j)*w1(j)/6371.0^2;
                wrf=wrf*dislocation(j)*l1(j)*w1(j)/6371.0^2;
                
                err1_sum = err1_sum + err;
                ecc1_sum = ecc1_sum + ecc;
                eff1_sum = eff1_sum + eff;
                ecf1_sum = ecf1_sum + ecf;
                wcf1_sum = wcf1_sum + wcf;
                wrc1_sum = wrc1_sum + wrc;
                wrf1_sum = wrf1_sum + wrf;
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
                            z1=z1*pi/180.0;
                            seita13=seita13*pi/180.0;
                            myu13=myu13*pi/180.0;
                            namuta=namuta*pi/180.0;
                            delta=delta*pi/180.0;
                            [fai,z0,z3]=coordinate_transformation(seita13,myu13,seita2,myu2,z1);
                            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                            xi=depth13;
                            hi=fai;
                            [err, ecc, eff, ecf, wcf, wrc, wrf] = compute_strain_rotation(sourceType, ...
                            xi, hi, dep, z0, z3, anglar, namuta, delta, ...
                            err1, ecc1, eff1, ecf1, wcf1, wrc1, wrf1, ...
                            err2, ecc2, eff2, ecf2, wcf2, wrc2, wrf2, ...
                            err3, ecc3, eff3, ecf3, wcf3, wrc3, wrf3, ...
                            err4, ecc4, eff4, ecf4, wcf4, wrc4, wrf4);
                            
                            z1=z1*180.0/pi;
                            namuta=namuta*180.0/pi;
                            delta=delta*180.0/pi;
                        else
                            err=0.0;
                            ecc=0.0;
                            eff=0.0;
                            ecf=0.0;
                            wcf=0.0;
                            wrc=0.0;
                            wrf=0.0;
                        end
                        d6=n7*n7*1.0;
                        err=err*dislocation(j)*l1(j)*w1(j)/d6/6371.0^2;
                        ecc=ecc*dislocation(j)*l1(j)*w1(j)/d6/6371.0^2;
                        eff=eff*dislocation(j)*l1(j)*w1(j)/d6/6371.0^2;
                        ecf=ecf*dislocation(j)*l1(j)*w1(j)/d6/6371.0^2;
                        
                        wcf=wcf*dislocation(j)*l1(j)*w1(j)/d6/6371.0^2;
                        wrc=wrc*dislocation(j)*l1(j)*w1(j)/d6/6371.0^2;
                        wrf=wrf*dislocation(j)*l1(j)*w1(j)/d6/6371.0^2;
                        
                        err1_sum = err1_sum + err;
                        ecc1_sum = ecc1_sum + ecc;
                        eff1_sum = eff1_sum + eff;
                        ecf1_sum = ecf1_sum + ecf;
                        wcf1_sum = wcf1_sum + wcf;
                        wrc1_sum = wrc1_sum + wrc;
                        wrf1_sum = wrf1_sum + wrf;
                    end
                end 
            end
            errsum_j(j) = err1_sum;
            eccsum_j(j) = ecc1_sum;
            effsum_j(j) = eff1_sum;
            ecfsum_j(j) = ecf1_sum;
            wcfsum_j(j) = wcf1_sum;
            wrcsum_j(j) = wrc1_sum;
            wrfsum_j(j) = wrf1_sum;
        end
        errsum2(i)=sum(errsum_j);
        eccsum2(i)=sum(eccsum_j);
        effsum2(i)=sum(effsum_j);
        ecfsum2(i)=sum(ecfsum_j);
        wcfsum2(i)=sum(wcfsum_j);
        wrcsum2(i)=sum(wrcsum_j);
        wrfsum2(i)=sum(wrfsum_j);     
    end
    
    output_file = fullfile(output_folder, sprintf('sphere_results_type-%s_%s.dat', faultname,faultsource));
    
    fid = fopen(output_file, 'w');
    for i=1:n2
        fprintf(fid,'%4.4f %4.4f %4.4e %4.4e %4.4e %4.4e %4.4e %4.4e %4.4e \n',...
            longtitude(i),latitude(i),errsum2(i),eccsum2(i),effsum2(i),ecfsum2(i),...
            wcfsum2(i),wrcsum2(i),wrfsum2(i)); 
    end
    fclose(fid); 
end
   

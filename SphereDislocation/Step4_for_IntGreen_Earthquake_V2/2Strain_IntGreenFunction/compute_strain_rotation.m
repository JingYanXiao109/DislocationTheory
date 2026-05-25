function [err, ecc, eff, ecf, wcf, wrc, wrf] = compute_strain_rotation(sourceType, ...
    xi, hi, dep, z0, z3, anglar, namuta, delta, ...
    err1, ecc1, eff1, ecf1, wcf1, wrc1, wrf1, ...
    err2, ecc2, eff2, ecf2, wcf2, wrc2, wrf2, ...
    err3, ecc3, eff3, ecf3, wcf3, wrc3, wrf3, ...
    err4, ecc4, eff4, ecf4, wcf4, wrc4, wrf4)

    % Part one
    value1=interp2(dep, anglar, err1, xi, hi, 'spline');
    value2=interp2(dep, anglar, ecc1, xi, hi, 'spline');
    value3=interp2(dep, anglar, eff1, xi, hi, 'spline');
    value4=interp2(dep, anglar, ecf1, xi, hi, 'spline');
    value5=interp2(dep, anglar, wcf1, xi, hi, 'spline');
    value6=interp2(dep, anglar, wrc1, xi, hi, 'spline');
    value7=interp2(dep, anglar, wrf1, xi, hi, 'spline');

    err12=sin(2.0*z0)*value1;
    ecc12=sin(2.0*z0)*value2;
    eff12=sin(2.0*z0)*value3;
    ecf12=cos(2.0*z0)*value4;
    wcf12=cos(2.0*z0)*value5;
    wrc12=sin(2.0*z0)*value6;
    wrf12=cos(2.0*z0)*value7;
    
    errrr12=value1;
    ecccc12=value2;
    effff12=value3;
    ecfcf12=value4;
    wcfcf12=value5;
    wrcrc12=value6;
    wrfrf12=value7;
    
    % part two
    value1=interp2(dep, anglar, err2, xi, hi, 'spline');
    value2=interp2(dep, anglar, ecc2, xi, hi, 'spline');
    value3=interp2(dep, anglar, eff2, xi, hi, 'spline');
    value4=interp2(dep, anglar, ecf2, xi, hi, 'spline');
    value5=interp2(dep, anglar, wcf2, xi, hi, 'spline');
    value6=interp2(dep, anglar, wrc2, xi, hi, 'spline');
    value7=interp2(dep, anglar, wrf2, xi, hi, 'spline');

    err32=sin(z0)*value1;
    ecc32=sin(z0)*value2;
    eff32=sin(z0)*value3;
    ecf32=cos(z0)*value4;
    wcf32=cos(z0)*value5;
    wrc32=sin(z0)*value6;
    wrf32=cos(z0)*value7;
    
    err13=sin(z0+pi/2.0)*value1;
    ecc13=sin(z0+pi/2.0)*value2;
    eff13=sin(z0+pi/2.0)*value3;
    ecf13=cos(z0+pi/2.0)*value4;
    wcf13=cos(z0+pi/2.0)*value5;
    wrc13=sin(z0+pi/2.0)*value6;
    wrf13=cos(z0+pi/2.0)*value7;
        
    %Part three
    value1=interp2(dep, anglar, err3, xi, hi, 'spline');
    value2=interp2(dep, anglar, ecc3, xi, hi, 'spline');
    value3=interp2(dep, anglar, eff3, xi, hi, 'spline');
    value4=interp2(dep, anglar, ecf3, xi, hi, 'spline');
    value5=interp2(dep, anglar, wcf3, xi, hi, 'spline');
    value6=interp2(dep, anglar, wrc3, xi, hi, 'spline');
    value7=interp2(dep, anglar, wrf3, xi, hi, 'spline');

    err33=value1;
    ecc33=value2;
    eff33=value3;
    ecf33=value4;
    wcf33=value5;
    wrc33=value6;
    wrf33=value7;
    
    %Part four
    value1=interp2(dep, anglar, err4, xi, hi, 'spline');
    value2=interp2(dep, anglar, ecc4, xi, hi, 'spline');
    value3=interp2(dep, anglar, eff4, xi, hi, 'spline');
    value4=interp2(dep, anglar, ecf4, xi, hi, 'spline');
    value5=interp2(dep, anglar, wcf4, xi, hi, 'spline');
    value6=interp2(dep, anglar, wrc4, xi, hi, 'spline');
    value7=interp2(dep, anglar, wrf4, xi, hi, 'spline');

    err220=value1;
    ecc220=value2;
    eff220=value3;
    ecf220=value4;
    wcf220=value5;
    wrc220=value6;
    wrf220=value7;
    
    err222= errrr12*cos(2.0*z0);
    ecc222= ecccc12*cos(2.0*z0);
    eff222= effff12*cos(2.0*z0);
    ecf222=-ecfcf12*sin(2.0*z0);
    wcf222=-wcfcf12*sin(2.0*z0);
    wrc222= wrcrc12*cos(2.0*z0);
    wrf222=-wrfrf12*sin(2.0*z0);
    
    err22 = err220 + err222;
    ecc22 = ecc220 + ecc222;
    eff22 = eff220 + eff222;
    ecf22 = ecf220 + ecf222;
    wcf22 = wcf220 + wcf222;
    wrc22 = wrc220 + wrc222;
    wrf22 = wrf220 + wrf222;   
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    if sourceType == 00
        %shearing dislocation
        errrr=cos(namuta)*(err12*sin(delta)-err13*cos(delta))+sin(namuta)*(0.50*(err33-err22)*sin(2.0*delta)-err32*cos(2.0*delta));
        ecccc=cos(namuta)*(ecc12*sin(delta)-ecc13*cos(delta))+sin(namuta)*(0.50*(ecc33-ecc22)*sin(2.0*delta)-ecc32*cos(2.0*delta));
        effff=cos(namuta)*(eff12*sin(delta)-eff13*cos(delta))+sin(namuta)*(0.50*(eff33-eff22)*sin(2.0*delta)-eff32*cos(2.0*delta));
        ecfcf=cos(namuta)*(ecf12*sin(delta)-ecf13*cos(delta))+sin(namuta)*(0.50*(ecf33-ecf22)*sin(2.0*delta)-ecf32*cos(2.0*delta));
        
        wcfcf=cos(namuta)*(wcf12*sin(delta)-wcf13*cos(delta))+sin(namuta)*(0.50*(wcf33-wcf22)*sin(2.0*delta)-wcf32*cos(2.0*delta));
        wrcrc=cos(namuta)*(wrc12*sin(delta)-wrc13*cos(delta))+sin(namuta)*(0.50*(wrc33-wrc22)*sin(2.0*delta)-wrc32*cos(2.0*delta));
        wrfrf=cos(namuta)*(wrf12*sin(delta)-wrf13*cos(delta))+sin(namuta)*(0.50*(wrf33-wrf22)*sin(2.0*delta)-wrf32*cos(2.0*delta));
    elseif sourceType == 11
        %tensile dislocation
        errrr=err33*cos(delta)*cos(delta) + err22*sin(delta)*sin(delta)+err32*sin(2.0*delta);
        ecccc=ecc33*cos(delta)*cos(delta) + ecc22*sin(delta)*sin(delta)+ecc32*sin(2.0*delta);
        effff=eff33*cos(delta)*cos(delta) + eff22*sin(delta)*sin(delta)+eff32*sin(2.0*delta);
        ecfcf=ecf33*cos(delta)*cos(delta) + ecf22*sin(delta)*sin(delta)+ecf32*sin(2.0*delta);
        
        wcfcf=wcf33*cos(delta)*cos(delta) + wcf22*sin(delta)*sin(delta)+wcf32*sin(2.0*delta);
        wrcrc=wrc33*cos(delta)*cos(delta) + wrc22*sin(delta)*sin(delta)+wrc32*sin(2.0*delta);
        wrfrf=wrf33*cos(delta)*cos(delta) + wrf22*sin(delta)*sin(delta)+wrf32*sin(2.0*delta);
    end
                  
    tra1=-1.0*(pi-z3-pi/2.0);
    tra2=-1.0*(pi-z3);
    
    err = errrr;
    ecc = ecccc*cos(tra2)*cos(tra2) - 2.0*ecfcf*cos(tra2)*sin(tra2) + effff*sin(tra2)*sin(tra2);
    eff = ecccc*cos(tra1)*cos(tra1) - 2.0*ecfcf*cos(tra1)*sin(tra1) + effff*sin(tra1)*sin(tra1);
    ecf = cos(tra1)*(ecccc*cos(tra2) - ecfcf*sin(tra2)) + sin(tra1)*(-ecfcf*cos(tra2) + effff*sin(tra2));
    
    wcf = -wcfcf*cos(tra2)*sin(tra1) + wcfcf*cos(tra1)*sin(tra2);
    wrc =  wrcrc*cos(tra2) - wrfrf*sin(tra2);
    wrf =  wrcrc*cos(tra1) - wrfrf*sin(tra1);

end
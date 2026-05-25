function [u1,u2] = compute_gravity_geoid(sourceType, xi, hi, dep, z0, z3, anglar, namuta, delta, ...
    ur1, uc1,  ur2, uc2, ...
    ur3, uc3,  ur4, uc4)

    value1=interp2(dep, anglar, ur1, xi, hi, 'spline');
    value2=interp2(dep, anglar, uc1, xi, hi, 'spline');
    
    ur12=sin(2.0*z0)*value1;
    uc12=sin(2.0*z0)*value2;
    
    urr12=value1;
    ucc12=value2;
    
    % part two
    value1=interp2(dep, anglar, ur2, xi, hi, 'spline');
    value2=interp2(dep, anglar, uc2, xi, hi, 'spline');
    
    ur32=sin(z0)*value1;
    uc32=sin(z0)*value2;
    
    ur13=sin(z0+pi/2.0)*value1;
    uc13=sin(z0+pi/2.0)*value2;
    
    % Part three
    value1=interp2(dep, anglar, ur3, xi, hi, 'spline');
    value2=interp2(dep, anglar, uc3, xi, hi, 'spline');
    
    ur33=value1;
    uc33=value2;

    %part four
    value1=interp2(dep, anglar, ur4, xi, hi, 'spline');
    value2=interp2(dep, anglar, uc4, xi, hi, 'spline');
    
    ur220=value1;
    uc220=value2;
    
    ur22=ur220+cos(2.0*z0)*urr12;
    uc22=uc220+cos(2.0*z0)*ucc12;
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    if sourceType == 00
        %shearing dislocation
        urr=cos(namuta)*(ur12*sin(delta)-ur13*cos(delta))+...
            sin(namuta)*(0.50*(ur33-ur22)*sin(2.0*delta)-ur32*cos(2.0*delta));
        ucc=cos(namuta)*(uc12*sin(delta)-uc13*cos(delta))+...
            sin(namuta)*(0.50*(uc33-uc22)*sin(2.0*delta)-uc32*cos(2.0*delta));
    elseif sourceType == 11
        %tensile dislocation
        urr=ur33*cos(delta)*cos(delta) + ur22*sin(delta)*sin(delta)+ur32*sin(2.0*delta);
        ucc=uc33*cos(delta)*cos(delta) + uc22*sin(delta)*sin(delta)+uc32*sin(2.0*delta);
    end
    
    tra1=-1.0*(pi-z3-pi/2.0);
    tra2=-1.0*(pi-z3);
    
    u1=urr;
    u2=ucc;
end
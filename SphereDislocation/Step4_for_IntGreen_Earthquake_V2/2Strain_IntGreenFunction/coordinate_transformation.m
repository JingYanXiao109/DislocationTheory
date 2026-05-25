function [ fai,z0,z3 ] = coordinate_transformation( seita1,myu1,seita2,myu2,z1 )
%UNTITLED4 Summary of this function goes here
%   Detailed explanation goes here
ang1=cos(seita1)*cos(seita2)+sin(seita1)*sin(seita2)*cos(myu2-myu1); 
if ang1>1.0
    ang1=1.0;
elseif ang1<-1.0
    ang1=-1.0;
end 
f=acos(ang1);
fai=f*180.0/pi;
              
ang2=sin(seita2)*sin(myu2-myu1)/sin(f);
if ang2>1.0
    ang2=1.0;
elseif ang2<-1.0
    ang2=-1.0;
end
z2=asin(ang2);
adjust=(1.0/(sin(seita1)*sin(f)))*(cos(seita2)-cos(seita1)*cos(f));
if adjust<0.0
    z2=pi-z2;
end
z0=z1-z2;
              
z3 = asin(sin(seita1)*sin(myu2-myu1)/sin(f));
adjust=(1.d0/(sin(seita2)*sin(f)))*(cos(seita1)-cos(seita2)*cos(f));
if adjust<0.0
    z3=pi-z3;
end

end


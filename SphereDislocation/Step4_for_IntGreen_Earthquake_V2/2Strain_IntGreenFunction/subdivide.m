function [ seita11,myu11,depth11 ] = subdivide( seita1,myu1,depth1,z1,namuta,delta,Dl1,Dw1,n7 )
%UNTITLED3 Summary of this function goes here
%   Detailed explanation goes here
%l=Dl1;
%w=Dw1;
%ip=N7;
%IQ = N7
%dipangle = DELTA delta
%slipangle = NAMUTA namuta
aa=6371.d0; 
seita11=rand(n7,n7);
myu11=rand(n7,n7);
depth11=rand(n7,n7);
z1=z1*pi/180.d0;
seita1=seita1*pi/180.d0;
myu1=myu1*pi/180.d0;
%depth1=depth1;
delta=delta*pi/180.d0;
namuta=namuta*pi/180.d0;  
%      %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  
%     calculate the place of the left-top point of the finite fault

%      --------------------------------------------------------------------------------------
Cl=Dl1/n7;
Cw=Dw1/n7;
      
i=(n7+1)/2;
j=(n7+1)/2;

c=sqrt(((j-0.5)*Cw*cos(delta))^2+((i-0.5)*Cl)^2);
alfa=atan((j-0.5)*Cw*cos(delta)/((i-0.5)*Cl));
      
seita1=seita1+c*cos(z1+alfa)/aa;
myu1=myu1-c*sin(z1+alfa)/(aa*sin(seita1));
depth1=depth1-(j-0.5)*Cw*sin(delta);

%      --------------------------------------------------------------------------------------
  
%     &&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&
%      This section is respect to calulate the place of each unit on a finite fault.
%      The side lengths of each elements are:     
    
for i=1:n7
    for j=1:n7
        c=sqrt(((j-0.5)*Cw*cos(delta))^2+((i-0.50)*Cl)^2);
        alfa=atan((j-0.5)*Cw*cos(delta)/((i-0.5)*Cl));
      
	   seita11(i,j)=seita1-c*cos(z1+alfa)/aa;
       myu11(i,j)=myu1+c*sin(z1+alfa)/(aa*sin(seita11(i,j)));
	   depth11(i,j)=depth1+(j-0.5)*Cw*sin(delta);
    end
end
for i=1:n7
    for j=1:n7
        seita11(i,j)= seita11(i,j)*180.d0/pi;
        myu11(i,j) = myu11(i,j)*180.d0/pi;
    end
end 
       

end


function [BarY,StdY,ellipangY,BarZ,StdZ,ellipangZ] = ...
          ellipseAngleCompute(xyz,nFrame,yScore,zScore)

xx        = zeros(1,nFrame);
yy        = zeros(1,nFrame);
xy        = zeros(1,nFrame);
zz        = zeros(1,nFrame);
xz        = zeros(1,nFrame);

for k = 1:nFrame
   xx(k) = sum((xyz(1,:,k).*xyz(1,:,k)),2);
   yy(k) = sum((xyz(2,:,k).*xyz(2,:,k)),2);
   xy(k) = sum((xyz(1,:,k).*xyz(2,:,k)),2);
   zz(k) = sum((xyz(3,:,k).*xyz(3,:,k)),2);
   xz(k) = sum((xyz(1,:,k).*xyz(3,:,k)),2);
end

ellipangY = 0.5*atan(2*(xy./(xx-yy)))*180/pi;

BarY      = sum(yScore.*ellipangY);

StdY      = sqrt(sum(yScore.*(ellipangY-BarY).^2));

ellipangZ = 0.5*atan(2*(xz./(xx-zz)))*180/pi;

BarZ      = sum(zScore.*ellipangZ);

StdZ      = sqrt(sum(zScore.*(ellipangZ-BarZ).^2));

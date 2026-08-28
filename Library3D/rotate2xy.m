function [x,y] = rotate2xy(X,Y)

XY = mean(X.*Y)-mean(X)*mean(Y);
XX = var(X);
YY = var(Y);

if XX ~= YY
   th = atan(2*XY/(XX-YY))/2;
   x  =  cos(th)*X+sin(th)*Y;
   y  = -sin(th)*X+cos(th)*Y;
else
   x = X;
   y = Y;
end
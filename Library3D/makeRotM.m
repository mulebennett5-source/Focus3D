function [M,Minv] = makeRotM(theta,omega,omegadot,phi,phidot,phidotdot,approximation)
%
%                    NewGetacc routine
%
% Generate matrix that converts azimuth and tilt angles and their derivatives
% from x-y-z values to r, rdot, rdotdot
%

% M(m,1) - Coefficient of X0
% M(m,1) - Coefficient of Y0
% M(m,1) - Coefficient of Z0
%
% m = 1  - Range
% m = 2  - R-dot
% m = 3  - R-dot-dot

M      = zeros(3,3);

if     approximation == 0
   ct = cos(theta);
   st = sin(theta);
elseif approximation == 1
   ct = 1;
   st = theta;
end

cp     = cos(phi);
sp     = sin(phi);

% Coefficients for computing r from the angles
M(1,1) =  ct*cp;
M(1,2) = -ct*sp;
M(1,3) = -st;

% Coefficients for computing rdot from the angles
M(2,1) = -st*cp*omega-ct*sp*phidot;
M(2,2) =  st*sp*omega-ct*cp*phidot;
M(2,3) = -ct*omega;

% Coefficients for computing rdotdot from the angles
M(3,1) = -ct*cp*(omega^2+phidot^2)+2*st*sp*omega*phidot-st*cp*omegadot-ct*sp*phidotdot;
M(3,2) =  ct*sp*(omega^2+phidot^2)+2*st*cp*omega*phidot+st*sp*omegadot-ct*cp*phidotdot;
M(3,3) =  st*omega^2-ct*omegadot;

% Also compute the inverse
Minv   = M^-1;

function [P,Q] = PQ(phi0_User,bsq,hsq)
% Azimuth and tilt weight functions, with first-order thin ship approximation terms
P = 1-bsq;
Q = 1+bsq*tan(phi0_User)^2-hsq/cos(phi0_User)^2;
   
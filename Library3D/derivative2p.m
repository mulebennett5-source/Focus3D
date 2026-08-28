function [omega,omegadot] = derivative2p(theta,dt,wavePeriod)

M           = numel(theta);

% Compute estimated first and second derivatives, incorporating smoothing

theta       = c1smooth(theta,2);

% Taper width for edges
ntaper      = 4;

%-------------------------------------------------------------------------------
%
% Estimate first derivative using 2-point centered finite difference
%
omega       = zeros(1,M);
for k = 2:M-1
   omega(k) = (theta(k+1)-theta(k-1))/(2*dt);
end

% Use extrapolation to get the end values
omega(1)    = 2*((theta(2)-theta(1))/dt)  -0.5*((theta(3)-theta(1))/dt);
omega(M)    = 2*((theta(M)-theta(M-1))/dt)-0.5*((theta(M)-theta(M-2))/dt);

% Smooth
if wavePeriod > 0
   osmooth = 4;
   amplify = 1/filter3pt(1/wavePeriod,dt,2*osmooth);
   meanOmg  = mean(omega);
   omega    = c1smooth_taper(omega,osmooth,ntaper,amplify);
   omega    = omega-mean(omega)+meanOmg;
end

%-------------------------------------------------------------------------------
%
% Estimate second derivative using 3-point centered finite difference
%
omegadot    = zeros(1,M);
for k = 2:M-1
   omegadot(k) = (omega(k+1)-omega(k-1))/(2*dt);
end

% Use extrapolation to get the end values
omegadot(1) = 2*omegadot(2)-omegadot(3);
omegadot(M) = 2*omegadot(M-1)-omegadot(M-2);

% Smooth
if wavePeriod > 0
   asmooth  = 8;
   amplify  = 1/filter3pt(1/wavePeriod,dt,2*asmooth);
   meanOmgD = mean(omegadot);
   omegadot = c1smooth_taper(omegadot,asmooth,ntaper,amplify);
   omegadot = omegadot-mean(omegadot)+meanOmgD;
end

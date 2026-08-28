function [theta,omega,omegadot,phi,phidot,phidotdot] = perfect(t,perf)
%
%                    NewGetacc routine
%
% Generate azimuth and tilt angles and their derivatives for a perfect
% system defined by the parameters of the structure perf and a set of times
%

%-------------------------------------------------------------------------------------

wphi      = 2*pi/perf.period_y;                          %  Yaw radian frequency

amp_y     = perf.amp_y;

T         = t-mean(t);

phi       = perf.phi0+perf.phidot0*T-amp_y*cos(wphi*t);  %  Yaw angle versus time
phidot    = perf.phidot0+amp_y*wphi*sin(wphi*t);         %  Yaw rate
phidotdot = amp_y*wphi^2*cos(wphi*t);                    %  Yaw second derivative

%-------------------------------------------------------------------------------------

w         = 2*pi/perf.period_p;                          %  Tilt radian frequency

theta     = perf.theta0-perf.amp*    cos(w*t);           %  Tilt angle
omega     =             perf.amp*w*  sin(w*t);           %  Tilt rotation rate
omegadot  =             perf.amp*w^2*cos(w*t);           %  Tilt second derivative

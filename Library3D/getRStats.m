function [r,rdot,rdotdot,perf] = getRStats(perf,t,targOffset0,nPulse,lambda2,pri,do_xyz)
   
%% Get target positions and rcs and angular motion

nTarg               = size(targOffset0,2);

sYaw.z              = perf.phi0-0.5*perf.endtime*perf.phidot0;  % Initial yaw
sPitch.z            = 0;                                        % Initial pitch
sRoll.z             = 0;                                        % Initial roll

sYaw.r              = perf.phidot0;
sPitch.r            = 0;
sRoll.r             = 0;

sYaw.ac             = 0;
sPitch.ac           = 0;
sRoll.ac            = 0;

sYaw.a              = -perf.amp_y;
sYaw.w              = 1/perf.period_y;
sYaw.t              = 0;

sPitch.a            = -perf.amp_p;
sPitch.w            = 1/perf.period_p;
sPitch.t            = 0;

sRoll.a             = -perf.amp_r;
sRoll.w             = 1/perf.period_r;
sRoll.t             = 0;

%% Calculate target absolute positions
UpSamp              = 20;
nPulseUp            = UpSamp*nPulse;
priUp               = pri/UpSamp;

time                = t(1)+((-1:nPulseUp-2))*priUp;
timesq              = time.^2;
dtime               = priUp;

% Yaw pitch and roll for each pulse
yaw                 = sYaw.z   + sYaw.r   * time + 0.5 * sYaw.ac   * timesq;
pitch               = sPitch.z + sPitch.r * time + 0.5 * sPitch.ac * timesq;
roll                = sRoll.z  + sRoll.r  * time + 0.5 * sRoll.ac  * timesq;

yaw                 = yaw   + sYaw.a   * cos(2 * pi * sYaw.w   * (time-sYaw.t)); 
pitch               = pitch + sPitch.a * cos(2 * pi * sPitch.w * (time-sPitch.t));           
roll                = roll  + sRoll.a  * cos(2 * pi * sRoll.w  * (time-sRoll.t));            

phi                 = yaw;
tilt                = perf.theta0+cos(phi).*pitch+sin(phi).*roll;

if do_xyz
   
   % Rotate the offsets about the centroid
   r                   = zeros(nTarg,nPulseUp);
   M                   = zeros(3,1);
   for iPulse = 1:nPulseUp

      cp   = cos(phi(iPulse));
      sp   = sin(phi(iPulse));
      ct   = cos(tilt(iPulse));
      st   = sin(tilt(iPulse));

      M(1) =  ct*cp;
      M(2) = -ct*sp;
      M(3) = -st;

      for k = 1:nTarg
         r(k,iPulse) = sum(targOffset0(:,k).*M);
      end

   end

   rdot                = zeros(nTarg,nPulseUp);
   rdotdot             = zeros(nTarg,nPulseUp);

   % Derivatives for interior points
   for iPulse = 2:nPulseUp-1
      rdot(:,iPulse)      = (r(:,iPulse+1)-r(:,iPulse-1))/(2*dtime);
      rdotdot(:,iPulse)   = (r(:,iPulse+1)+r(:,iPulse-1)-2*r(:,iPulse))/(dtime^2);
   end

   % Derivatives for end points
   rdot(:,1)             = rdot(:,2);
   rdotdot(:,1)          = rdotdot(:,2);
   rdot(:,nPulseUp)      = rdot(:,nPulseUp-1);
   rdotdot(:,nPulseUp)   = rdotdot(:,nPulseUp-1);

   rdot                  = rdot/lambda2;
   rdotdot               = rdotdot/lambda2;

   r                     = r(:,2:UpSamp:end);
   rdot                  = rdot(:,2:UpSamp:end);
   rdotdot               = rdotdot(:,2:UpSamp:end);

else
   
   r                     = [];
   rdot                  = [];
   rdotdot               = [];

end

phidot                = zeros(1,nPulseUp);
phidotdot             = zeros(1,nPulseUp);
omega                 = zeros(1,nPulseUp);
omegadot              = zeros(1,nPulseUp);

% Derivatives for interior points
for iPulse = 2:nPulseUp-1
   phidot(iPulse)      = (phi(iPulse+1)-phi(iPulse-1))/(2*dtime);
   phidotdot(iPulse)   = (phi(iPulse+1)+phi(iPulse-1)-2*phi(iPulse))/(dtime^2);
   omega(iPulse)       = (tilt(iPulse+1)-tilt(iPulse-1))/(2*dtime);
   omegadot(iPulse)    = (tilt(iPulse+1)+tilt(iPulse-1)-2*tilt(iPulse))/(dtime^2);
end

omega(1)              = omega(2);
omegadot(1)           = omegadot(2);
omega(nPulseUp)       = omega(nPulseUp-1);
omegadot(nPulseUp)    = omegadot(nPulseUp-1);

phidot(:,1)           = phidot(:,2);
phidotdot(:,1)        = phidotdot(:,2);
phidot(:,nPulseUp)    = phidot(:,nPulseUp-1);
phidotdot(:,nPulseUp) = phidotdot(:,nPulseUp-1);

perf.time             = time(2:UpSamp:end);
perf.phip             = phi(2:UpSamp:end);
perf.phidotp          = phidot(2:UpSamp:end);
perf.phidotdotp       = phidotdot(2:UpSamp:end);
perf.thetap           = tilt(2:UpSamp:end);
perf.omegap           = omega(2:UpSamp:end);
perf.omegadotp        = omegadot(2:UpSamp:end);

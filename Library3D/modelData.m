function [S,fs,as,fsc,asc,nedit1,bsq] = modelData(rs,fs,as,phi,phidot,phidotdot,xyztrue, ...
                                                  nFrame,N,time,lambda2,bsq,hsq,perf,nedit1)

%-----------------------------------------------------------------------------------------

% Ideal parameters for simulation tests
if ~isempty(xyztrue); [thetap,omegap,~,phip,phidotp,~] = perfect(time,perf); end

% Plot array
S       = zeros(14,nFrame);
%
%  Index    Value
%
%    1      AR covariance for raw data
%    2      AR covariance, corrected for azimuth
%    3      RF covariance for raw data
%    4      RF covariance, corrected for azimuth
%    5      Perfect: RF covariance, corrected for azimuth
%    6      RR - Variance for range
%    7      FF - Variance for Doppler
%    8      Fc - Variance for Doppler, centerline-corrected for azimuth
%    9      FC - Variance for Doppler, fully corrected for azimuth
%   10      OS - Estimate for tilt-rate squared
%   11      AA - Variance for acceleration
%   12      AC - Variance for acceleration, corrected for azimuth
%   13      SS - Skewness for Doppler
%   14      SC - Skewness for Doppler, corrected for azimuth

%   All values for Doppler and acceleration have been multiplied by lambda/2 to convert
%   Doppler from Hertz to m/s and acceleration from Hz/s to m/s^2

%-----------------------------------------------------------------------------------------

fsc     = fs;
asc     = as;

for kFrame = 1:nFrame
    
   m             = 1:N(kFrame);
        
   r             = rs(m,kFrame);
   f             = fs(m,kFrame)*lambda2;
   a             = as(m,kFrame)*lambda2;
    
%-----------------------------------------------------------------------------------------
   
   % Doppler correction due to centerline rotation, with limit of about
   % +/- 70 degrees
   
   tanphi        = max(-2.75,min(2.75,tan(phi(kFrame))));
   
   ycor          = 1-bsq*(1+tanphi^2);  % Notes of June 24, 2015
   
   fc            = f+phidot(kFrame)*r*ycor*tanphi;
    
   aa            = phidot(kFrame)/cos(phi(kFrame));
   ac            = a + r*ycor*(aa^2+phidotdot(kFrame)*tanphi) + f*ycor*phidot(kFrame)*tanphi;
                  
   fsc(m,kFrame) = fc;
   asc(m,kFrame) = ac;

   stdfc         = std(fc);
   medfc         = median(fc);
   medac         = median(ac);
   for k = 1:N(kFrame)
      if abs(fc(k)-medfc) > 5*stdfc
         fs(k,kFrame)  = medfc-phidot(kFrame)*r(k)*ycor*tanphi;
         fsc(k,kFrame) = medfc;
         asc(k,kFrame) = medac;
         nedit1        = nedit1+1;
      end
   end
      
   %--------------------------------------------------------------------------------------
    
   RR            = mean(r.*r)  -mean(r)^2;
   FF            = mean(f.*f)  -mean(f)^2;
   FC            = mean(fc.*fc)-mean(fc)^2;
   AA            = mean(a.*a)  -mean(a)^2;
   AC            = mean(ac.*ac)-mean(ac)^2;
 
   S(6,kFrame)   = RR;
   S(7,kFrame)   = FF;
   S(8,kFrame)   = FC;
   S(11,kFrame)  = AA;
   S(12,kFrame)  = AC;
   S(13,kFrame)  = skewness(f);
   S(14,kFrame)  = skewness(fc);
   
   % Range-Acceleration covariance
   S(1,kFrame)   = mean(a.*r) -mean(a) *mean(r);
   S(2,kFrame)   = mean(ac.*r)-mean(ac)*mean(r);
   
   % Range-Velocity covariance
   S(3,kFrame)   = mean(r.*f) -mean(r)*mean(f);
   S(4,kFrame)   = mean(r.*fc)-mean(r)*mean(fc);
   
   if ~isempty(xyztrue)
      
      % Exact formula for Doppler correction, with assumed knowledge of the
      % scatterer locations (perfect simulated cases only)
      
      cp          = cos(phip(kFrame));
      sp          = sin(phip(kFrame));
      ct          = cos(thetap(kFrame));
      st          = sin(thetap(kFrame));
      
      % Doppler for perfect case
      fperf       = xyztrue(1,m)'.*(-st*cp*omegap(kFrame)-ct*sp*phidotp(kFrame))+ ...
                    xyztrue(2,m)'.*( st*sp*omegap(kFrame)-ct*cp*phidotp(kFrame))- ...
                    xyztrue(3,m)'.*ct*omegap(kFrame);
      
      % Centerline correction
      fp          = fperf+phidotp(kFrame)*(sp*xyztrue(1,m)'+cp*xyztrue(2,m)');
      
      S(5,kFrame) = mean(r.*fp)-mean(r)*mean(fp);
   
   end

end

% Iterate to get improved estimate of bsq, the ratio of Y to X variance
for iter = 1:2
   
   rfact  = S(6,:)'./((1+bsq*tan(phi).^2).*(cos(phi).^2));

   Y0cor  = rfact.*(phidot./cos(phi)).^2;

   bsqest = S(8,:)'./Y0cor;

   bsq    = min(bsqest);

end

rfact   = S(6,:)'./((1+bsq*tan(phi).^2).*(cos(phi).^2));

S(9,:)  = S(8,:)'-bsq*rfact.*(phidot./cos(phi)).^2;  % Fully azimuth-corrected Doppler variance

S(10,:) = S(9,:)'./rfact/hsq;                        % Omega-squared

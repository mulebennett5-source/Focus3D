function [phi,phidot,phidotdot,theta,omega,omegadot, ...
          bsqU,hsqU,wavePeriod_u]                    = decodeAB(CovRF_data,D_data,time,wavePeriod_0,phip,    ...
                                                                phi0_User,thetap,theta0_User,omegap,phidotp, ...
                                                                Skew,dopVar,bsqin,hsqin,CovRF_raw)

%---------------------------------------------------------------------------------------------------
%---------------------------------------------------------------------------------------------------

% Routine parameters
dtbar = mean(diff(time));

M     = numel(time);

% Define basic functions under the assumption that the default (initial)
% values of bsq and hsq are close to accurate
[P,Q] = PQ(phi0_User,bsqin,hsqin);
      
%---------------------------------------------------------------------------------------------------
%---------------------------------------------------------------------------------------------------

% Search over wave period [+/-20% from the input estimate]
D_scoreMin                  = -1;

for iwp = -10:10
   
   wavePeriod_t             = wavePeriod_0*(1+0.02*iwp);

   %---------------------------------------------------------------------------------------------------
   %---------------------------------------------------------------------------------------------------

   % Separate CovRF_tan into the mean, first harmonic and second harmonic
   [~,Adot,Bdot,phi_M,~,~]  = covRF2phi(time,phi0_User,P,-CovRF_data,wavePeriod_t,false);

   %---------------------------------------------------------------------------------------------------
   %---------------------------------------------------------------------------------------------------

   if ~isempty(Skew)
      
      % Filter at wave period
      SyncS = chapeau(Skew,wavePeriod_t,time,dtbar, ...
                      round(M*dtbar/wavePeriod_t),[],0);
      [~,G] = processDeriv(SyncS,time,0);
      SyncS = -G.*SyncS;
      SyncS = (SyncS-mean(SyncS))/std(SyncS);
      
   else
      
      SyncS = [];
      
   end

   if ~isempty(dopVar)
      
      SyncD     = -dopVar;
      
      % Filter at half-period
      SyncD     = chapeau(SyncD,wavePeriod_t/2,time,dtbar, ...
                          round(M*dtbar/wavePeriod_t),[],0);
      [~,SyncD] = processDeriv(SyncD,time,0);
      SyncD     = (SyncD-mean(SyncD))/std(SyncD);
   
   else
      
      SyncD     = [];
      
   end
   
   % Choose the average of the two sync functions - but compare both in the plot
   Sync                     = (SyncS+SyncD)/2;

   %---------------------------------------------------------------------------------------------------
   %---------------------------------------------------------------------------------------------------

   %             Apply N-window Chapeau bandpass filter with sync

   wavePeriod_uc            = min(wavePeriod_t,M*dtbar/4);
   [BdotUse,~]              = chapeau(Bdot,wavePeriod_t/2,time,dtbar, ...
                                      round(M*dtbar/wavePeriod_uc),Sync,0);

   %---------------------------------------------------------------------------------------------------
   %---------------------------------------------------------------------------------------------------

   % Integrate Bdot in time to get first guess of B
   [Bi,~]                   = processDeriv(BdotUse,time,0);

   % Use the integration constant to make it positive - B is the sum of two squares
   if min(Bi) < 0; Bi = Bi-min(Bi); end

   %---------------------------------------------------------------------------------------------------
   %---------------------------------------------------------------------------------------------------

   % Initialize A by integrating Adot in time, ignoring the time mean
   [A,~]                    = processDeriv(Adot,time,0);

   %---------------------------------------------------------------------------------------------------
   %---------------------------------------------------------------------------------------------------

   % Compute the A-squared term and modify B by adding a low frequency component so
   % that b^2-4*a*c > 0 in the quadratic solver
   AsqFactor                = 0.5./(P*cos(phi0_User)^2*tan(phi_M).^2+Q*sin(theta0_User)^2);
   Asq                      = AsqFactor.*(A.^2);
   [B]                      = processSq(Bi-Asq,time,wavePeriod_t);
   B                        = B+Asq;

   %---------------------------------------------------------------------------------------------------
   %---------------------------------------------------------------------------------------------------

   % Solve the quadratic equation to get [g,h]
   [g,h]                    = quadAB(A,B,phi_M,phi0_User,theta0_User, ...
                                     time,P,Q,Skew);

   %---------------------------------------------------------------------------------------------------
   %---------------------------------------------------------------------------------------------------

   % Multiply by cosines and add in slowly varying parts to get phi and theta
   phi                      = phi_M      +g*cos(phi0_User);
   theta                    = theta0_User+h*cos(theta0_User);

   % Compute the derivatives of phi and theta using a smoothing process
   [phidot,phidotdot]       = derivative2p(phi,dtbar,wavePeriod_t);
   [omega,omegadot]         = derivative2p(theta,dtbar,wavePeriod_t);

   % Store the first version for later diagnostic plots
   first.phi                = phi;
   first.phidot             = phidot;
   first.phidotdot          = phidotdot;
   first.theta              = theta;
   first.omega              = omega;
   first.omegadot           = omegadot;
   %---------------------------------------------------------------------------------------------------
   %---------------------------------------------------------------------------------------------------

   % Adjust the answer to agree with D, the difference between the raw values
   % of the Doppler variance and the square of the range-Doppler covariance

   % Save the sign of phi and the mean value of phidot to use in the solution
   signphi0                 = sign(mean(phi));

   % Save the low frequency parts - these will not be adjusted
   phidot0                  = lpfTaper(phidot,dtbar,1/(2*wavePeriod_t),0);
   omega0                   = lpfTaper(omega,dtbar,1/(2*wavePeriod_t),0);

   % First guess of bsq, hsq
   bsqU                     = bsqin;
   hsqU                     = hsqin;
   
   % Use the initial values of the angles to compute D-factors (i.e., other
   % than the bsq, hsq multipliers)
   [D_bsq,D_hsq, ...
             dD_bsq,dD_hsq] = D_bh(theta,omega,phi,phidot);
   
   % Iterate twice to get the adjustments for bsq and hsq and the time-dependent
   % factor. In general the first pass corrects the values of bsq, hsq and the
   % second pass uses D_ratio to adjust the angle derivatives.
   for iter = 1:2

      % D from the angles
      D_out               = bsqU*D_bsq+hsqU*D_hsq;
            
      % Estimate the corrections needed to make the data and answers agree
      [D_ratio,bh_adjust] = D_Ratio_Calc(D_out,D_data,3);

      % Correct the mean squares
      bsqU                = bsqU*bh_adjust;
      hsqU                = hsqU*bh_adjust;

   end
   
   D_ratioOmega             = D_ratio;
   D_ratioPhidot            = D_ratio;
   
   %---------------------------------------------------------------------------------------------

   % Time-dependent correction for tilt angle
   omega                    = omega0+(omega-omega0).*D_ratioOmega;

   omega                    = lpfTaper(omega,dtbar,1.35/wavePeriod_t,0);

   [theta,~]                = processDeriv(omega,time,theta0_User);

   % Remove low frequency from theta and recompute the derivatives
   theta                    = theta-lpfTaper(theta,dtbar,1/(2*wavePeriod_t),0);
   theta                    = theta+theta0_User;
   [omega,omegadot]         = derivative2p(theta,dtbar,wavePeriod_t);

   %---------------------------------------------------------------------------------------------

   % Time-dependent correction for aspect angle
   phidot                   = phidot0+(phidot-phidot0).*D_ratioPhidot;

   phidot                   = lpfTaper(phidot,dtbar,1.35/wavePeriod_t,0);
   
   [phi,phidotdot]          = processDeriv(phidot,time,signphi0*phi0_User);

   %---------------------------------------------------------------------------------------------

   % Recompute D from the new angles
   [D_bsq,D_hsq,~,~]        = D_bh(theta,omega,phi,phidot);
   D_out                    = bsqU*D_bsq+hsqU*D_hsq;
            
   %---------------------------------------------------------------------------------------------
   %---------------------------------------------------------------------------------------------

   % Score for this value of wave period
   D_score                  = std(D_data-D_out)/std(D_data);

   if D_score < D_scoreMin || D_scoreMin < 0  % Check for new error minimum
      
      % Store parameters for best score
      iwpMin           = iwp;
      D_scoreMin       = D_score;
      wavePeriod_u     = wavePeriod_t;
      best.first       = first;
      best.Bdot        = Bdot;
      best.Sync        = Sync;
      best.BdotUse     = BdotUse;
      best.g           = g;
      best.h           = h;
      best.A           = A;
      best.B           = B;
      best.phi         = phi;
      best.phidot      = phidot;
      best.phidotdot   = phidotdot;
      best.theta       = theta;
      best.omega       = omega;
      best.omegadot    = omegadot;
      best.phi_M       = phi_M;
      best.bsqU        = bsqU;
      best.hsqU        = hsqU;
      best.D_out       = D_out;
      best.D_ratio     = D_ratio;
   
   end  % New error minimum found

end     % Loop over wave period

%------------------------------------------------------------------------------------------------
%------------------------------------------------------------------------------------------------
%
% Recall parameters for best score
first                       = best.first;
Bdot                        = best.Bdot;
Sync                        = best.Sync;
BdotUse                     = best.BdotUse;
g                           = best.g;
h                           = best.h;
A                           = best.A;
B                           = best.B;
phi                         = best.phi;
phidot                      = best.phidot;
phidotdot                   = best.phidotdot;
theta                       = best.theta;
omega                       = best.omega;
omegadot                    = best.omegadot;
phi_M                       = best.phi_M;
bsqU                        = best.bsqU;
hsqU                        = best.hsqU;
D_out                       = best.D_out;
D_ratio                     = best.D_ratio;

%------------------------------------------------------------------------------------------------
%------------------------------------------------------------------------------------------------
%
% Modify the aspect angle to remove the remainder of the difference in the
% RF covariance

[P,Q]                       = PQ(phi0_User,bsqU,hsqU);

denom0                      = 1+bsqU*tan(phi0_User)^2+hsqU*(tan(theta0_User)/cos(phi0_User))^2;

CovRF_data                  = denom0*CovRF_raw;

[phi_C,~]                   = iteratePhi(phi0_User,-CovRF_data-Q*tan(theta).*omega,dtbar,P);
if mean(phi.*phi_C) < 0; phi_C = -phi_C; end

% Only apply the correction if it is not too far from the original solution
dphi                        = 2*sqrt(mean((phi_C-phi).^2))/std(phi); 
if dphi < 1

   phi                = (1-dphi)*phi_C+dphi*phi;
   [phidot,phidotdot] = derivative2p(phi,dtbar,wavePeriod_u);

end

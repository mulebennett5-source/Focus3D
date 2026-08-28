function [phi_M,scores] = iteratePhi(phi0_User,CRFbar,dtbar,P)

%-----------------------------------------------------------------------------------
%
% Aspect angle - nonlinear approximation
%
M           = numel(CRFbar);

phiTmp      = zeros(1,M);

% Small angle to block out divide by tan(phi) = 0
phimin      = 0.01;

score       = -1;

klag        = max(4,round(M/50));  % Pulses in time delay smoother
delta       = 1/klag;              % Time delay weight
   
% Find the first zero of the RHS = tan(phi).*phidot
kCRFZero    = 0;
for k = 2:M
   if CRFbar(k-1)*CRFbar(k) < 0
      kCRFZero = k;
      break
   end
end

iMax        = 1000;                % Number of start phases to search

scores      = zeros(5,iMax);       % Initialize the score array

mmax        = 1;

dtbar_m     = dtbar/mmax;

for iter = 1:iMax
   
   % Maximum initial angle = 180/2.1 = 85.71 degrees, increment = 85.71/iMax
   phiTmp(1)      = (pi/2.1)*(iter/iMax);
   
   % First element of the score is the starting phase
   scores(1,iter) = phiTmp(1)*180/pi;   
   
   Phi0Penalty    = 0.001/2; % Squared score = -66 dB if no points are selected
   dPhiPenalty    = 0.001;   % Squared score = -60 dB if no points are selected
   
   kPhiZero       = 0;
   kdPhiZero      = 0;
   delphiTot      = 0;
   
   % Integrate in time to get the other time values
   for k = 2:M 
   
      RHS       = (CRFbar(k-1)+CRFbar(k))/2/P;
   
      delphi_m  = 0;

      for m = 1:mmax

         tanphi   = tan(phiTmp(k-1)+delphi_m);

         if tanphi > 0; tanphi = max( phimin,tanphi); end
         if tanphi < 0; tanphi = min(-phimin,tanphi); end

         delphi_m = delphi_m+dtbar_m*RHS/tanphi;

      end

      if k <= klag
         delphiTot = delphiTot+delphi_m;
         delphiUse = delphiTot/(k-1);
      else
         delphiUse = delphiUse*(1-delta)+delta*delphi_m;
      end

      if abs(tanphi) < 20*phimin
         dweight = 1-abs(tanphi)/(20*phimin);
      else
         dweight = 0;
      end

      phiTmp(k) = phiTmp(k-1)+(1-dweight)*delphi_m+dweight*delphiUse;
   
      % Compute a penalty due to a zero in phi displaced from the zero of tan(phi).*phidot
      if phiTmp(k-1)*phiTmp(k) < 0 && kPhiZero == 0
         
         kPhiZero    = k;
      
         Phi0Penalty = (phiTmp(k)-phiTmp(k-1))*(kPhiZero-kCRFZero);
      
      end
      
   end  % Time values for this choice of phi(1)
   
   % Compute a penalty for having a zero in the derivative displaced from the zero
   % in tan(phi).*phidot
   for k = 2:M-1
      
      if (phiTmp(k-1)-phiTmp(k))*(phiTmp(k)-phiTmp(k+1)) < 0 && kdPhiZero == 0
         
         kdPhiZero   = k;
      
         dPhiPenalty = 0.1*std(phiTmp)*abs(kdPhiZero-kCRFZero);
      
      end
            
   end

   % fprintf(1,'Difference in phi: %10i %10.6f\n',iter,mean(phiTmp)-phi0_User);

   scoreMean      = min(abs(mean(phiTmp)-phi0_User),abs(mean(phiTmp)+phi0_User));
   
   scoreNew       = scoreMean^2+Phi0Penalty^2+dPhiPenalty^2;
   
   scores(2,iter) = scoreMean^2;     % Penalty for wrong mean phase
   scores(3,iter) = Phi0Penalty^2;   % Penalty for difference between phase zero and RHS zero
   scores(4,iter) = dPhiPenalty^2;   % Penalty for difference between derivative zero and RHS zero
   scores(5,iter) = scoreNew;        % Total penalty
   
   if scoreNew < score || score < 0
      score = scoreNew;
      phi_M = phiTmp;
   end
   
end

phi_M       = phi_M-mean(phi_M)+phi0_User;

%--------------------------------------------------------------------------
%--------------------------------------------------------------------------

% % Final cleanup - higher accuracy integration at the selected start angle
% 
% phiTmp      = zeros(1,M);
% 
% [~,kscore]  = min(scores(5,:));
% 
% phiTmp(1)   = scores(1,kscore)*pi/180;
% 
% % Integrate in time to get the other time values
% 
% mmax        = 10;
%    
% dtbar_m     = dtbar/mmax;
%    
% phimin      = 0.01;
% 
% delphiTot   = 0;
% 
% for k = 2:M 
% 
%    RHS       = (CRFbar(k-1)+CRFbar(k))/2/P;
%    
%    delphi_m  = 0;
%    
%    for m = 1:mmax
%       
%       tanphi   = tan(phiTmp(k-1)+delphi_m);
%    
%       if tanphi > 0; tanphi = max( phimin,tanphi); end
%       if tanphi < 0; tanphi = min(-phimin,tanphi); end
% 
%       delphi_m = delphi_m+dtbar_m*RHS/tanphi;
% 
%    end
% 
%    if k <= klag
%       delphiTot = delphiTot+delphi_m;
%       delphiUse = delphiTot/(k-1);
%    else
%       delphiUse = delphiUse*(1-delta)+delta*delphi_m;
%    end
%       
%    if abs(tanphi) < 20*phimin
%       dweight = 1-abs(tanphi)/(20*phimin);
%    else
%       dweight = 0;
%    end
%    
%    phiTmp(k) = phiTmp(k-1)+(1-dweight)*delphi_m+dweight*delphiUse;
%    
% end  % Time values for this choice of phi(1)
% 
% % Substitute into the return value, corrected to the mean value
% phi_M       = phiTmp-mean(phiTmp)+phi0_User;

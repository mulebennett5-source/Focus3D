function [CRFbar,Adot0,Bdot0,phi_M,phi_A,phi_Max] = covRF2phi(time,phi0,P,CovRF_tan,wavePeriod_p,doplots)

fcut                = 1.75/wavePeriod_p; % Cutoff frequency for low-pass filter

dtbar               = mean(diff(time));  % Mean time difference

%-----------------------------------------------------------------------------------
%
% Get the lowest frequencies for the part of the covariance assigned to phi-only
CRFbar              = lpfTaper(CovRF_tan,dtbar,fcut/3,0);

%
%-----------------------------------------------------------------------------------

% Low pass filter with trend removal and frequency taper for the A-component of the
% covariance
Adot0               = lpfTaper(CovRF_tan-CRFbar,dtbar,fcut,0);

% Residual is the B-component of the covariance
Bdot0               = CovRF_tan-CRFbar-Adot0;

[phi_M,scoresM]     = iteratePhi(phi0,CRFbar,dtbar,P);

[phi_A,scoresA]     = iteratePhi(phi0,CRFbar+Adot0,dtbar,P);

[phi_Max,scoresMax] = iteratePhi(phi0,CovRF_tan,dtbar,P);

phi_M               = c1smooth(phi_M,4);


phi_A               = c1smooth(phi_A,4);


phi_Max             = c1smooth(phi_Max,4);

%-----------------------------------------------------------------------------------
%
if doplots

   fprintf(1,'\n Mean aspect angle, User Value:     %8.4f %8.4f\n',mean(phi_M)*180/pi,phi0*180/pi);
   fprintf(1,'\n Mean+A aspect angle, User Value:   %8.4f %8.4f\n',mean(phi_A)*180/pi,phi0*180/pi);
   fprintf(1,'\n Maximum aspect angle, User Value:  %8.4f %8.4f\n',mean(phi_Max)*180/pi,phi0*180/pi);

   figure(2001);clf
   plot(time,CovRF_tan,'b')
   hold on
   plot(time,CRFbar,'k')
   plot(time,Adot0,'r')
   plot(time,Bdot0,'g')
   legend('location','north')
   legend('CovRF\_tan','CRFbar','Adot0','Bdot0')
   grid on; axis tight; hold off

   figure(2002);clf
   plot(scoresM(1,:),log10(scoresM(2,:)))
   hold on
   plot(scoresM(1,:),log10(scoresM(3,:)))
   plot(scoresM(1,:),log10(scoresM(4,:)))
   plot(scoresM(1,:),log10(scoresM(5,:)))
   xlabel('Initial Aspect Angle (deg)')
   title ('Score for Aspect Angle')
   legend('location','south')
   legend('Mean Angle','RFZeroPenalty','dPhiPenalty','ScoreTotal')
   grid on; axis tight; hold off

   figure(2003);clf
   plot(time,phi_M*180/pi,'b')
   hold on
   plot(time,phi_A*180/pi,'r')
   plot(time,phi_Max*180/pi,'g')
   plot(time,(phi_A-phi_M-phi0_U)*180/pi,'--k')
   plot(time,(phi_Max-phi_M-phi0_U)*180/pi,'k')
   plot(time,(phi_Max-phi_A-phi0_U)*180/pi,'c')
   title ('Low-pass Model for Aspect Angle')
   legend('location','south')
   legend('Phi\_M','Phi\_A','Phi\_Max','Phi\_A-Phi\_M','Phi\_Max-Phi\_M','Phi\_Max-Phi\_A')
   grid on; axis tight; hold off

   [phidot,~] = derivative2p(phi_M,dtbar,-1);

   CRFerr     = tan(phi_M).*phidot-CRFbar/P;
   
   figure(2004);clf
   plot(time,CRFbar/P,'b')
   hold on
   plot(time,tan(phi_M).*phidot,'r')
   plot(time,CRFerr,'g')
   xlabel('Time (s)')
   ylabel('RF Covariance (1/s)')
   legend('location','south')
   legend('CRFbar','Output from phi\_M','Diff.')
   grid on; axis tight; hold off
   
   fprintf(1,'\n MS Diff for CRFbar %10.4f\n',sqrt(mean(CRFerr.^2)/mean(CRFbar.^2)));

end

function [theta,omega,omegadot, ...
          phi,phidot,phidotdot] = plotPerfectAngles(perf,time,theta,omega,omegadot,phi,phidot,phidotdot, ...
                                                    phi0_User,theta0_User,ifile,outfile,figType)

phip       = perf.phip;
phidotp    = perf.phidotp;
phidotdotp = perf.phidotdotp;
thetap     = perf.thetap;
omegap     = perf.omegap;
omegadotp  = perf.omegadotp;

%             Historical Checks

% Choose the correct sign for tilt parameters
% if sum((theta-theta0_User).*(thetap-theta0_User)) < 0
%    theta     = 2*theta0_User-theta;
%    omega     = -omega;
%    omegadot  = -omegadot;
% end
% 
% % Choose the correct sign for aspect angle parameters
% if sum((phi-phi0_User).*(phip-phi0_User)) < 0
%    phi       = 2*phi0_User-phi;
%    phidot    = -phidot;
%    phidotdot = -phidotdot;
% end
% 
% if sum(phidot.*phidotp) < 0
%    phi       = 2*phi0_User-phi;
%    phidot    = -phidot;
%    phidotdot = -phidotdot;
% end
       
fprintf(1,'\n Theta:      %9.6f %9.6f %9.6f %9.6f \n',  std(theta)    ,std(thetap)    ,std(theta-thetap),        std(theta-thetap)/std(thetap));
fprintf(1,  ' Omega:      %9.6f %9.6f %9.6f %9.6f \n',  std(omega)    ,std(omegap)    ,std(omega-omegap),        std(omega-omegap)/std(omegap));
fprintf(1,  ' Omegadot:   %9.6f %9.6f %9.6f %9.6f \n',  std(omegadot) ,std(omegadotp) ,std(omegadot-omegadotp),  std(omegadot-omegadotp)/std(omegadotp));
fprintf(1,  ' Phi:        %9.6f %9.6f %9.6f %9.6f \n'  ,std(phi)      ,std(phip)      ,std(phi-phip),            std(phi-phip)/std(phip));
fprintf(1,  ' PhiDot:     %9.6f %9.6f %9.6f %9.6f \n'  ,std(phidot)   ,std(phidotp)   ,std(phidot-phidotp),      std(phidot-phidotp)/std(phidotp));
fprintf(1,  ' PhiDotDot:  %9.6f %9.6f %9.6f %9.6f \n\n',std(phidotdot),std(phidotdotp),std(phidotdot-phidotdotp),std(phidotdot-phidotdotp)/std(phidotdotp));

if ~isempty(outfile)

   figure(61);clf
   plot(time,theta*180/pi,'b')
   hold on
   plot(time,thetap*180/pi,'r')
   plot(time,(theta-thetap)*180/pi,'g')
   xlabel('Time (s)')
   ylabel('Theta (deg)')
   legend('location','north')
   legend('Estimated','Truth','Error')
   title ('underscore_wanted','Interpreter','none')
   title ('Theta'); grid on; axis tight
   hold off
   saveas(gcf,[outfile '_theta'],figType)

   figure(62);clf
   plot(time,omega*180/pi,'b')
   hold on
   plot(time,omegap*180/pi,'r')
   plot(time,(omega-omegap)*180/pi,'g')
   legend('location','north')
   legend('Estimated','Truth','Error')
   xlabel('Time (s)')
   ylabel('Omega (deg/s)')
   title ('underscore_wanted','Interpreter','none')
   title ('Omega'); grid on; axis tight
   hold off
   saveas(gcf,[outfile '_omega'],figType)

   figure(63);clf
   plot(time,omegadot*180/pi,'b')
   hold on
   plot(time,omegadotp*180/pi,'r')
   plot(time,(omegadot-omegadotp)*180/pi,'g')
   legend('location','north')
   legend('Estimated','Truth','Error')
   xlabel('Time (s)')
   ylabel('Omegadot (deg/s/s)')
   title ('underscore_wanted','Interpreter','none')
   title ('Omegadot'); grid on; axis tight
   hold off
   saveas(gcf,[outfile '_thetadot'],figType)

   figure(64);clf
   plot(time,phi*180/pi,'b')
   hold on
   plot(time,phip*180/pi,'r')
   plot(time,(phi-phip)*180/pi,'g')
   legend('location','north')
   legend('Estimated','Truth','Error')
   xlabel('Time (s)')
   ylabel('Phi (deg)')
   title ('underscore_wanted','Interpreter','none')
   title ('Phi'); grid on; axis tight
   hold off
   saveas(gcf,[outfile '_phi'],figType)

   figure(65);clf
   plot(time,phidot*180/pi,'b')
   hold on
   plot(time,phidotp*180/pi,'r')
   plot(time,(phidot-phidotp)*180/pi,'g')
   legend('location','north')
   legend('Estimated','Truth','Error')
   xlabel('Time (s)')
   ylabel('PhiDot (deg/s)')
   title ('underscore_wanted','Interpreter','none')
   title ('PhiDot'); grid on; axis tight
   hold off
   saveas(gcf,[outfile '_phidot'],figType)

   figure(66);clf
   plot(time,phidotdot*180/pi,'b')
   hold on
   plot(time,phidotdotp*180/pi,'r')
   plot(time,(phidotdot-phidotdotp)*180/pi,'g')
   legend('location','north')
   legend('Estimated','Truth','Error')
   xlabel('Time (s)')
   ylabel('PhiDotDot (deg/s/s)')
   title ('underscore_wanted','Interpreter','none')
   title ('PhiDotDot'); grid on; axis tight
   hold off
   saveas(gcf,[outfile '_phidotdot'],figType)

   % Plot rotation rates

   figure(67);clf
   plot(time,omega*180/pi,'r')
   hold on
   plot(time,phidot*180/pi,'b')
   if perf.amp_p >= 0
      plot(time,omegap*180/pi,'g')
      plot(time,phidotp*180/pi,'--b')
      legend('location','northeast')
      legend('Estimated Tilt Rate','Estimated Yaw Rate','Exact Tilt Rate','Exact Yaw Rate')
   else
      legend('location','northeast')
      legend('Estimated Tilt Rate','Estimated Yaw Rate')
   end
   title ('underscore_wanted','Interpreter','none')
   title ([ifile ': Rotation Rates (deg/sec)'])
   xlabel('Time (s)')
   ylabel('Rotation Rate (Degrees/s)')
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_RotRatesVsPerfect'],figType)

   % Plot angles

   figure(68);clf
   plot(time,(180/pi)*phi,'b')
   hold on
   plot(time,(180/pi)*phip,'--b')
   plot(time,(180/pi)*theta,'r')
   plot(time,(180/pi)*thetap,'--r')
   xlabel('Time (s)')
   ylabel('Aspect and Tilt Angles (deg)')
   legend('location','north')
   legend('Est. Aspect Angle','True Aspect Angle','Est. Tilt Angle','True Tilt Angle')
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_AnglesVsPerfect'],figType)

end

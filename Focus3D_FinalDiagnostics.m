   %------------------------------------------------------------------------------------------------
   %------------------------------------------------------------------------------------------------
   
   % Two primary covariances, CovRF and CovFF

   figure(317);clf
   plot(time,CovRF_data,'b')
   hold on
   plot(time,CovRF_out,'r')
   plot(time,CovRF_data-CovRF_out,'g')
   xlabel('Time (s)')
   ylabel('Range-Doppler Covariance')
   title ('RF Consistency - Data, Out')
   legend('location','northeast')
   legend('CovRF\_data','CovRF\_out','Diff')
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_CovRF'],figType)
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_CovRF'],'fig')

   figure(318);clf
   plot(time,CovFF_data,'b')
   hold on
   plot(time,CovFF_out,'r')
   plot(time,CovFF_data-CovFF_out,'g')
   xlabel('Time (s)')
   ylabel('Doppler Variance')
   title ('FF Consistency - Data, Out')
   legend('location','northeast')
   legend('CovFF\_data','CovFF\_out','Diff.')
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_CovFF'],figType)
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_CovFF'],'fig')

   %------------------------------------------------------------------------------------------------
   %------------------------------------------------------------------------------------------------

   % Angles and their derivatives
    
   figure(319);clf
   plot(time,theta*180/pi,'b')
   title ('Tilt')
   legend('location','northeast')
   legend('Theta')
   xlabel('Time (s)')
   ylabel('Tilt (deg)')
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_theta'],figType)
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_Theta'],'fig')

   figure(320);clf
   plot(time,omega*180/pi,'b')
   title ('Tilt Rate')
   legend('location','northeast')
   legend('Omega')
   xlabel('Time (s)')
   ylabel('Tilt Rate (deg/s)')
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_omega'],figType)
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_Omega'],'fig')
   
   figure(321);clf
   plot(time,omegadot*180/pi,'b')
   title ('Tilt Acceleration')
   legend('location','northeast')
   legend('Omegadot')
   xlabel('Time (s)')
   ylabel('Tilt Acceleration (deg/s/s)')
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_omegadot'],figType)
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_Omegadot'],'fig')
   
   figure(322);clf
   plot(time,phi*180/pi,'b')
   title ('Aspect')
   legend('location','northeast')
   legend('Phi')
   xlabel('Time (s)')
   ylabel('Aspect (deg)')
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_phi'],figType)
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_Phi'],'fig')
   
   figure(323);clf
   plot(time,phidot*180/pi,'b')
   title ('Aspect Rate')
   legend('location','northeast')
   legend('Phidot')
   xlabel('Time (s)')
   ylabel('Aspect Rate (deg/s)')
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_phidot'],figType)
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_Phidot'],'fig')
   
   figure(324);clf
   plot(time,phidotdot*180/pi,'b')
   title ('Aspect Acceleration')
   legend('location','northeast')
   legend('Phidotdot')
   xlabel('Time (s)')
   ylabel('Aspect Acceleration (deg/s/s)')
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_phidotdot'],figType)
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_Phidotdot'],'fig')
   
   %------------------------------------------------------------------------------------------------

   % D = CovFF-CovRF^2
   
   % Version of D_out in the limit of small theta
   D_out_theta0       = bsqU*((1+sin(phi).^2)./cos(phi).^2).*phidot.^2 + ...
                        hsqU*(omega./cos(phi)).^2;
                     
   omegaSq0           = (1/hsqU)*cos(phi).^2.*(D_out_theta0 - ...
                                               bsqU*((1+sin(phi).^2)./cos(phi).^2).*phidot.^2);

   omegaSq            = (1/hsqU)*cos(phi).^2.*(D_data - ...
                                               bsqU*((1+sin(phi).^2)./cos(phi).^2).*phidot.^2);

   % Compute D_out from the algorithm in decodeAB
   [D_bsq,D_hsq,~,~]  = D_bh(theta,omega,phi,phidot);
   
   D_out              = bsqU*D_bsq+hsqU*D_hsq;
            
   % Check on the natural definition of D in terms of CovFF and CovRF - the
   % same as D_out
   D_out0             = CovFF_out-CovRF_out.^2;
   
   figure(325);clf
   plot(time,omega*180/pi,'g')
   hold on
   plot(time,sqrt(abs(omegaSq0))*180/pi,'b')
   plot(time,sqrt(abs(omegaSq))*180/pi,'r')
   title ('Tilt Rates - Estimated and Implied')
   legend('location','northeast')
   legend('Signed output','From D\_out\_theta0','From D\_data')
   xlabel('Time (s)')
   ylabel('Tilt Rate (deg/s)')
   grid on; axis tight; hold off
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_TiltRates'],'fig')
   
   figure(326);clf
   plot(time,D_data,'b')
   hold on
   plot(time,D_out,'r')
   plot(time,D_out0,'--k')
   plot(time,D_data-D_out,'g')
   xlabel('Time (s)')
   ylabel('Doppler Variance')
   title ('D Consistency - Data, Out')
   legend('location','north')
   legend('D\_data','D\_out','D\_out0','Diff.')
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_D'],figType)
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_D'],'fig')

   %------------------------------------------------------------------------------------------------
   
   % Test for analytical relation between RF Covariance and lower moments
   
   [CovRR_data_dot,~] = derivative2p(CovRR_data,dtbar,0);
   CovRF_MomentsData  = 0.5*CovRR_data_dot./CovRR_data;
   CovRF_MomDiffData  = c1smooth(CovRF_data-CovRF_MomentsData,0);
   
   figure(327);clf
   plot(time,CovRF_data,'b')
   hold on
   plot(time,CovRF_MomentsData,'r')
   plot(time,CovRF_MomDiffData,'g')
   xlabel('Time (s)')
   ylabel('CovRF')
   title ('RF Consistency with Other Moments - Data')
   legend('location','northeast')
   legend('CovRF\_data','CovRF\_Moments','Diff.')
   grid on; axis tight; hold off
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_CovRFvsMomentsData'],'fig')

   % Tests for analytical relation between RA Covariance and lower moments
   
   [CovRF_data_dot,~] = derivative2p(CovRF_data,dtbar,0);
   CovRA_MomentsData  = CovRF_data_dot-CovFF_data+2*CovRF_data.^2;  % CovRF_data_dot-D_data+CovRF_data.^2
   CovRA_MomDiffData  = c1smooth(CovRA_data-CovRA_MomentsData,0);
   
   figure(328);clf
   plot(time,CovRA_data,'b')
   hold on
   plot(time,CovRA_MomentsData,'r')
   plot(time,CovRA_MomDiffData,'g')
   xlabel('Time (s)')
   ylabel('CovRA')
   title ('RA Consistency with Other Moments - Data')
   legend('location','northeast')
   legend('CovRA\_data','CovRA\_MomentsData','Diff.')
   grid on; axis tight; hold off
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_CovRAvsMomentsData'],'fig')

   [CovRF_out_dot,~]  = derivative2p(CovRF_out,dtbar,0);
   CovRA_MomentsOut   = CovRF_out_dot-CovFF_out+2*CovRF_out.^2;  % CovRF_out_dot-D_out+CovRF_out.^2
   CovRA_MomDiffOut   = c1smooth(CovRA_out-CovRA_MomentsOut,0);
   
   figure(329);clf
   plot(time,CovRA_out,'b')
   hold on
   plot(time,CovRA_MomentsOut,'r')
   plot(time,CovRA_MomDiffOut,'g')
   xlabel('Time (s)')
   ylabel('CovRA')
   title ('RA Consistency with Other Moments - Output')
   legend('location','northeast')
   legend('CovRA\_out','CovRA\_MomentsOut','Diff.')
   grid on; axis tight; hold off
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_CovRAvsMomentsOut'],'fig')

   %------------------------------------------------------------------------------------------------
   %
   % CovRA - comparison of data and 3-D output
   %
   CovRA_dif          = c1smooth(CovRA_data-CovRA_out,0);
   
   figure(330);clf
   plot(time,CovRA_data,'b')
   hold on
   plot(time,rotsq,'r')
   plot(time,tantan,'--k')
   plot(time,tandot,'k')
   plot(time,CovRA_out,'c')
   plot(time,CovRA_dif,'g')
   xlabel('Time (s)')
   ylabel('RA Covariance Term')
   title ('RA Consistency and Details')
   legend('location','north')
   legend('CovRA\_data','RotSq','tantan','tandot','Total','Diff.')
   grid on; axis tight; hold off
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_CovRA'],'fig')
   
%    Plot for Ken Melendez
%    figure(330);clf
%    plot(time,CovRA_data,'b')
%    hold on
%    plot(time,rotsq,'r')
%    % plot(time,tantan,'--k')
%    plot(time,tandot,'k')
%    xlabel('Time (s)')
%    ylabel('RA Covariance Term')
%    title ('RA Consistency and Details')
%    legend('location','north')
%    legend('CovRA\_data','RotSq','tandot')
%    grid on; axis tight; hold off
%    % saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_CovRA'],'fig')

   CovRA_dif          = c1smooth(CovRA_data-CovRA_out,0);

   figure(331);clf
   plot(time,CovRA_data,'b')
   hold on
   plot(time,CovRA_bh0,'r')
   plot(time,CovRA_dif,'g')
   xlabel('Time (s)')
   ylabel('RA Covariance Term')
   title ('RA Consistency')
   legend('location','north')
   legend('CovRA\_data','CovRA\_bh0','Smoothed Diff.')
   grid on; axis tight; hold off
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_CovRA2'],'fig')

   if ~isempty(phip) && ~doFortranTgts
      
      rotsqp             = -phidotp.^2-omegap.^2;
      tantanp            = 2*tan(thetap).*tan(phip).*omegap.*phidotp;
      tandotp            = -tan(thetap).*omegadotp-tan(phip).*phidotdotp;

      CovRA_outp         = rotsqp+tantanp+tandotp;
      CovRA_difp         = CovRA_data-CovRA_outp;
      
      figure(332);clf
      plot(time,CovRA_data,'b')
      hold on
      plot(time,rotsqp,'r')
      plot(time,tantanp,'--k')
      plot(time,tandotp,'k')
      plot(time,CovRA_outp,'c')
      plot(time,CovRA_difp,'g')
      xlabel('Time (s)')
      ylabel('RA Covariance')
      title ('RA Consistency - Data, Perfect')
      legend('location','north')
      legend('CovRA\_data','RotSq','tantan','tandot','Total','Diff.')
      grid on; axis tight; hold off
      
      figure(333);clf
      plot(time,CovRA_dif,'b')
      hold on
      plot(time,CovRA_difp,'r')
      xlabel('Time (s)')
      ylabel('RA Covariance')
      title ('RA Consistency - Data, Perfect')
      legend('location','north')
      legend('CovRA\_dif','CovRA\_difp')
      grid on; axis tight; hold off
      
   end

   figure(334);clf
   plot(time,CovRA_data,'b')
   hold on
   plot(time,CovRA_out,'r')
   plot(time,CovRA_data-CovRA_out,'g')
   xlabel('Time (s)')
   ylabel('RA Covariance')
   title ('RA Consistency - Data, Out')
   legend('location','north')
   legend('CovRA\_data','CovRA\_out','Diff.')
   grid on; axis tight; hold off
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_CovRA3'],'fig')

   %------------------------------------------------------------------------------------------------
   %
   % CovFA - comparison of data and 3-D output
   %
   CovFA_dif          = c1smooth(CovFA_data-CovFA_out,0);
   
   figure(335);clf
   plot(time,CovFA_data,'b')
   hold on
   plot(time,CovFA_out,'r')
   plot(time,CovFA_dif,'g')
   xlabel('Time (s)')
   ylabel('Doppler-Acceleration Covariance')
   title ('FA Consistency - Data, Out')
   legend('location','north')
   legend('CovFA\_data','CovFA\_out','Diff.')
   grid on; axis tight; hold off
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_CovFA2'],'fig')

   [CovFF_data_dot,~] = derivative2p(CovFF_data,dtbar,0);
   CovFA_MomentsData  = CovFF_data_dot/2+CovFF_data.*CovRF_data;

   figure(336);clf
   plot(time,CovFA_data,'b')
   hold on
   plot(time,CovFA_MomentsData,'r')
   plot(time,CovFA_data-CovFA_MomentsData,'g')
   xlabel('Time (s)')
   ylabel('Doppler-Acceleration Covariance')
   title ('FA Consistency with Other Moments - Output')
   legend('location','northeast')
   legend('CovFA\_data','CovFA\_MomentsData','Diff.')
   grid on; axis tight; hold off
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_CovFAvsMomentsData'],'fig')

   [CovFF_out_dot,~]  = derivative2p(CovFF_out,dtbar,0);
   CovFA_MomentsOut   = CovFF_out_dot/2+CovFF_out.*CovRF_out;

   figure(337);clf
   plot(time,CovFA_out,'b')
   hold on
   plot(time,CovFA_MomentsOut,'r')
   plot(time,CovFA_out-CovFA_MomentsOut,'g')
   xlabel('Time (s)')
   ylabel('Doppler-Acceleration Covariance')
   title ('FA Consistency with Other Moments - Output')
   legend('location','northeast')
   legend('CovFA\_out','CovFA\_MomentsOut','Diff.')
   grid on; axis tight; hold off
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_CovFAvsMomentsOut'],'fig')

   %------------------------------------------------------------------------------------------------
   %
   % Derivatives of acceleration w.r.t. r and f - comparison of data and 3-D output
   %
   figure(338);clf
   plot(time,ar_data,'b')
   hold on
   plot(time,ar_out,'r')
   plot(time,ar_data-ar_out,'g')
   legend('ar\_data', 'ar\_out', 'Diff.')
   xlabel('Time (s)')
   ylabel('ar')
   axis tight; grid on; hold off
   saveas(gcf,['Fortran\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_arout'],'fig')

   figure(339);clf
   plot(time,af_data,'b')
   hold on
   plot(time,af_out,'r')
   plot(time,af_data-af_out,'g')
   legend('af\_data', 'af\_out', 'Diff.')
   xlabel('Time (s)')
   ylabel('af')
   axis tight; grid on; hold off
   saveas(gcf,['Fortran\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_afout'],'fig')
   
   %------------------------------------------------------------------------------------------------
   %
   % RF Correlation^2
   %
   figure(340);clf
   plot(time,RF_Cor_data,'b')
   hold on
   plot(time,RF_Cor_out,'r')
   plot(time,RF_Cor_data-RF_Cor_out,'g')
   title ('Range-Doppler Correlation^2 - Data, Out')
   legend('RF\_Cor\_data', 'RF\_Cor\_out','Diff.')
   xlabel('Time (s)')
   ylabel('RF\_Cor')
   axis tight; grid on; hold off
   ylim([-1 1])
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_RF_Cor'],'fig')
   
   %------------------------------------------------------------------------------------------------
   %
   % CovRF Details
   %
   figure(341);clf
   plot(time,CovRF_data,'b')
   hold on
   plot(time,-tan(phi).*phidot,'r')
   plot(time,-tan(theta).*omega,'m')
   plot(time,bterm1+hterm1,'k')
   plot(time,CovRF_data-CovRF_out,'g')
   xlabel('Time (s)')
   ylabel('Range-Doppler Covariance')
   title ('RF Consistency - data')
   legend('location','north')
   legend('CovRF\_data','phi-term','theta-term','BH\_terms','Residual')
   grid on; axis tight; hold off
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_CovRF2'],'fig')

   %------------------------------------------------------------------------------------------------

   % Spectrum of R/f Covariance squared

   f                  = (1/(dtbar*nFrame))*(-nFrame/2:-1+nFrame/2);  % Doppler frequencies
   pos                = (1+nFrame/2:nFrame);                         % Positive frequencies
   
   figure(342);clf
   spect              = 20*log10(abs(fftshift(fft(CovRF_data.^2))));
   plot(f(pos),spect(pos),'b')
   hold on
   spect              = 20*log10(abs(fftshift(fft(CovRF_out.^2))));
   plot(f(pos),spect(pos),'r')
   title ('underscore_wanted','Interpreter','none')
   title ([ifile ': Spectrum of R/f Covariance^2 - Data, Output'])
   legend('location','southeast')
   legend('CovRF\_data^2','CovRF\_out^2')
   xlabel('Frequency (Hz)')
   ylabel('Spectrum of Covariance^2 (dB)')
   xlim([0 1])
   % ylim([-60 10])
   grid on; hold off
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_RFcovSpc'],'fig')

   % Spectrum of FF Covariance

   figure(343);clf
   spect              = 20*log10(abs(fftshift(fft(CovFF_data))));
   plot(f(pos),spect(pos),'b')
   hold on
   spect              = 20*log10(abs(fftshift(fft(CovFF_out))));
   plot(f(pos),spect(pos),'r')
   title ('underscore_wanted','Interpreter','none')
   title ([ifile ': Spectrum of FF Covariance - Data, Output'])
   legend('location','southeast')
   legend('CovFF\_data','CovFF\_out')
   xlabel('Frequency (Hz)')
   ylabel('Spectrum of Covariance (dB)')
   xlim([0 1])
   % ylim([-140 -60])
   grid on; hold off
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_FFcovSpc'],'fig')

   % Spectrum of D

   figure(344);clf
   spect              = 20*log10(abs(fftshift(fft(D_data))));
   plot(f(pos),spect(pos),'b')
   hold on
   spect              = 20*log10(abs(fftshift(fft(D_out))));
   plot(f(pos),spect(pos),'r')
   title ('underscore_wanted','Interpreter','none')
   title ([ifile ': Spectrum of D - Data, Output'])
   legend('location','southeast')
   legend('D\_data','D\_out')
   xlabel('Frequency (Hz)')
   ylabel('Spectrum of D (dB)')
   xlim([0 1])
   % ylim([-140 -60])
   grid on; hold off
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_DSpc'],'fig')

   % Spectrum of angle rates

   figure(345);clf
   spect              = 20*log10(abs(fftshift(fft(phidot))));
   plot(f(pos),spect(pos),'b')
   hold on
   spect              = 20*log10(abs(fftshift(fft(omega))));
   plot(f(pos),spect(pos),'r')
   title ('underscore_wanted','Interpreter','none')
   title ([ifile ': Spectrum of Angle Rates'])
   if ~isempty(phidotp) && ~doFortranTgts
      spect = 20*log10(abs(fftshift(fft(phidotp))));
      plot(f(pos),spect(pos),'--b')
      spect = 20*log10(abs(fftshift(fft(omegap))));
      plot(f(pos),spect(pos),'--r')
      legend('location','southeast')
      legend('phidot','omega','phidotp','omegap')
   else
      legend('location','southeast')
      legend('phidot','omega')
   end
   xlabel('Frequency (Hz)')
   ylabel('Spectrum (dB)')
   xlim([0 1])
   % ylim([-50 20])
   grid on; hold off
   saveas(gcf,[outfile '_angSpc'],figType)
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_angDotSpc'],'fig')

   % Angle second derivative spectra

   figure(346);clf
   spect              = 20*log10(abs(fftshift(fft(phidotdot))));
   plot(f(pos),spect(pos),'b')
   hold on
   spect              = 20*log10(abs(fftshift(fft(omegadot))));
   plot(f(pos),spect(pos),'r')
   title ('underscore_wanted','Interpreter','none')
   title ([ifile ': Spectrum of Angle Acceleration Rates'])
   if ~isempty(phidotp) && ~doFortranTgts
      spect = 20*log10(abs(fftshift(fft(phidotp))));
      plot(f(pos),spect(pos),'--b')
      spect = 20*log10(abs(fftshift(fft(omegap))));
      plot(f(pos),spect(pos),'--r')
      legend('location','southeast')
      legend('phidotdot','omegadot','phidotdotp','omegadotp')
   else
      legend('location','southeast')
      legend('phidotdot','omegadot')
   end
   xlabel('Frequency (Hz)')
   ylabel('Spectrum (dB)')
   xlim([0 1])
   % ylim([-60 -10])
   grid on; hold off
   saveas(gcf,[outfile '_angSpc'],figType)
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_angAccSpc'],'fig')

   %------------------------------------------------------------------------------------------------

   % Compute goodness of fit measures for the covariances and use them to
   % produce a combined value for use in the PostProcessor to increase
   % the estimated noise for some times and in the LOA estimator to do
   % time weighting for the length   
   
   QRF                = abs(lpfTaper(abs(CovRF_data-CovRF_out),dtbar,1.0,0));
   BadFitRF           = QRF/(std(CovRF_data));
   
   QFF                = abs(lpfTaper(abs(CovFF_data-CovFF_out),dtbar,1.0,0));
   BadFitFF           = QFF/(mean(CovFF_data));
   
   QD                 = abs(lpfTaper(abs(D_data-D_out),dtbar,1.0,0));
   BadFitD            = QD/(mean(D_data));
   
   QRA                = abs(lpfTaper(abs(CovRA_data-CovRA_out),dtbar,1.0,0));
   BadFitRA           = QRA/(std(CovRA_data));
   
   QFA                = abs(lpfTaper(abs(CovFA_data-CovFA_out),dtbar,1.0,0));
   BadFitFA           = QFA/(std(CovFA_data));
   
   QRA_Moments        = abs(lpfTaper(abs(CovRA_data-CovRA_MomentsData),dtbar,1.0,0));
   BadFitRA_M         = QRA_Moments/(std(CovRA_data));
   
   QFA_Moments        = abs(lpfTaper(abs(CovFA_data-CovFA_MomentsData),dtbar,1.0,0));
   BadFitFA_M         = QFA_Moments/(std(CovFA_data));
   
   BadFitMean         = (BadFitRA+BadFitFA)/2;
   BadFitProd         = (BadFitRA.*BadFitFA).^(1/2);

   BadFitMean_M       = (BadFitRA_M+BadFitFA_M)/2;
   BadFitProd_M       = (BadFitRA_M.*BadFitFA_M).^(1/2);

   % Protect against bad original Doppler info due to interference
   BadFit             = max(BadFitFF,(BadFitMean+BadFitProd)/2);
   BadFit_M           = max(BadFitFF,(BadFitMean_M+BadFitProd_M)/2);
   
   figure(347);clf
   plot(time,BadFitRF,'b')
   hold on
   plot(time,BadFitFF,'r')
   plot(time,BadFitRA,'g')
   plot(time,BadFitFA,'m')
   plot(time,BadFitMean,'k')
   plot(time,BadFitProd,'--k')
   xlabel('Time (s)')
   ylabel('Fit Parameter')
   title ('Measures for Bad Fit of Covariances')
   legend('RF','FF','RA','FA','CombinedMean','CombinedProd')
   grid on; axis tight; hold off
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_BadFit'],'fig')

   figure(348);clf
   plot(time,BadFitFF,'b')
   hold on
   plot(time,BadFitD,'r')
   xlabel('Time (s)')
   ylabel('Fit Parameter')
   title ('Measures for Bad Fit of Covariances')
   legend('FF','D')
   grid on; axis tight; hold off
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_BadFitF'],'fig')

   figure(349);clf
   plot(time,BadFitRA,'b')
   hold on
   plot(time,BadFitFA,'r')
   plot(time,BadFit,'g')
   xlabel('Time (s)')
   ylabel('Fit Parameter')
   title ('Measures for Bad Fit of Covariances')
   legend('RA','FA','Combined')
   grid on; axis tight; hold off
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_BadFitA'],'fig')
   saveas(gcf,['Paper3D\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_BadFitA'],'fig')

   figure(350);clf
   plot(time,BadFitRA_M,'b')
   hold on
   plot(time,BadFitFA_M,'r')
   plot(time,BadFit_M,'g')
   xlabel('Time (s)')
   ylabel('Fit Parameter')
   title ('Measures for Bad Fit of Covariances')
   legend('RA\_M','FA\_M','Combined')
   grid on; axis tight; hold off
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_BadFitA_M'],'fig')
   saveas(gcf,['Paper3D\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_BadFitA_M'],'fig')

   QRFCor             = abs(lpfTaper(abs(RF_Cor_data-RF_Cor_out),dtbar,0.25,0));
   BadFitC            = QRFCor/(mean(RF_Cor_data));
   
   figure(351);clf
   plot(time,BadFitC,'g')
   hold on
   plot(time,BadFit,'k')
   xlabel('Time (s)')
   ylabel('Fit Parameter')
   title ('Measures for Bad Fit of Covariances')
   legend('BadFitC','Combined')
   grid on; axis tight; hold off
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_BadFitC'],'fig')

   Qar                = abs(lpfTaper(abs(ar_data-ar_out),dtbar,0.25,0));
   BadFit_ar          = Qar/(std(ar_data));
   
   Qaf                = abs(lpfTaper(abs(af_data-af_out),dtbar,0.25,0));
   BadFit_af          = Qaf/(std(af_data));
   
   figure(352);clf
   plot(time,BadFit_ar,'b')
   hold on
   plot(time,BadFit_af,'r')
   plot(time,BadFit,'k')
   xlabel('Time (s)')
   ylabel('Fit Parameter')
   title ('Measures for Bad Fit of Covariances')
   legend('BadFit\_ar','BadFit\_af','Combined')
   grid on; axis tight; hold off
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_BadFit_araf'],'fig')

   fprintf(fidall,'\n Mean, RMS of BadFit:  %8.3f %8.3f\n',mean(BadFit),sqrt(mean(BadFit.^2)));
   
   %------------------------------------------------------------------------------------------------

   % Intrinsic Doppler width - Data, Out
   DW_data            = sqrt(max(0,D_data.*CovRR_data/lambda2));
   DW_out             = sqrt(max(0,D_out .*CovRR_data/lambda2));
   
   figure(353);clf
   plot(time,DW_data,'b')
   hold on
   plot(time,DW_out,'r')
   plot(time,DW_data-DW_out,'g')
   xlabel('Time (s)')
   ylabel('Doppler Width (Hz)')
   title ('Intrinsic Doppler Width - Data, Out')
   legend('location','northeast')
   legend('DW\_data','DW\_out','Diff.')
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_DW'],figType)
   saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_DW'],'fig')

   %------------------------------------------------------------------------------------------------

   fprintf(fidall,'\n Correlation and relative std. dev. for CovRF:       %10.4f %10.4f %12.8f %12.8f\n',   ...
                      correlation(CovRF_data,CovRF_out),std(CovRF_data-CovRF_out)/std(CovRF_data),std(CovRF_data),std(CovRF_out));
   fprintf(fidall,  ' Correlation and relative std. dev. for CovFF:       %10.4f %10.4f %12.8f %12.8f\n',   ...
                      correlation(CovFF_data,CovFF_out),std(CovFF_data-CovFF_out)/std(CovFF_data),std(CovFF_data),std(CovFF_out));
   fprintf(fidall,  ' Correlation and relative std. dev. for D:           %10.4f %10.4f %12.8f %12.8f\n\n', ...
                      correlation(D_data,D_out),std(D_data-D_out)/std(D_data),std(D_data),std(D_out));

   fprintf(fidall,  ' Correlation and relative std. dev. for CovRa:       %10.4f %10.4f %12.8f %12.8f\n',   ...
                      correlation(CovRA_data,CovRA_out),std(CovRA_data-CovRA_out)/std(CovRA_data),std(CovRA_data),std(CovRA_out));
   fprintf(fidall,  ' Correlation and relative std. dev. for CovRa (bh0): %10.4f %10.4f %12.8f %12.8f\n',   ...
                      correlation(CovRA_out,CovRA_bh0),std(CovRA_out-CovRA_bh0)/std(CovRA_out),std(CovRA_out),std(CovRA_bh0));
   fprintf(fidall,  ' Correlation and relative std. dev. for CovRa (bh0): %10.4f %10.4f %12.8f %12.8f\n\n', ...
                      correlation(CovRA_data,CovRA_bh0),std(CovRA_data-CovRA_bh0)/std(CovRA_data),std(CovRA_data),std(CovRA_bh0));

   fprintf(fidall,  ' Correlation and relative std. dev. for CovFa:       %10.4f %10.4f %12.8f %12.8f\n',   ...
                      correlation(CovFA_data,CovFA_out),std(CovFA_data-CovFA_out)/std(CovFA_data),std(CovFA_data),std(CovFA_out));
   fprintf(fidall,  ' Correlation and relative std. dev. for CovFa (bh0): %10.4f %10.4f %12.8f %12.8f\n',   ...
                      correlation(CovFA_out,CovFA_bh0),std(CovFA_out-CovFA_bh0)/std(CovFA_out),std(CovFA_out),std(CovFA_bh0));
   fprintf(fidall,  ' Correlation and relative std. dev. for CovFa (bh0): %10.4f %10.4f %12.8f %12.8f\n\n', ...
                      correlation(CovFA_data,CovFA_bh0),std(CovFA_data-CovFA_bh0)/std(CovFA_data),std(CovFA_data),std(CovFA_bh0));

   fprintf(fidall,  ' Correlation and relative std. dev. for Determ:      %10.4f %10.4f %12.8f %12.8f\n',   ...
                      correlation(Determ_data,Determ_out),std(Determ_data-Determ_out)/std(Determ_data),std(Determ_data),std(Determ_out));
   fprintf(fidall,  ' Correlation and relative std. dev. for ar:          %10.4f %10.4f %12.8f %12.8f\n',   ...
                      correlation(ar_data,ar_out),std(ar_data-ar_out)/std(ar_data),std(ar_data)*nr*dr,std(ar_out)*nr*dr);
   fprintf(fidall,  ' Correlation and relative std. dev. for af:          %10.4f %10.4f %12.8f %12.8f\n\n', ...
                      correlation(af_data,af_out),std(af_data-af_out)/std(af_data),std(af_data)*nf*df*lambda2,std(af_out)*nf*df*lambda2);

   fprintf(fidall,  ' Correlation and relative std. dev. for CovRA_dif:   %10.4f %10.4f %12.8f %12.8f\n',   ...
                      correlation(CovRA_data,CovRA_dif),std(CovRA_dif)/std(CovRA_data),std(CovRA_data),std(CovRA_dif));
   fprintf(fidall,  ' Correlation and relative std. dev. for CovRA_dif/P: %10.4f %10.4f %12.8f %12.8f\n',   ...
                      correlation(phidot,CovRA_dif),std(CovRA_dif)/std(phidot),std(phidot),std(CovRA_dif));
   fprintf(fidall,  ' Correlation and relative std. dev. for CovRA_dif/O: %10.4f %10.4f %12.8f %12.8f\n',   ...
                      correlation(omega,CovRA_dif),std(CovRA_dif)/std(omega),std(omega),std(CovRA_dif));

   fprintf(fidall,  '\n Fraction for BH terms:          %10.4f \n',    std(bterm1+hterm1)/std(CovRF_data));
   fprintf(fidall,  '\n Correlation for BH terms:       %10.4f \n',    correlation(bterm1+hterm1,CovRF_data+tanpt));

   fprintf(     1,'\n Fraction for BH terms:        %10.4f \n',        std(bterm1+hterm1)/std(CovRF_data));
   fprintf(     1,'\n Correlation for BH terms:     %10.4f \n',        correlation(bterm1+hterm1,CovRF_data+tanpt));
   fprintf(     1,'\n Scaled Std. RA-Diff:          %10.4f \n',        std(CovRA_dif)/std(CovRA_data));
   fprintf(     1,'\n Scaled Std. FA-Diff:          %10.4f \n',        std(CovFA_dif)/std(CovFA_data));
   fprintf(     1,'\n Scaled Std. RA-Moments:       %10.4f \n',        std(CovRA_data-CovRA_MomentsData)/std(CovRA_data));
   
   if ~isempty(phip) && ~doFortranTgts
      fprintf(1,  '\n Scaled Std. RA-RHS_Perfect    %10.4f \n',        std(CovRA_difp)/std(CovRA_data));
   end
   
   fprintf(     1,'\n Scaled Std. FF-Diff:          %10.8f \n',        std(CovFF_data-CovFF_out)/std(CovFF_data));
   fprintf(     1,'\n Scaled Std. D-Diff:           %10.8f \n',        std(D_data-D_out)/std(D_data));
   fprintf(     1,'\n Scaled Std. RF-Diff:          %10.8f \n\n',      std(CovRF_data-CovRF_out)/std(CovRF_data));
     
   fprintf(fidall,'\n Scaled Std. FF-Diff:          %12.9f \n',        std(CovFF_data-CovFF_out)/std(CovFF_data));
   fprintf(fidall,  ' Scaled Std. D-Diff:           %12.9f \n',        std(D_data-D_out)/std(D_data));
   fprintf(fidall,  ' Scaled Std. RF-Diff:          %12.9f \n',        std(CovRF_data-CovRF_out)/std(CovRF_data));
   fprintf(fidall,'\n Correlation FF-Diff:          %12.9f \n',        correlation(CovFF_data,CovFF_out));
   fprintf(fidall,  ' Correlation D-Diff:           %12.9f \n',        correlation(D_data,D_out));
   fprintf(fidall,  ' Correlation RF-Diff:          %12.9f \n',        correlation(CovRF_data,CovRF_out));
   fprintf(fidall,'\n Mean RF_Cov - Data, Out:      %12.9f %12.9f\n',  mean(CovRF_data),mean(CovRF_out));
   fprintf(fidall,  ' Mean D_Cov  - Data, Out:      %12.9f %12.9f\n',  mean(D_data),mean(D_out));
   fprintf(fidall,  ' Mean FF_Cov - Data, Out:      %12.9f %12.9f\n',  mean(CovFF_data),mean(CovFF_out));
   fprintf(fidall,'\n Std. RF_Cov Data, Out:        %12.9f %12.9f \n', std(CovRF_data),std(CovRF_out));
   fprintf(fidall,  ' Std. D_Cov  Data, Out:        %12.9f %12.9f \n', std(D_data),std(D_out));
   fprintf(fidall,  ' Std. FF_Cov Data, Out:        %12.9f %12.9f \n', std(CovFF_data),std(CovFF_out));
   
   fprintf(fidall,'\n Mean azimuth rotation rate    %12.4f \n',        mean(phidot)*180/pi);

   % Write text data file line on error metrics for the covariances after applying BadFit
   BFrfd = CovRF_data; BFrfo = CovRF_out;
   BFffd = CovFF_data; BFffo = CovFF_out;
   BFdd  = D_data;     BFdo  = D_out;
   BFrad = CovRA_data; BFrao = CovRA_out;
   BFfad = CovFA_data; BFfao = CovFA_out;
   
   % Write text data file line on error metrics for the covariances
   fprintf(fiddat,  ' %6i %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f\n', ...
                      filenumber,std(BFffd-BFffo)/std(BFffd),std(BFdd-BFdo)/std(BFdd),std(BFrfd-BFrfo)/std(BFrfd),                  ...
                      std(BFrad-BFrao)/std(BFrad),std(BFfad-BFfao)/std(BFfad),bsqU,hsqU,wavePeriod_0,wavePeriod_u,                  ...
                      mean(phidot)*180/pi,sqrt(mean(phidot.^2))*180/pi,sqrt(mean(omega.^2))*180/pi,                                 ...
                      std(phi)*180/pi,std(theta)*180/pi,std(phidot)*180/pi,std(omega)*180/pi);
     
   % Write text data file line on error metrics for the covariances after applying BadFit
   BFrfd = CovRF_data(BadFit<1); BFrfo = CovRF_out(BadFit<1);
   BFffd = CovFF_data(BadFit<1); BFffo = CovFF_out(BadFit<1);
   BFdd  = D_data(BadFit<1);     BFdo  = D_out(BadFit<1);
   BFrad = CovRA_data(BadFit<1); BFrao = CovRA_out(BadFit<1);
   BFfad = CovFA_data(BadFit<1); BFfao = CovFA_out(BadFit<1);
   
   fprintf(fiddat,  ' %6i %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f\n', ...
                      filenumber,std(BFffd-BFffo)/std(BFffd),std(BFdd-BFdo)/std(BFdd),std(BFrfd-BFrfo)/std(BFrfd),                  ...
                      std(BFrad-BFrao)/std(BFrad),std(BFfad-BFfao)/std(BFfad),bsqU,hsqU,wavePeriod_0,wavePeriod_u,                  ...
                      mean(phidot)*180/pi,sqrt(mean(phidot.^2))*180/pi,sqrt(mean(omega.^2))*180/pi,                                 ...
                      std(phi)*180/pi,std(theta)*180/pi,std(phidot)*180/pi,std(omega)*180/pi);
     
   %------------------------------------------------------------------------------------------------

   % Covariance plots

   figure(7001);clf
   set(gcf,'Position',[101,101,1800,800])
   
   subplot(2,3,1)
   plot(time,CovRF_data,'b')
   hold on
   plot(time,CovRF_out,'r')
   xlabel('Time (s)')
   ylabel('Range-Doppler Covariance')
   title ('RF Consistency')
   subtitle (['File Number ' sprintf('%i',filenumber)])
   legend('location','northeast')
   legend('CovRF\_data','CovRF\_out')
   grid on; axis tight; hold off

   subplot(2,3,2)
   plot(time,CovFF_data,'b')
   hold on
   plot(time,CovFF_out,'r')
   xlabel('Time (s)')
   ylabel('Doppler Variance')
   title ('FF Consistency')
   subtitle (['File Number ' sprintf('%i',filenumber)])
   legend('location','northeast')
   legend('CovFF\_data','CovFF\_out')
   grid on; axis tight; hold off

   subplot(2,3,3)
   plot(time,D_data,'b')
   hold on
   plot(time,D_out,'r')
   xlabel('Time (s)')
   ylabel('Doppler Variance')
   title ('D Consistency - Data, Out')
   subtitle (['File Number ' sprintf('%i',filenumber)])
   legend('location','north')
   legend('D\_data','D\_out')
   grid on; axis tight; hold off

   subplot(2,3,4)
   plot(time,CovRA_data,'b')
   hold on
   plot(time,CovRA_out,'r')
   xlabel('Time (s)')
   ylabel('RA Covariance')
   title ('RA Consistency')
   subtitle (['File Number ' sprintf('%i',filenumber)])
   legend('location','northeast')
   legend('CovRA\_data','CovRA\_out')
   grid on; axis tight; hold off

   subplot(2,3,5)
   plot(time,CovFA_data,'b')
   hold on
   plot(time,CovFA_out,'r')
   xlabel('Time (s)')
   ylabel('Doppler-Acceleration Covariance')
   title ('FA Consistency')
   subtitle (['File Number ' sprintf('%i',filenumber)])
   legend('location','northeast')
   legend('CovFA\_data','CovFA\_out')
   grid on; axis tight; hold off

   subplot(2,3,6)
   plot(time,RF_Cor_data,'b')
   hold on
   plot(time,RF_Cor_out,'r')
   title ('Range-Doppler Correlation^2')
   subtitle (['File Number ' sprintf('%i',filenumber)])
   legend('RF\_Cor\_data', 'RF\_Cor\_out')
   xlabel('Time (s)')
   ylabel('RF\_Cor')
   axis tight; grid on; hold off
   ylim([0 1])
   
   saveas(gcf,['Paper3D\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_3D'],'fig')
   saveas(gcf,['Paper3D\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_3D'],'png')

   %------------------------------------------------------------------------------------------------

   % 3-D acceleration plots

   figure(7002);clf
   set(gcf,'Position',[151,151,1200,1200])
   
   % Use smoothed moments for the data but not for output
   CovRA_MomentsDataS      = c1smooth_ends(CovRA_MomentsData,20);

   subplot(2,2,1)
   plot(time,CovRA_data,'b')
   hold on
   plot(time,CovRA_MomentsDataS,'r')
   xlabel('Time (s)')
   ylabel('CovRA')
   title ('RA Consistency with Other Moments - Data')
   subtitle (['File Number ' sprintf('%i',filenumber)])
   legend('location','northeast')
   legend('CovRA\_data','CovRA\_MomentsData')
   grid on; axis tight; hold off

   subplot(2,2,2)
   plot(time,CovRA_out,'b')
   hold on
   plot(time,CovRA_MomentsOut,'r')
   xlabel('Time (s)')
   ylabel('CovRA')
   title ('RA Consistency with Other Moments - Output')
   subtitle (['File Number ' sprintf('%i',filenumber)])
   legend('location','northeast')
   legend('CovRA\_out','CovRA\_MomentsOut')
   grid on; axis tight; hold off

   % Use smoothed moments for the data but not for output
   CovFF_data_dotS    = c1smooth_ends(CovFF_data_dot,20);
   CovFA_MomentsDataS = CovFF_data_dotS/2+CovFF_data.*CovRF_data;

   subplot(2,2,3)
   plot(time,CovFA_data,'b')
   hold on
   plot(time,CovFA_MomentsDataS,'r')
   xlabel('Time (s)')
   ylabel('Doppler-Acceleration Covariance')
   title ('FA Consistency with Other Moments - Data')
   subtitle (['File Number ' sprintf('%i',filenumber)])
   legend('location','northeast')
   legend('CovFA\_data','CovFA\_MomentsDataS')
   grid on; axis tight; hold off

   % Diagnostics for the terms that come from the time variations of CovRR
   CovFA_DifData      = std(CovFA_MomentsDataS)/std(CovFF_data.*CovRF_data);
   CovFA_DifOut       = std(CovFA_MomentsOut)/std(CovFF_out.*CovRF_out);

   subplot(2,2,4)
   plot(time,CovFA_out,'b')
   hold on
   plot(time,CovFA_MomentsOut,'r')
   xlabel('Time (s)')
   ylabel('Doppler-Acceleration Covariance')
   title ('FA Consistency with Other Moments - Output')
   subtitle (['File Number ' sprintf('%i',filenumber)])
   legend('location','northeast')
   legend('CovFA\_out','CovFA\_MomentsOut')
   grid on; axis tight; hold off
   
   saveas(gcf,['Paper3D\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_3DAcc'],'fig')
   saveas(gcf,['Paper3D\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_3DAcc'],'png')

   %------------------------------------------------------------------------------------------------

   % Miscellaneous plots

   figure(7003);clf
   set(gcf,'Position',[201,201,1200,1200])
   
   subplot(2,2,1)
   plot(time,RF_Cor_data,'b')
   hold on
   plot(time,RF_Cor_out,'r')
   title ('Range-Doppler Correlation^2')
   subtitle (['File Number ' sprintf('%i',filenumber)])
   legend('RF\_Cor\_data', 'RF\_Cor\_out')
   xlabel('Time (s)')
   ylabel('RF\_Cor')
   axis tight; grid on; hold off
   % ylim([0 1])
   
   subplot(2,2,2)
   plot(time,DW_data,'b')
   hold on
   plot(time,DW_out,'r')
   xlabel('Time (s)')
   ylabel('Doppler Width (Hz)')
   title ('Intrinsic Doppler Width')
   subtitle (['File Number ' sprintf('%i',filenumber)])
   legend('location','northeast')
   legend('DW\_data','DW\_out')
   grid on; axis tight; hold off

   subplot(2,2,3)
   plot(time,ar_data,'b')
   hold on
   plot(time,ar_out,'r')
   title ('Regression of Acceleration vs Range')
   subtitle (['File Number ' sprintf('%i',filenumber)])
   legend('location','northeast')
   if doFortranTgts && filenumber > 9
      plot(gtime,argmm,'--g')
      legend('ar\_data', 'ar\_out','GMM')
   else
      legend('ar\_data', 'ar\_out')
   end
   xlabel('Time (s)')
   ylabel('ar')
   maxy = max(abs(ar_out))/2;
   ylim([-maxy maxy])
   grid on; hold off

   subplot(2,2,4)
   plot(time,af_data,'b')
   hold on
   plot(time,af_out,'r')
   title ('Regression of Acceleration vs Doppler')
   subtitle (['File Number ' sprintf('%i',filenumber)])
   legend('location','northeast')
   if doFortranTgts && filenumber > 9
      plot(gtime,afgmm,'--g')
      legend('af\_data', 'af\_out','GMM')
   else
      legend('af\_data', 'af\_out')
   end
   xlabel('Time (s)')
   ylabel('af')
   maxy = max(abs(af_out))/2;
   ylim([-maxy maxy])
   grid on; hold off

   saveas(gcf,['Paper3D\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_3DMisc'],'fig')
   saveas(gcf,['Paper3D\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_3DMisc'],'png')

   %------------------------------------------------------------------------------------------------

   % Angle plots

   figure(7004);clf
   set(gcf,'Position',[251,251,1800,800])
   
   subplot(2,3,1)
   plot(time,theta*180/pi,'b')
   title ('Tilt')
   subtitle (['File Number ' sprintf('%i',filenumber)])
   legend('location','northeast')
   if ~isempty(perf)
      hold on
      plot(time,perf.thetap*180/pi,'r')
      legend('Theta','Perfect')
   else
      legend('Theta')
   end
   xlabel('Time (s)')
   ylabel('Tilt (deg)')
   grid on; axis tight; hold off
   
   subplot(2,3,2)
   plot(time,omega*180/pi,'b')
   title ('Tilt Rate')
   subtitle (['File Number ' sprintf('%i',filenumber)])
   legend('location','northeast')
   if ~isempty(perf)
      hold on
      plot(time,perf.omegap*180/pi,'r')
      legend('Omega','Perfect')
   else
      legend('Omega')
   end
   xlabel('Time (s)')
   ylabel('Tilt Rate (deg/s)')
   grid on; axis tight; hold off
   
   subplot(2,3,3)
   plot(time,omegadot*180/pi,'b')
   title ('Tilt Acceleration')
   subtitle (['File Number ' sprintf('%i',filenumber)])
   legend('location','northeast')
   if ~isempty(perf)
      hold on
      plot(time,perf.omegadotp*180/pi,'r')
      legend('OmegaDot','Perfect')
   else
      legend('OmegaDot')
   end
   xlabel('Time (s)')
   ylabel('Tilt Acceleration (deg/s/s)')
   grid on; axis tight; hold off

   subplot(2,3,4)
   plot(time,phi*180/pi,'b')
   title ('Aspect')
   subtitle (['File Number ' sprintf('%i',filenumber)])
   legend('location','northeast')
   if ~isempty(perf)
      hold on
      plot(time,perf.phip*180/pi,'r')
      legend('Phi','Perfect')
   else
      legend('Phi')
   end
   xlabel('Time (s)')
   ylabel('Aspect (deg)')
   grid on; axis tight; hold off
   
   subplot(2,3,5)
   plot(time,phidot*180/pi,'b')
   title ('Aspect Rate')
   subtitle (['File Number ' sprintf('%i',filenumber)])
   legend('location','northeast')
   if ~isempty(perf)
      hold on
      plot(time,perf.phidotp*180/pi,'r')
      legend('Phidot','Perfect')
   else
      legend('Phidot')
   end
   xlabel('Time (s)')
   ylabel('Aspect Rate (deg/s)')
   grid on; axis tight; hold off
   
   subplot(2,3,6)
   plot(time,phidotdot*180/pi,'b')
   title ('Aspect Acceleration')
   subtitle (['File Number ' sprintf('%i',filenumber)])
   legend('location','northeast')
   if ~isempty(perf)
      hold on
      plot(time,perf.phidotdotp*180/pi,'r')
      legend('PhidotDot','Perfect')
   else
      legend('PhidotDot')
   end
   xlabel('Time (s)')
   ylabel('Aspect Acceleration (deg/s/s)')
   grid on; axis tight; hold off

   saveas(gcf,['Paper3D\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_3DAngles'],'fig')
   saveas(gcf,['Paper3D\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_3DAngles'],'png')

   %------------------------------------------------------------------------------------------------

   % Moments plots
   
   % Use smoothed moments for the data but not for output
   CovRA_MomentsDataS = c1smooth_ends(CovRA_MomentsData,0);
   CovFF_Data_dotS    = c1smooth_ends(CovFF_data_dot,20);
   
   figure(7005);clf
   plot(time,CovRA_MomentsDataS,'b')
   hold on
   plot(time,CovRA_MomentsOut,'r')
   xlabel('Time (s)')
   ylabel('CovRA')
   title ('RA Consistency with Moments')
   subtitle (['File Number ' sprintf('%i',filenumber)])
   legend('location','northeast')
   legend('CovRA\_MomentsData','CovRA\_MomentsOut')
   grid on; axis tight; hold off
   saveas(gcf,['Paper3D\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_CovRA_Moments2'],'fig')

   figure(7006);clf
   plot(time,CovFF_data_dotS/2,'b')
   hold on
   plot(time,CovFF_out_dot/2,'r')
   xlabel('Time (s)')
   ylabel('CovFA')
   title ('FA Consistency with Moments')
   subtitle (['File Number ' sprintf('%i',filenumber)])
   legend('location','northeast')
   legend('CovFA\_MomentsData','CovFA\_MomentsOut')
   grid on; axis tight; hold off
   saveas(gcf,['Paper3D\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_CovFA_Moments2'],'fig')

   figure(7007);clf
   plot(time,CovRA_MomentsData,'b')
   hold on
   plot(time,CovRA_MomentsDataS,'r')
   plot(time,CovRA_MomentsData-CovRA_MomentsDataS,'g')
   xlabel('Time (s)')
   ylabel('CovRA')
   title ('RA Consistency with Moments - Data, Smoothed')
   subtitle (['File Number ' sprintf('%i',filenumber)])
   legend('location','northeast')
   legend('CovRA\_MomentsData','CovRA\_MomentsDataS','Diff.')
   grid on; axis tight; hold off
   saveas(gcf,['Paper3D\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_CovRA_Moments3'],'fig')
   
   figure(7008);clf
   plot(time,CovFF_data_dot/2,'b')
   hold on
   plot(time,CovFF_data_dotS/2,'r')
   plot(time,CovFF_data_dot/2-CovFF_data_dotS/2,'g')
   xlabel('Time (s)')
   ylabel('CovFA')
   title ('FA Consistency with Moments - Data, Smoothed')
   subtitle (['File Number ' sprintf('%i',filenumber)])
   legend('location','northeast')
   legend('CovFF\_data\_dot/2','CovFF\_data\_dotS/2','Diff.')
   grid on; axis tight; hold off
   saveas(gcf,['Paper3D\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_CovFA_Moments3'],'fig')

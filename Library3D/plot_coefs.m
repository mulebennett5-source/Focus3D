function plot_coefs(S,xyztrue,theta,omega,phi,phidot,phidotp,amp, ...
                    wavePeriod,time,hsq,lambda2,filenumber,outfile)

% Figures 1,2,3 in reserve

% Common factors

dtbar     = mean(diff(time));                            % Mean delta-time
nFrame    = numel(time);                                 % Number of frames
f         = (1/(dtbar*nFrame))*(-nFrame/2:-1+nFrame/2);  % Doppler frequencies
pos       = (1+nFrame/2:nFrame);                         % Positive frequencies

RR        = S(6,:);

% R/f Regression

figure(4);clf
plot(time,S(3,:)./RR,'r')
hold on
plot(time,S(4,:)./RR,'b')
if ~isempty(xyztrue)
   plot(time,S(5,:)./RR,'g')
   legend('location','northeast')
   legend('Raw Data','Centerline Corrected','Perfect')
else
   legend('location','northeast')
   legend('Raw Data','Centerline Corrected')
end
title ('underscore_wanted','Interpreter','none')
title ([outfile ': Regression of Range and Doppler'])
xlabel('Time (s)')
ylabel('Covariance (Hz)')
axis tight; grid on
saveas(gcf,[outfile '_rfcov1'],'png')
hold off

% R/f Regression - blowup without azimuth effect

figure(5);clf
hcor      = (1-hsq/cos(mean(phi))^2);
plot(time,S(4,:)./RR,'b')
hold on
plot(time,-hcor*omega.*theta,'k')
if ~isempty(xyztrue)
   plot(time,S(5,:)./RR,'g')
   legend('location','northeast')
   legend('Centerline Corrected','Final Answer','Perfect')
else
   legend('location','northeast')
   legend('Centerline Corrected','Final Answer')
end
title ('underscore_wanted','Interpreter','none')
title ([outfile ': Regression of Range and Doppler'])
xlabel('Time (s)')
ylabel('Covariance (Hz)')
axis tight; grid on
saveas(gcf,[outfile '_rfcov2'],'png')
hold off

% Spectrum of R/f Regression

figure(6);clf
spect     = 20*log10(abs(fftshift(fft(S(3,:)./RR))));
plot(f(pos),spect(pos),'r')
hold on
spect     = 20*log10(abs(fftshift(fft(S(4,:)./RR))));
plot(f(pos),spect(pos),'b')
spect     = 20*log10(abs(fftshift(fft(-hcor*omega.*theta))));
plot(f(pos),spect(pos),'k')
if ~isempty(xyztrue)
   spect  = 20*log10(abs(fftshift(fft(S(5,:)./RR))));
   plot(f(pos),spect(pos),'g')
   legend('location','northeast')
   legend('Raw Data','Centerline Corrected','Final Answer','Perfect')
else
   legend('location','northeast')
   legend('Raw Data','Centerline Corrected','Final Answer')
end
title ('underscore_wanted','Interpreter','none')
title ([outfile ': Spectrum of R/f Regression'])
xlabel('Frequency (Hz)')
ylabel('Spectrum of Covariance (dB)')
axis tight; grid on
xlim([0 1])
saveas(gcf,[outfile '_specrfcov'],'png')
hold off

% Range-acceleration regression

figure(7);clf

% Plot the RA covariance estimates before and after azimuth correction
plot(time,S(1,:)./RR,'r')
hold on
plot(time,S(2,:)./RR,'b')

% First derivatives in time of the RF covariance estimates
[~,RA_f]  = processDeriv(S(3,:),time,0);
[~,RA_c]  = processDeriv(S(4,:),time,0);

% Plot RA derived from RF before and after azimuth correction
plot(time,(RA_f'-S(7,:))./RR,'--r')
plot(time,(RA_c'-S(8,:))./RR,'--b')

legend('location','northeast')
legend('Raw Data','Centerline Corrected','From RF','CC From RF')
title ('underscore_wanted','Interpreter','none')
title ([outfile ': RA Covariance'])
xlabel('Time (s)')
ylabel('Covariance (Hz/sec)')
axis tight; grid on; hold off
saveas(gcf,[outfile '_RAcov'],'png')

% Plot Doppler variance before and after azimuth correction

figure(8);clf
plot(time,S(7,:)/lambda2^2,'b')
hold on
plot(time,S(8,:)/lambda2^2,'r')
plot(time,S(9,:)/lambda2^2,'g');
legend('location','northeast')
legend('Raw Data','Centerline Corrected','Fully Corrected')
title ('underscore_wanted','Interpreter','none')
title ([outfile ': Doppler Variance'])
xlabel('Time (s)')
ylabel('Doppler Variance (Hz^2)')
axis tight; grid on; hold off
saveas(gcf,[outfile '_DopVar'],'png')

% Plot Doppler skewness before and after azimuth correction

figure(9);clf
plot(time,S(13,:),'b')
hold on
plot(time,S(14,:),'r')
plot(time,c1smooth(S(14,:),12),'g')
legend('location','northeast')
legend('Raw Data','Centerline Corrected','CC, Smoothed')
title ('underscore_wanted','Interpreter','none')
title ([outfile ': Doppler Skewness'])
xlabel('Time (s)')
ylabel('Doppler Skewness')
axis tight; grid on; hold off
saveas(gcf,[outfile '_DopSkew'],'png')

% Plot acceleration variance before and after azimuth correction

figure(10);clf
plot(time,S(11,:)/lambda2^2,'b')
hold on
plot(time,S(12,:)/lambda2^2,'r')
legend('location','northeast')
legend('Raw Data','Centerline Corrected')
title ('underscore_wanted','Interpreter','none')
title ([outfile ': Acceleration Variance'])
xlabel('Time (s)')
ylabel('Acceleration Variance (Hz^2/s^2)')
axis tight; grid on; hold off
saveas(gcf,[outfile '_AccVar'],'png')

% Plot rotation rates

figure(11);clf
plot(time,omega*180/pi,'r')
hold on
plot(time,phidot*180/pi,'b')
if filenumber < 1 && amp >= 0
   omega_t  = (amp*2*pi/wavePeriod)*sin(2*pi*time/wavePeriod);
   plot(time,omega_t*180/pi,'g')
   plot(time,phidotp*180/pi,'--b')
   legend('location','northeast')
   legend('Estimated Tilt Rate','Estimated Yaw Rate','Exact Tilt Rate','Exact Yaw Rate')
else
   legend('location','northeast')
   legend('Estimated Tilt Rate','Estimated Yaw Rate')
end
title ('underscore_wanted','Interpreter','none')
title ([outfile ': Rotation Rates (deg/sec)'])
xlabel('Time (s)')
ylabel('Rotation Rate (Degrees/s)')
grid on
axis tight
hold off
saveas(gcf,[outfile '_omega'],'png')

% Plot spectra of rotation rates

figure(12);clf
specto    = 20*log10(abs(fftshift(fft(omega*180/pi))));
plot(f(pos),specto(pos),'r')
hold on
spectp    = 20*log10(abs(fftshift(fft(phidot*180/pi))));
plot(f(pos),spectp(pos),'b')
legend('location','northeast')
legend('Estimated Tilt Rate','Estimated Yaw Rate')
title ('underscore_wanted','Interpreter','none')
title ([outfile ': Spectra of Rotation Rates (deg/sec)'])
xlabel('Frequency (Hz)')
ylabel('Spectra (dB)')
grid on
xlim([0 0.5])
maxspec   = max(max(specto),max(spectp));
ylim([maxspec-100 maxspec])
hold off
saveas(gcf,[outfile '_omega'],'png')

% Estimated tilt angle

figure(13);clf
plot(time,theta*180/pi,'r')
hold on
legend('location','northeast')
legend('Estimated Tilt')
title ('underscore_wanted','Interpreter','none')
title ([outfile ': Tilt Angle (deg)'])
xlabel('Time (s)')
ylabel('Tilt (Degrees)')
grid on
axis tight
hold off
saveas(gcf,[outfile '_tilt'],'png')

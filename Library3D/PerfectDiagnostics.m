[theta,omega,omegadot, ...
 phi,phidot,phidotdot] = plotPerfectAngles(perf,time,theta,omega,omegadot,phi,phidot,phidotdot, ...
                                           phi0_User,theta0_User,ifile,outfile,figType);

CovRF_prog             = -P*tan(phi).*phidot-Q*tan(theta).*omega;

CovFF_prog             = (tan(phi).*phidot+tan(theta).*omega).^2 +                 ...
                         bsq0*(phidot-tan(theta0_User).*tan(phi0_User).*omega).^2 + ...
                         hsq0*(omega./cos(phi0_User)).^2;

Adot_prog              = P*tan(phi0_User)*phidot+Q*tan(theta0_User)*omega;

Bdot_prog              = P*sec(phi0_User)^2  *(phi-phi0_User)    .*phidot+ ...
                         Q*sec(theta0_User)^2*(theta-theta0_User).*omega;

CRFbar_prog            = mean(Adot_prog+Bdot_prog);

Adot_prog              = Adot_prog-CRFbar_prog;

% Plot input estimates of Adot, Bdot against output values

figure(211);clf
plot(time,Adot_appr,'b')
hold on
plot(time,Bdot_appr,'--b')
plot(time,Adot_prog,'r')
plot(time,Bdot_prog,'--r')
plot(time,Adot_appr-Adot_prog,'g')
plot(time,Bdot_appr-Bdot_prog,'--g')
xlabel('Time (s)')
ylabel('Adot and Bdot')
title ('underscore_wanted','Interpreter','none')
title ('LHS Derivatives')
legend('location','south')
legend('Adot\_appr','Bdot\_appr','Adot\_prog','Bdot\_prog','ResidualAdot','ResidualBdot')
grid on; axis tight; hold off
saveas(gcf,[outfile '_ABdot'],figType)

% RF Covariance - input versus output

figure(212);clf
plot(time,CovRF_data,'b')
hold on
plot(time,CovRF_prog,'r')
plot(time,CovRF_data-CovRF_prog,'g')
plot(time,CRFbar_prog+Adot_prog+Bdot_prog-CovRF_prog,'--g')
plot(time,CRFbar_appr+Adot_appr+Bdot_appr+CovRF_data,'--b')
xlabel('Time (s)')
ylabel('CovRF (s^-1)')
title ('LHS Derivatives')
legend('location','south')
legend('-CovRF\_data','CovRF\_prog','Residual1','Residual2','Residual3')
grid on; axis tight; hold off
saveas(gcf,[outfile '_RFDiff'],figType)

% FF Covariance - input versus output

figure(213);clf
plot(time,CovFF_data,'b')
hold on
plot(time,CovFF_prog,'r')
plot(time,CovFF_data-CovFF_prog,'g')
xlabel('Time (s)')
ylabel('Doppler Variance ((m/s)^2)')
title ('Doppler Variance Term')
legend('location','south')
legend('CovFF\_data','CovFF\_prog','Residual')
grid on; axis tight; hold off
saveas(gcf,[outfile '_FFDiff'],figType)

% Spectrum of R/f Covariance

f                      = (1/(dtbar*nFrame))*(-nFrame/2:-1+nFrame/2);  % Doppler frequencies
pos                    = (1+nFrame/2:nFrame);                         % Positive frequencies
figure(214);clf
spect                  = 20*log10(abs(fftshift(fft(CovRF_data))));
plot(f(pos),spect(pos),'b')
hold on
spect                  = 20*log10(abs(fftshift(fft(CovRF_prog))));
plot(f(pos),spect(pos),'--b')
spect                  = 20*log10(abs(fftshift(fft(Adot_appr+CRFbar_appr))));
plot(f(pos),spect(pos),'r')
spect                  = 20*log10(abs(fftshift(fft(Adot_prog+CRFbar_prog))));
plot(f(pos),spect(pos),'--r')
spect                  = 20*log10(abs(fftshift(fft(Bdot_appr))));
plot(f(pos),spect(pos),'g')
spect                  = 20*log10(abs(fftshift(fft(Bdot_prog))));
plot(f(pos),spect(pos),'--g')
spect                  = 20*log10(abs(fftshift(fft(Bdot0))));
plot(f(pos),spect(pos),'--m')
title ('underscore_wanted','Interpreter','none')
title ([ifile ': Spectrum of R/f Regression - Approximate and Program'])
legend('location','southeast')
legend('CovRF\_data','CovRF\_prog','Adot\_appr+CRFbar\_appr','Adot\_prog+CRFbar\_prog','Bdot\_appr','Bdot\_prog','Bdot0')
xlabel('Frequency (Hz)')
ylabel('Spectrum of Covariance (dB)')
xlim([0 0.5])
ylim([-60 15])
grid on; hold off
saveas(gcf,[outfile '_covSpc'],figType)

figure(215);clf
spect                  = 20*log10(abs(fftshift(fft(phidot))));
plot(f(pos),spect(pos),'b')
hold on
spect                  = 20*log10(abs(fftshift(fft(omega))));
plot(f(pos),spect(pos),'r')
spect                  = 20*log10(abs(fftshift(fft(phidotp))));
plot(f(pos),spect(pos),'--b')
spect                  = 20*log10(abs(fftshift(fft(omegap))));
plot(f(pos),spect(pos),'--r')
title ('underscore_wanted','Interpreter','none')
title ([ifile ': Spectrum of Angle Rates'])
legend('location','southeast')
legend('phidot','omega','phidotp','omegap')
xlabel('Frequency (Hz)')
ylabel('Spectrum (dB)')
xlim([0 0.5])
ylim([-50 20])
grid on; hold off
saveas(gcf,[outfile '_angSpc'],figType)

figure(216);clf
B_Phi     = P*((phip-phi_M)./cos(phip)).^2;
B_Theta   = Q*((thetap-theta0_User)./cos(thetap)).^2;
B_Perfect = (B_Phi+B_Theta)/2;
plot(time,B_Phi,'b')
hold on
plot(time,B_Theta,'r')
plot(time,B_Perfect,'g')
title ('underscore_wanted','Interpreter','none')
title ([ifile ': B_Perfect Parts'])
xlabel('Time (s)')
ylabel('B')
legend('location','northeast')
legend('B\_Phi','B\_Theta','B\_Perfect')
axis tight; grid on; hold off
saveas(gcf,[outfile '_B_Perfect'],figType)

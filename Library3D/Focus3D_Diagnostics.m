%------------------------------------------------------------------------------------------------
%------------------------------------------------------------------------------------------------
%
%              START OF DIAGNOSTICS (Simulation cases only)
%
%---------------------------------------------------------------------------------------------
%---------------------------------------------------------------------------------------------
%
%              Start of Tangent Term Accuracy Study
%
% Illustrate and test the approximations used in the code. The term TanRF
% appears in the expression for the RF covariance and its square appears
% in the expression for the Doppler variance (i.e., the FF covariance).
% The other terms in these expressions involve the bsq and hsq ratios.
%
% The basic definition of 'the Tangent term' here is:
%
%             tan(phi)*phidot+tan(theta)*omega
%
% However, we can implement slightly different versions of this in the
% analytical expressions for the RF covariance and the Doppler variance
%
% We can compare the values of TanFF and TanRF^2 for the 'exact' solutions
% for aspect and tilt angles and for the 'approximate' expressions.

phip        = perf.phip;
phidotp     = perf.phidotp;
phidotdotp  = perf.phidotdotp;
thetap      = perf.thetap;
omegap      = perf.omegap;
omegadotp   = perf.omegadotp;

denome      = 1+bsq0*tan(phip).^2+hsq0*(tan(thetap)./cos(phip)).^2;

bterm1e     = bsq0*(tan(phip).*phidotp-tan(thetap).*omegap.*tan(phip).^2);

hterm1e     = hsq0*tan(thetap).*omegap./cos(phip).^2;

% This should be the exact value of [TanRFe = tan(phi)*phidot+tan(theta)*thetadot]
TanRFe      = -CovRF_raw.*denome+(bterm1e+hterm1e);

bterm2e     = bsq0*(phidotp-tan(thetap).*tan(phip).*omegap).^2;

hterm2e     = hsq0*(omegap./cos(phip)).^2;

% This should be the exact value of [TanFFe = TanRFe.^2]
TanFFe      = CovFF_raw.*denome-(bterm2e+hterm2e);

%---------------------------------------------------------------------------------------------
%---------------------------------------------------------------------------------------------

% Illustrate and test the approximations used in the code - approximations

denoma      = 1+bsq0*tan(phi0_User).^2+hsq0*(tan(theta0_User)./cos(phi0_User)).^2;

bterm1a     = bsq0*(tan(phi0_User).*phidotp-tan(theta0_User).*omegap.*tan(phi0_User).^2);

hterm1a     = hsq0*tan(theta0_User).*omegap./cos(phi0_User).^2;

% This should be the approximate value of [TanRFa = tan(phi)*phidot+tan(theta)*thetadot]
TanRFa      = -CovRF_raw.*denoma+bterm1a+hterm1a;

bterm2a     = bsq0*(phidotp-tan(theta0_User).*tan(phi0_User).*omegap).^2;

hterm2a     = hsq0*(omegap./cos(phi0_User)).^2;

% This should be the approximate value of [TanFFa = TanRFa.^2]
TanFFa      = CovFF_raw.*denoma-bterm2a-hterm2a;

% Plot 'exact' versions of the tangent term and its square from the
% analytical expressions for the CovRF and CovFF. Then plot the raw
% versions (without the bsq and hsq terms). This gives insight into the
% 'D' term used in evaluating the solution in decodeAB.

figure(201);clf
plot(time,TanFFe,'b')
hold on
plot(time,TanRFe.^2,'r')
plot(time,CovFF_raw,'g')
plot(time,CovRF_raw.^2,'--g')
xlabel('Time (s)')
ylabel('Doppler Variance')
title ('RF/FF Consistency - Exact Solution')
legend('location','south')
legend('TanFFe','TanRFe^2','CovFF\_raw','CovRF\_raw^2')
grid on; axis tight; hold off

% Replot these terms for the approximate solution

figure(202);clf
plot(time,TanFFa,'b')
hold on
plot(time,TanRFa.^2,'r')
xlabel('Time (s)')
ylabel('Doppler Variance')
title ('RF/FF Consistency - Approximate Solution')
legend('location','south')
legend('TanFFa','TanRFa^2')
grid on; axis tight; hold off

% Plot the RF covariance in the exact and approximate formulations

figure(203);clf
plot(time,TanRFe,'b')
hold on
plot(time,TanRFa,'r')
plot(time,TanRFe-TanRFa,'g')
xlabel('Time (s)')
ylabel('Range - Doppler Covariance')
title ('TanRF: Exact vs Approximate Solution')
legend('location','south')
legend('Exact','Approximation','Residual')
grid on; axis tight; hold off

fprintf(1,'\n Exact TanRF - Relative Std. Dev.:       %16.6f\n',std(TanFFe-TanRFe.^2)/std(TanFFe));
fprintf(1,  ' Approximate TanRF - Relative Std. Dev.: %16.6f\n',std(TanFFa-TanRFa.^2)/std(TanFFa));

%
%              End of Tangent Term Accuracy Study
%
%---------------------------------------------------------------------------------------------
%---------------------------------------------------------------------------------------------
%
%              Begin formulation of the main problem - here we need to
%              understand the separation of the covariance into the
%              A(linear) and B(quadratic) Taylor expansion terms for the
%              tangent functions.
%
% Illustrate approximate covariance expressions for the left-hand-side

Adot_appr   = P*tan(phi0_User)*phidotp+Q*tan(theta0_User)*omegap;

Bdot_appr   = P*sec(phi0_User)^2  *(phip-phi0_User)    .*phidotp+ ...
              Q*sec(theta0_User)^2*(thetap-theta0_User).*omegap;

CRFbar_appr = mean(Adot_appr+Bdot_appr);

Adot_appr   = Adot_appr-CRFbar_appr;

CovRF_appr  = Adot_appr+Bdot_appr+CRFbar_appr;

figure(204);clf
plot(time,Adot_appr,'b')
hold on
plot(time,Bdot_appr,'r')
plot(time,CRFbar_appr*ones(1,numel(time)),'g')
xlabel('Time (s)')
ylabel('Adot and Bdot')
title ('underscore_wanted','Interpreter','none')
title ('LHS Derivatives - Approximation')
legend('location','south')
legend('Adot\_appr','Bdot\_appr','CRFbar\_appr')
grid on; axis tight; hold off

%---------------------------------------------------------------------------------------------
%---------------------------------------------------------------------------------------------

% Compare fluctuations in the R-F covariance function with theory from
% the perfect motion model

CovRF_perf  = P*tan(phip).*phidotp+Q*tan(thetap).*omegap;

figure(205);clf
plot(time,-CovRF_data,'b')
hold on
plot(time,CovRF_perf,'r')
plot(time,-CovRF_data-CovRF_perf,'g')
xlabel('Time (s)')
ylabel('RF Covariance')
title ('underscore_wanted','Interpreter','none')
title ('RF Covariance - Data vs Perfect')
legend('location','south')
legend('Data','Perfect','Residual')
grid on; axis tight; hold off

figure(206);clf
plot(time,-CovRF_data,'b')
hold on
plot(time,CovRF_perf,'r')
plot(time,CovRF_appr,'k')
xlabel('Time (s)')
ylabel('RF Covariance')
title ('underscore_wanted','Interpreter','none')
title ('RF Covariance - Data vs Perfect vs Approximation')
legend('location','south')
legend('Data','Perfect','Approximation')
grid on; axis tight; hold off

figure(207);clf
RFScale = std(CovRF_data);
plot(time,(-CovRF_data-CovRF_perf)/RFScale,'g')
hold on
plot(time,(-CovRF_data-CovRF_appr)/RFScale,'--g')
xlabel('Time (s)')
ylabel('RF Covariance (Delta)')
title ('underscore_wanted','Interpreter','none')
title ('RF Covariance - Data-Perfect, Data-Approximation')
legend('location','south')
legend('Data-Perfect','Data-Approx')
grid on; axis tight; hold off

% Spectrum of R/f Regression

f           = (1/(dtbar*nFrame))*(-nFrame/2:-1+nFrame/2);  % Doppler frequencies
pos         = (1+nFrame/2:nFrame);                         % Positive frequencies

figure(208);clf
spect       = 20*log10(abs(fftshift(fft(CovRF_data))));
plot(f(pos),spect(pos),'b')
hold on
spect       = 20*log10(abs(fftshift(fft(CovRF_perf))));
plot(f(pos),spect(pos),'r')
spect       = 20*log10(abs(fftshift(fft(CovRF_appr))));
plot(f(pos),spect(pos),'k')
title ('underscore_wanted','Interpreter','none')
title ([ifile ': R/f Spectrum - Data, Perfect, Approximate'])
legend('location','southeast')
legend('CovRF\_data','CovRF\_perf','CovRF\_appr')
xlabel('Frequency (Hz)')
ylabel('Spectrum of Covariance (dB)')
xlim([0 0.5])
ylim([-60 15])
grid on; hold off

%
%              End formulation of the main problem
%
%---------------------------------------------------------------------------------------------
%---------------------------------------------------------------------------------------------
%
%              END OF DIAGNOSTICS (Simulation cases only)
%
%------------------------------------------------------------------------------------------------
%------------------------------------------------------------------------------------------------

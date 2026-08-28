function [B] = processSq_2(Bi,Asq,time,wavePeriod)

% This routine processes a time series that is supposed to be all positive
% but for which we have only the fluctuating part. It is assumed that we know
% the nominal period of the fluctuations and that the squared value is the
% second harmonic of this fluctuation. The algoritm does this by finding
% the local minima (within +/- one quarter of wavePeriod) and then smoothing
% this time series and subtracting it from the original time series. In
% normal use the smoothed minima function is negative so subtracting it
% brings the final minimum up to approximately zero.

N                  = numel(time);

dtbar              = mean(diff(time));

Navg               = 2+round(0.25*wavePeriod/dtbar);

Bmin               = zeros(1,N);

for k = 1+Navg:N-Navg
   Bmin(k) = min(Bi(k-Navg:k+Navg)-Asq(k-Navg:k+Navg));
end
Bmin(1:Navg)       = Bmin  (1+Navg);
Bmin(N-Navg+1:N)   = Bmin  (N-Navg);

Bmin               = lpfTaper(Bmin,dtbar,0.7/wavePeriod,0);

B                  = Bi-Bmin;

figure(223);clf
plot(time,Bi,'b')
hold on
plot(time,Asq,'r')
plot(time,B,'k')
plot(time,Bmin,'g')
xlabel('Time (s)')
ylabel('Tilt Angle Squared (rad^2)')
legend('location','north')
legend('Bi','Asq','B','Bmin')
grid on; axis tight; hold off

function [Skew,dopVar] = dopStats(CovRFa_Low,time,rs,fs,N,lambda2)

M      = numel(time);

Skew   = zeros(1,M);
dopVar = zeros(1,M);
CovRF  = zeros(1,M);

for kFrame = 1:M
    
   m              = 1:N(kFrame);
        
   r              = rs(m,kFrame);
   
   f              = fs(m,kFrame)*lambda2;
   
   if N(kFrame) > 3
      
      fc             = f+r*CovRFa_Low(kFrame);

      Skew(kFrame)   = skewness(fc);

      dopVar(kFrame) = mean(fc.*fc)-mean(fc)^2;

      CovRF(kFrame)  = -mean(f.*r)./mean(r.*r);
   
   end
   
end

CovRFa_Mod = CovRFa_Low;
CovRF_Diff = CovRFa_Mod-CovRF;

figure(2005);clf
plot(time,CovRFa_Mod,'b')
hold on
plot(time,CovRF,'r')
plot(time,CovRF_Diff,'g')
xlabel('Time (s)')
ylabel('Covariance')
legend('CovRF\_Mod','CovRF','CovRF\_Diff')
grid on; axis tight; hold off

% fprintf(1,'\n CovRF_Diff RMS: %13.6f\n',sqrt(mean(CovRF_Diff.^2)));

Skew   = c1smooth(Skew,12);

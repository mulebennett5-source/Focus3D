function [tgt,xyztrue,bsq0,hsq0,perf] = makeperfect(perf,deltat,lambda2,err,do_xyz)
%
% Make perfect file of target reports
%
ntimes        = round(perf.endtime/deltat);

% Load original unrotated target locations from ship definition file,
% ignoring cross section and target type
a5            = load(['Simulation' filesep perf.shipFile])';
xyztrue       = a5(2:4,:);

xyztrue(2,:)  = xyztrue(2,:)*perf.ThinShip;
xyztrue(3,:)  = xyztrue(3,:)*perf.ThinShip;

[Xv,Zv]       = rotate2xy(xyztrue(1,:),xyztrue(3,:));
xyztrue(1,:)  = Xv;
xyztrue(3,:)  = Zv;

bsq0          = var(xyztrue(2,:))/var(xyztrue(1,:));
hsq0          = var(xyztrue(3,:))/var(xyztrue(1,:));

fprintf(1,' True bsq0, hsq0: %11.8f %11.8f\n',bsq0,hsq0);

xyzp          = xyztrue;
for k = 1:3
   xyzp(k,:) = xyzp(k,:)-mean(xyzp(k,:));
end

fprintf(1,' True y2x, z2x:   %11.8f %11.8f\n',mean(xyzp(1,:).*xyzp(2,:))/var(xyzp(1,:)), ...
                                              mean(xyzp(1,:).*xyzp(3,:))/var(xyzp(1,:)));

nTarg         = numel(a5(1,:));

tgt           = zeros(ntimes*nTarg,6);

kk            = 0;

t             = deltat*(1:ntimes)-0.5*deltat;

for k = 1:ntimes
    
   for m = 1:nTarg
    
      kk        = kk+1;
        
      tgt(kk,1) = 60;                 % SNR (dB)
      tgt(kk,3) = 1;                  % Doppler width (Hz)
      tgt(kk,4) = t(k);               % Time (s)
      
   end

end

if do_xyz
   
   [r,rdot,rdotdot,perf] = getRStats(perf,t,xyztrue,ntimes,lambda2,deltat,do_xyz);

   rbar    = mean(r(:));
   rdotbar = mean(rdot(:));
   rfcov   = sum((r-rbar).*(rdot-rdotbar),1);
   figure(1011);clf
   plot(rfcov,'b')
   hold on
   title('RFCov from perfect input data')
   legend('RFCov')
   hold off; grid on; axis tight

   tgt(:,5)     = r(:);
   tgt(:,6)     = rdot(:);
   tgt(:,2)     = rdotdot(:);

   if perf.addNoise > 0

      rng('default')
      
      for k = 1:nTarg*ntimes

         rrr      = perf.addNoise*err.*randn(1,3);
         tgt(k,5) = tgt(k,5)+rrr(1);             % Range (m)
         tgt(k,6) = tgt(k,6)+rrr(2)/lambda2;     % Doppler (Hz)
         tgt(k,2) = tgt(k,2)+rrr(3)/lambda2;     % Acceleration (Hz/s)

      end

   end

else
   
   [~,~,~,perf] = getRStats(perf,t,xyztrue,ntimes,lambda2,deltat,do_xyz);

end

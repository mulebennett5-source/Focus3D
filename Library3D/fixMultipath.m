function [tgtout] = fixMultipath(tgt,MultipathFix)

% Two algorithms for fixing multipath detections
% 
% 1. Apply a Range/SNR filter, selecting the points farther than the last
%    quartile of range and filtering those with an SNR < 23 dB instead of
%    the standard 20 dB
%
% 2. Eliminating points at the far end that appear to be isolated in range

%--------------------------------------------------------------------------
%--------------------------------------------------------------------------

% % Implement the Range/SNR filter
% 
% s        = tgt(:,1);
% r        = tgt(:,5);
% rmax     = max(r);
% rmin     = min(r);
% rbar     = (rmax+rmin)/2;
% rdif     = rmax-rmin;
% rlim     = rmin+0.8*rdif;
% smax     = mean(s(r>rbar));
% smin     = mean(s(r<rbar));
% slim     = 23;
% 
% if phi0_User < 22*pi/180
%    
%    tgt2     = zeros(size(tgt));
%    k2       = 0;
%    ntgt0    = size(tgt,1);
%    for k = 1:ntgt0
%       if tgt(k,1) > slim || tgt(k,5) < rlim
%          k2         = k2+1;
%          tgt2(k2,:) = tgt(k,:);
%       end
%    end
%    tgt      = tgt2(1:k2,:);
%    ntgt     = size(tgt,1);
%    fprintf(1,'\n Initial and final targets after the Range/SNR filter: %10i %10i\n',ntgt0,ntgt);
% 
% end

%--------------------------------------------------------------------------
%--------------------------------------------------------------------------

% Implement the second algorithm for defense against multipath scattering

tgtout   = 0*tgt;
allTimes = unique(tgt(:,4));
ntgtout  = 0;
nstart   = 1;
nstart0  = 1;

% Loop over the unique times in the original target file

ntimes   = numel(allTimes);
rfix     = zeros(1,ntimes);
rnext    = zeros(1,ntimes);
top4     = zeros(4,ntimes);

n_fix1   = 0;
n_fix2   = 0;

for ktime = 1:ntimes

   % Select and sort by range in ascending order
   rtgts                           = tgt(tgt(:,4)==allTimes(ktime),5);
   [~,rsort]                       = sort(rtgts,'ascend');

   % Make a set of all variables for this group
   ttgts                           = zeros(numel(rsort),6);
   for kr = 1:numel(rsort)
      ttgts(kr,:) = tgt(rsort(kr)+nstart0-1,:);
   end

   % Advance the counter into the original array
   nstart0                         = nstart0+numel(rsort);

   % Apply the algorithm for editing the longest range detection
   
   n_add                           = size(ttgts,1);
   
   if numel(rsort) > 10
      
      top4(:,ktime) = ttgts(end-3:end,5);  % Save for disagnostic plot
      
      fsr           = ttgts(end,5)-ttgts(1,5);
      avgdifr       = fsr/(numel(rsort)-1);
      top2diff      = ttgts(end,5)-ttgts(end-1,5);
      nextdiff      = ttgts(end-1,5)-ttgts(end-2,5);
      
      % fprintf(1,'\n ktime, N, 0.1*fsr, 3*avgdifr: %10i %10.4f %10i %10.4f %10.4f %10.4f', ...
      %               ktime,ttgts(1,4),numel(rsort),0.1*fsr,3*avgdifr,top2dif);
      
      if top2diff > 3*avgdifr  % Choose three times the average delta-r
      
         n_add        = n_add-1;
         rfix(ktime)  = top2diff/avgdifr;
         rnext(ktime) = nextdiff/avgdifr;
         n_fix1       = n_fix1+1;
         
         % Check the second pair if required
         
         if MultipathFix > 1 && nextdiff > 3*avgdifr

            n_add        = n_add-1;
            rfix(ktime)  = rfix(ktime)+nextdiff/avgdifr;
            rnext(ktime) = (ttgts(end-2,5)-ttgts(end-3,5))/avgdifr;
            n_fix2       = n_fix2+1;

         end
            
      end
         
   end

   % Add this group of targets to the new array
   tgtout(nstart:nstart+n_add-1,:) = ttgts(1:n_add,:);

   % Advance the counter for output targets and the offset for the next
   % group
   ntgtout                         = ntgtout+n_add;
   nstart                          = nstart +n_add;

end

fprintf(1,'\n Number of multipath frames fixed, fraction:%10i %10i %10.4f\n', ...
              n_fix1,n_fix2,(n_fix1+n_fix2)/ntimes);

% Shorten output array to just the targets not edited
tgtout   = tgtout(1:ntgtout,:);

%--------------------------------------------------------------------------
%--------------------------------------------------------------------------

figure(1615);clf
plot(allTimes,rfix,'b')
hold on
plot(allTimes,rnext,'r')
title ('Multipath Fix')
legend('rfix','rnext')
xlabel('Time (s)')
ylabel('Range Fix Ratio')
axis tight; grid on; hold off

figure(1616);clf
plot(allTimes,top4(4,:),'b')
hold on
plot(allTimes,top4(3,:),'r')
plot(allTimes,top4(2,:),'g')
plot(allTimes,top4(1,:),'m')
title ('Multipath Fix')
legend('LastR','LastR-1','LastR-2','LastR-3')
xlabel('Time (s)')
ylabel('Range (m)')
axis tight; grid on; hold off

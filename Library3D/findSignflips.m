function [numgaps,left,right] = findSignflips(tsqout,time)

N         = numel(time);
SF        = zeros(1,N);

signflip  = 0;
klast     = -1;
tsqthresh = 0.6*mean(tsqout);
smidgen   = 0.02*tsqthresh;

% fprintf(1,'\n');
for k = 2:N-2
   if (k-klast) > 5 && tsqout(k-1)+smidgen > tsqout(k) && ...
                       tsqout(k+1)+smidgen > tsqout(k) && ...
                       tsqout(k)           < tsqthresh
      signflip = signflip+1;
      SF(k)    = -signflip;
      SF(k+1)  = +signflip;
      klast    = k;
      % fprintf(1,' Time for signflip:   %7i %8.2f %8.4f\n',signflip,time(k),tsqout(k)/tsqthresh);
   end
end

% Define gaps between zero values of theta

numgaps   = max(SF(1,:))-1;
left      = zeros(1,numgaps);
right     = zeros(1,numgaps);

kgap      = 1;
for k = 1:N
   if SF(k) == kgap; left(kgap) = k; kgap = kgap+1; end
   if kgap > numgaps; break; end
end

kgap      = 1;
for k = 1:N
   if SF(k) == -kgap-1; right(kgap) = k; kgap = kgap+1; end
   if kgap > numgaps; break; end
end

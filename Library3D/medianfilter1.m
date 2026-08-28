function out = medianfilter1(d,n)

% d: Values to be filtered
% n: Maximum excursion for filter

% Apply a 1-dimensional median filter with maximum excursion n, conditional
% on outlier determination

M      = numel(d);
out    = d;

if n == 0; return; end
   
%--------------------------------------------------------------------------

% Find an estimate of the local median using 3 times the maximum excursion
md     = zeros(1,M);
for k = 1:M
   kfirst = max(1,k-3*n);
   klast  = min(M,k+3*n);
   md(k)  = median(abs(d(kfirst:klast)));
end

% Replace outliers from 3 times the the local median with the median over
% the maximum excursion
for k = 1:M
   kfirst = max(1,k-n);
   klast  = min(M,k+n);
   if abs(abs(d(k))-md(k)) > 3*md(k)
      out(k) = median(d(kfirst:klast));
   end
end

%--------------------------------------------------------------------------

% Filter outliers from the median time difference
meddif = median(abs(diff(out)));
medlim = 3*meddif;

% Special case for first point
if abs(out(2)-out(1)) > medlim
   out(1) = 2*out(2)-out(3);
end

% Special case for last point
if abs(out(M)-out(M-1)) > medlim
   out(M) = 2*out(M-1)-out(M-2);
end

% Interior points
for k = 2:M-1
   if abs(out(k)-out(k-1)) > medlim && abs(out(k+1)-out(k)) > medlim
      out(k) = (out(k-1)+out(k+1))/2;
   end
end
 
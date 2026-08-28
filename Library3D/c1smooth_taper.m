function c = c1smooth_taper(c,niters,ntaper,amplify)

n     = numel(c);

% Taper the ends
taper = ones(1,n);

if ntaper > 0
   for k = 1:ntaper
      wtaper       = (1+cos(pi*(k-ntaper)/ntaper))/2;
      taper(k)     = wtaper;
      taper(n+1-k) = wtaper;
   end
end

% Smooth complex time series niters times with a three point smoother

czero = c;

b     = c;

k     = 2:n-1;

if niters > 0

   for iter = 1:niters
        
      b(k) = 0.25*(c(k+1)+c(k-1)+2.0*c(k));
        
      c(k) = 0.25*(b(k+1)+b(k-1)+2.0*b(k));
                
   end
    
end

c     = c.*taper*amplify+czero.*(1-taper);

c(1)  = 2*c(2)-c(3);
c(n)  = 2*c(n-1)-c(n-2);

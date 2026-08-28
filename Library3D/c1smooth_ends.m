function c = c1smooth_ends(c,niters)

n    = numel(c);

% Smooth complex time series niters times with a three point smoother

b    = c;
b(1) = 2*b(2)-b(3);
b(n) = 2*b(n-1)-b(n-2);

c    = b;  % For no iterations just smooth ends

k    = 2:n-1;

if niters > 0

   for iter = 1:niters
        
      b(k) = 0.25*(c(k+1)+c(k-1)+2.0*c(k));
      b(1) = 2*b(2)-b(3);
      b(n) = 2*b(n-1)-b(n-2);
      
      c(k) = 0.25*(b(k+1)+b(k-1)+2.0*b(k));
      c(1) = 2*c(2)-c(3);
      c(n) = 2*c(n-1)-c(n-2);
                
   end
    
end

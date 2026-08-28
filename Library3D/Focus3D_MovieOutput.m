%------------------------------------------------------------------------------
%------------------------------------------------------------------------------

if mod(N_s,2); N_s = N_s-1; end  % Make even

% Find first and last frames for the 3-D parameters
for k = 1:N_s
   
   if time_s(k) < time(1)
      k1   = k;
   end
   
   if time_s(k) < time(end)
      kend = k;
   end
   
end

% Make number of active frames even
N_s        = kend+1-k1;
if mod(N_s,2); kend = kend-1; N_s = N_s-1; end

time_s     = time_s(k1:kend); % Use even number times

theta_s    = zeros(1,N_s);    % Tilt angle, interpolated
omega_s    = zeros(1,N_s);    % Rotation rate, interpolated
C_s        = zeros(9,N_s);    % Statistic arrays, interpolated
phi_s      = zeros(1,N_s);    % Unwrapped aspect angle, interpolated
phidot_s   = zeros(1,N_s);    % Time derivative of aspect angle, interpolated

for k = 1:N_s

   kfirst = 1;
   for kk = 1:nFrame
      if time(kk) < time_s(k)
         kfirst = kk;
      end
   end

   klast  = min(kfirst+1,nFrame);
   if kfirst == klast
        
      theta_s(k)  = theta(klast);
      omega_s(k)  = omega(klast);
      C_s(:,k)    = C(:,klast);
      phi_s(k)    = phi(klast);
      phidot_s(k) = phidot0(klast);
       
   else
        
      deltat      = (time_s(k)-time(kfirst))/(time(klast)-time(kfirst));
      if deltat < 0; deltat = 0; end
      if deltat > 1; deltat = 1; end
      
      theta_s(k)  = (1-deltat)*theta(kfirst)  + deltat*theta(klast);
      omega_s(k)  = (1-deltat)*omega(kfirst)  + deltat*omega(klast);
      C_s(:,k)    = (1-deltat)*C(:,kfirst)    + deltat*C(:,klast);
      phi_s(k)    = (1-deltat)*phi(kfirst)    + deltat*phi(klast);
      phidot_s(k) = (1-deltat)*phidot(kfirst) + deltat*phidot(klast);
       
   end

end

%------------------------------------------------------------------------------
%------------------------------------------------------------------------------

% ISAR intensity movie remapped into the imaging plane

if mod(do_xymovie,2) == 1
    
   rmd2avi_s(infile,outfile,nf,nr,k1+1,N_s-1+k1,4,time_s,phi_s,phidot_s,theta_s, ...
             omega_s,df,dr,lambda2);
    
end

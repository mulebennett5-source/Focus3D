   
   rsA_out    = 0*rsR;
   fsA_out    = 0*fsR;
   
   xyzvar     = zeros(5,nFrame);
   delta      = zeros(1,nFrame);
   for k = 1:nFrame
      
      m            = 1:NA(k);

      % Output - should be the same as rsA, fsA since this is just the inverse of the
      % fundamental rotation matrix
      rsA_out(m,k) = xyz(1,m,k)*cos(theta(k))*cos(phi(k))- ...
                     xyz(2,m,k)*cos(theta(k))*sin(phi(k))-xyz(3,m,k)*sin(theta(k));
      
      fsA_out(m,k) = xyz(1,m,k)*(-sin(theta(k))*cos(phi(k))*omega(k)-cos(theta(k))*sin(phi(k))*phidot(k))+ ...
                     xyz(2,m,k)*(+sin(theta(k))*sin(phi(k))*omega(k)-cos(theta(k))*cos(phi(k))*phidot(k))- ...
                     xyz(3,m,k)*cos(theta(k))*omega(k);
      
      fsA_out(m,k) = fsA_out(m,k)/lambda2;
      
      xyzvar(5,k)  = var(xyz(1,m,k)-xyz(4,m,k));
   
      % If the modeled variance of X is too large then blend X with
      % r/(cos(phi)*cos(theta))
      delta(k)     = sqrt(xyznoise(1,k)/(xyzvar(5,k)+xyznoise(1,k)));
      % xyz(1,m,k)   = delta(k)*xyz(4,m,k)+(1-delta(k))*xyz(1,m,k);
      
      for n = 1:3
         xyzvar(n,k) = max(var(xyz(n,m,k),0,2)-xyznoise(n,k),0.01*xyznoise(n,k));
      end
      
      xyzvar(4,k)  = sum(xyzvar(1:3,k));

   end

   % Penalize frames that are too far from the median x-variance
   medXVar = median(xyzvar(1,:));
   for k = 1:nFrame
      if abs(xyzvar(1,k)-medXVar) > 0.3*medXVar
         penalty         = 20*abs(xyzvar(1,k)-medXVar)/medXVar;
         xyznoise(1:4,k) = xyznoise(1:4,k)*penalty;
      end
   end
   
   figure(152);clf
   plot(time,(xyznoise(2,:)./xyznoise(3,:)).^0.2)
   xlabel('Time (sec)')
   ylabel('zBoost')
   title ('underscore_wanted','Interpreter','none')
   title ([ifile ': Z-Boost Ratio'])
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_zBoost'],figType)
   
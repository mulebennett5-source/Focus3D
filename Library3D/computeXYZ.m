function [xyz,condM,xyznoise,xyzerr] = computeXYZ(N,nFrame,filenumber,lambda2,rs,fs,as, ...
                                                  xyztrueR,theta,omega,omegadot,phi,    ...
                                                  phidot,phidotdot,rrrsd,BadFit)

% Invert the rotation matrix to get x, y and z and compute error bars on them. Also produce
% estimates of the ship length and the condition number of the matrix

condM    = zeros(1,nFrame);

if filenumber < 1
   xyzerr = zeros(4,nFrame);
else
   xyzerr = [];
end

% Displacements
xyz      = zeros(5,max(N),nFrame);  % Drydock coordinates
xyzR     = zeros(5,max(N),nFrame);  % Radar coordinates version

xyznoise = zeros(4,nFrame);
   
rrr      = zeros(3,1);

for k = 1:nFrame

   % Create 3 X 3 rotation matrix and its inverse relating the angle
   % information to the drydock XYZ coordinates
   
   [M,Minv]      = makeRotM(theta(k),omega(k),omegadot(k),phi(k),phidot(k),phidotdot(k),0);

   condM(k)      = cond(M); % Condition number - low is good, high is bad

   % Model-based estimate of error for x-y-z
   xyznoise(1,k) = (rrrsd(1)*Minv(1,1))^2+(rrrsd(2)*Minv(1,2))^2+(rrrsd(3)*Minv(1,3))^2;
   xyznoise(2,k) = (rrrsd(1)*Minv(2,1))^2+(rrrsd(2)*Minv(2,2))^2+(rrrsd(3)*Minv(2,3))^2;
   xyznoise(3,k) = (rrrsd(1)*Minv(3,1))^2+(rrrsd(2)*Minv(3,2))^2+(rrrsd(3)*Minv(3,3))^2;
   
   xyznoise(4,k) = sum(xyznoise(1:3,k));  % All x-y-z (3-D location error)
   
   if ~isempty(BadFit)
      
      if BadFit(k) > 1; xyznoise(:,k) = xyznoise(:,k).*BadFit(k)^2; end
   
   end

   for m = 1:N(k)

      rrr(1)       = rs(m,k);
      rrr(2)       = fs(m,k)*lambda2;
      rrr(3)       = as(m,k)*lambda2;

      xyz(1:3,m,k) = Minv*rrr(:);
      
      % Thin ship approximation using time-dependent angles
      xyz(4,m,k)   = rs(m,k)/abs(cos(phi(k)))/abs(cos(theta(k)));

      % Thin ship approximation using mean angles
      xyz(5,m,k)   = rs(m,k)/abs(cos(mean(phi)))/abs(cos(mean(theta)));

   end
   
   %-----------------------------------------------------------------------
   %
   % Compute the XYZ positions in radar coordinates
   %
   % Elementary rotation matrix relating XYZ in two XYZ coordinate systems
   [RM,~]        = rotate3D(phi(k),theta(k));
   
   % Rotate the XYZ coordinates to the radar frame
   for m = 1:N(k)
      
      xyzR(1:3,m,k) = RM*xyz(1:3,m,k);
      
      xyzR(4,m,k)   = rs(m,k);

   end
   
   %-----------------------------------------------------------------------
   %
   % For perfect cases compute the actual errors
   %
   if filenumber < 1
      
      for n = 1:3
         tmp         = xyz(n,1:N(k),k)-xyztrueR(n,1:N(k),k);
         xyzerr(n,k) = var(tmp);
      end
      
      xyzerr(4,k) = sum(xyzerr(1:3,k));
   
   end

end    % k = 1:nFrame


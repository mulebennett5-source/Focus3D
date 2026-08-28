function [theta,omegadot] = processDeriv(omega,time,thmean)

% Estimate the integral of omega and its first derivative

M           = numel(time);

dt          = mean(diff(time));

%-----------------------------------------------------------------------------------------------
%-----------------------------------------------------------------------------------------------

% Compute integral, subject to defined mean

theta       = zeros(1,M);

% Start at zero and integrate to the end
for k = 2:M
   theta(k) = theta(k-1)+dt*(omega(k)+omega(k-1))/2;
end

% Override the mean value
theta       = theta-mean(theta)+thmean;

%-----------------------------------------------------------------------------------------------
%-----------------------------------------------------------------------------------------------

% Compute derivative

omegadot    = zeros(1,M);

for k = 2:M-1
   omegadot(k) = (omega(k+1)-omega(k-1))/(2*dt);
end

omegadot(1) = 2*((omega(2)-omega(1))/dt)  -0.5*((omega(3)-omega(1))/dt);
omegadot(M) = 2*((omega(M)-omega(M-1))/dt)-0.5*((omega(M)-omega(M-2))/dt);

omegadot    = c1smooth(omegadot,4);

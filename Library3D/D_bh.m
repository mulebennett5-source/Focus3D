function [D_bsq,D_hsq,dD_bsq,dD_hsq] = D_bh(theta,omega,phi,phidot)

%-------------------------------------------------------------------------------------

% Algebraic manipulation to simplify the full version of D - compute all but
% the bsq and hsq multipliers

D_bsq       =  phidot.^2.*(1+2*tan(phi).^2)             ...
              -2*tan(theta).*tan(phi).^3.*omega.*phidot ...
              -tan(theta).^2.*tan(phi).^2.*omega.^2;

D_hsq       =  omega.^2.*(1+2*tan(theta).^2)            ...
              +2*tan(phi).*tan(theta).*omega.*phidot;
    
D_hsq       = D_hsq./(cos(phi).^2);

%-------------------------------------------------------------------------------------

% Derivatives of D_bsq w.r.t. omega and phidot

N           = numel(D_bsq);

dD_bsq      = zeros(2,N);

dD_bsq(1,:) = -2*tan(theta).*tan(phi).^3.*phidot        ...
              -2*tan(theta).^2.*tan(phi).^2.*omega;

dD_bsq(2,:) =  2*phidot.*(1+2*tan(phi).^2)              ...
              -2*tan(theta).*tan(phi).^3.*omega;

%-------------------------------------------------------------------------------------

% Derivatives of D_hsq w.r.t. omega and phidot

dD_hsq      = zeros(2,N);

dD_hsq(1,:) =  2*omega.*(1+tan(theta).^2)               ...
              +2*tan(phi).*tan(theta).*phidot;


dD_hsq(2,:) =  2*tan(phi).*tan(theta).*omega;

dD_hsq      = dD_hsq./(cos(phi).^2);

function [g,h] = quadAB(A,B,phi_M,phi0_User,theta0_User,time,P,Q,Skew)

Phat                 = P*tan(phi_M)*cos(phi0_User);

% Quadratic coefficients
a                    = Q+(P*Q^2./Phat.^2)*sin(theta0_User)^2;
b                    = -2*A.*(P*Q./Phat.^2)*sin(theta0_User);
c                    = P*(A./Phat).^2-2*B;
bsq4ac               = b.^2-4*a.*c;

% b^2-4*a*c, limited to positive numbers
bsq4acLim            = max(0,bsq4ac);

%---------------------------------------------------------------------------------------------------
%---------------------------------------------------------------------------------------------------

hoffset              = -b./(2*a);

hsqrt                = sqrt(bsq4acLim)./(2*a);

% Flip the sign of odd gaps to account for switching directions
[numgaps,left,right] = findSignflips(bsq4acLim,time);
for kgap = 1:2:numgaps
   gap        = left(kgap):right(kgap);
   hsqrt(gap) = -hsqrt(gap);
end
if numgaps > 0 && mod(numgaps,2) == 0
   hsqrt(right(numgaps)+1:end) = -hsqrt(right(numgaps)+1:end);
end

% Compare the answers for both signs of the square root term
hpositive            = hoffset+hsqrt;
hnegative            = hoffset-hsqrt;

if ~isempty(Skew)
   
   % Compute derivative of both terms as an approximate proxy for the skew
   [SkewPos,~] = processDeriv(hpositive,time,0);
   [SkewNeg,~] = processDeriv(hnegative,time,0);
   
   % Correlation of the proxy terms with the measured skew
   corPos      = correlation(Skew,SkewPos);
   corNeg      = correlation(Skew,SkewNeg);
   
   % Choose the one with the highest correlation with the measured skew
   if corNeg > corPos
      h = hnegative;
   else
      h = hpositive;
   end
   
else
   
   % No basis for a choice so just take the negative root
   h           = hnegative;

end

% Back-substitute to get g
g                    = (A-Q*sin(theta0_User)*h)./Phat;

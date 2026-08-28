function [h2] = rotateRD(h,phi,phidot,theta,omega,magnify,df,dr,lambda2)

% This routine does a mapping from a range-Doppler image h, with Doppler
% cell size df and range cell size dr, to an output x-y image with pixel
% sizes in the range dimension of dr and cross-range of dr/magnify.

% Size of input array
[nf,nr] = size(h);

% Cross-range scale factor
xrscale = sqrt(phidot^2+omega^2)/lambda2;

% Desired output image cross range pixel
dr_out  = dr/magnify;

%--------------------------------------------------------------------------
%-------------------- Information Only ------------------------------------
%
% Input coordinates for the original range-Doppler image
r       = dr*(-nr/2:-1+nr/2);  %  Also the output range coordinate
f       = df*(-nf/2:-1+nf/2);  %  Not used but implicit in interpolation

fs      = 1/(dr_out*xrscale);  %  Output pixels in Hz
%
%-------------------- Information Only ------------------------------------
%--------------------------------------------------------------------------

% Force the edges of the input array to be zeroes so that any pixel that
% is outside the border gets mapped to one of these and then given a value
% of zero
h(1,:)  = 0;
h(:,1)  = 0;
h(nf,:) = 0;
h(:,nr) = 0;

% Center pixels in Doppler and range
nfc     = 1+nf/2;
nrc     = 1+nr/2;

% Set output array to zeroes
h2      = zeros(nf,nr);

cp      = cos(phi);
sp      = sin(phi);
ct      = cos(theta);
st      = sin(theta);

% Tilt of the image plane
tilt    = atan2(omega,phidot);
ctilt   = cos(tilt);
stilt   = sin(tilt);

for p = 1:nf      % Loop over output x-coordinate (same number as Doppler cells)

   % Cross image plane coordinate - combination of vertical and minor
   % horizontal coordinate
   xr = (p-nfc)*dr_out;
    
   xc = xr*ctilt*sign(cp);  % Need to swap the sign when range axis shifts direction
   z0 = xr*stilt;           % Vertical coordinate in the ship model
    
   for q = 1:nr  % Loop over output y-coordinate, the 'long' axis
        
      % Long axis coordinate (m)
      xl      = (q-nrc)*dr;
        
      % f0 and r0 are the pixel values for f and r that get mapped into the
      % p,q pixel in the output image
        
      r0      = (xl*ct*cp-xc*ct*sp-z0*st)/dr;
    
      f0      = ( (-st*cp*omega-ct*sp*phidot)*xl+ ...
                  ( st*sp*omega-ct*cp*phidot)*xc-z0*ct*omega ) / (lambda2*df);
        
      %------------------------------------------------------------------
      %
      % Apply linear interpolation, ignoring pixels calculated as outside
      % the original range-Doppler image
        
      xint    = f0+nfc;
      xx      = floor(xint);
       
      yint    = r0+nrc;
      yy      = floor(yint);
 
      if     xx < 1
         xleft  = 1;
         xright = 1;
         deltax = 0;
      elseif xx >= nf
         xleft  = nf;
         xright = nf;
         deltax = 0;
      else
         xleft  = xx;
         xright = xx+1;
         deltax = xint-xx;
      end
            
      if     yy < 1
         yleft  = 1;
         yright = 1;
         deltay = 0;
      elseif yy >= nr
         yleft  = nr;
         yright = nr;
         deltay = 0;
      else
         yleft  = yy;
         yright = yy+1;
         deltay = yint-yy;
      end
        
      %------------------------------------------------------------------
            
      % 2-D linear interpolation to get output array
      h2(p,q) = h(xleft,yleft)   * (1-deltax)*(1-deltay) + ...
                h(xleft,yright)  * (1-deltax)*deltay     + ...
                h(xright,yleft)  *    deltax *(1-deltay) + ...
                h(xright,yright) *    deltax *deltay;
        
   end  % Output y-coordinate (q)
    
end     % Output x-coordinate (p)

function h2 = rotate2(h,alpha,dxin,dyin,mxout,myout,dxout,dyout)

% Rotate a 2-D intensity image through alpha degrees

cosa    = cosd(alpha);
sina    = sind(alpha);

% Size of input array
[mx,my] = size(h);

% Set output array to zeroes
h2      = zeros(mxout,myout);

% Force the edges of the input array to be zeroes
h(1,:)  = 0;
h(:,1)  = 0;
h(mx,:) = 0;
h(:,my) = 0;

for p = 1:mxout      % Loop over output x-coordinate

   x = dxout*(p-(mxout-1)/2);
    
   for q = 1:myout  % Loop over output y-coordinate
        
      y       = dyout*(q-(myout-1)/2);
        
      xx      = (cosa*x-sina*y)/dxin;
      yy      = (sina*x+cosa*y)/dyin;
        
      xint    = xx+(mx-1)/2;
      pp      = floor(xint);
        
      yint    = yy+(my-1)/2;
      qq      = floor(yint);
        
      if     pp < 1
         pleft  = 1;
         pright = 1;
         deltax = 0;
      elseif pp >= mx
         pleft  = mx;
         pright = mx;
         deltax = 0;
      else
         pleft  = pp;
         pright = pp+1;
         deltax = xint-pp;
      end
            
      if     qq < 1
         qleft  = 1;
         qright = 1;
         deltay = 0;
      elseif qq >= my
         qleft  = my;
         qright = my;
         deltay = 0;
      else
         qleft  = qq;
         qright = qq+1;
         deltay = yint-qq;
      end
            
      % 2-D linear interpolation to get output array
      h2(p,q) = h(pleft,qleft)   * (1-deltax)*(1-deltay) + ...
                h(pleft,qright)  * (1-deltax)*deltay     + ...
                h(pright,qleft)  *     deltax*(1-deltay) + ...
                h(pright,qright) *     deltax*deltay;
        
   end  % Output y-coordinate
    
end     % Output x-coordinate

function rubber = rubberSheet(imageRef,imageAdd,maxOffset,Level)

%
% Method for rubber-sheeting for one dimension of a two dimensional array
% 
% image1      : Incremental image (smaller)
%
% image2      : Reference image (larger)
%
% maxOffset   : Maximum shift for first dimension (x)
%
% Level       : Algorithm option (1 for shift-only, 2 for shift and stretch)
%

% First dimensions of the reference and add images
nxRef      = size(imageRef,1);
nxAdd      = size(imageAdd,1);
if nxRef+2*maxOffset > nxAdd
   error('Incorrect sizes in rubberSheet')
end

% Initialize score and set default return value
maxScore   = 0;
rubber     = imageRef;
   
% Maximum number of x-pixels available for stretching
maxStretch = floor(nxAdd-nxRef-2*maxOffset)/2;
maxStretch = maxStretch-mod(maxStretch,4);
BaseOffset = (nxAdd-nxRef)/2;

if     Level == 1 % Shift only - no stretch
   
   for xOffset = -maxOffset:maxOffset

      imageInc = imageAdd(BaseOffset+1+xOffset:end-BaseOffset+xOffset,:);
      
      score    = sum(sum(imageRef.*image3));

      if score > maxScore
         maxScore = score;
         rubber   = imageInc;
      end
      
   end
   
elseif Level == 2 % Shift and stretch

   score = zeros(1+2*maxOffset,1+(2*maxStretch)/4);
   
   for xOffset = -maxOffset:maxOffset

      p = 1+maxOffset+xOffset;
      
      q = 0;
      
      for sOffset = -maxStretch:4:maxStretch
         
         q          = q+1;
         
         imageInc   = zeros(size(imageRef));
         
         for x = 1:nxRef
            dx            = sOffset/nxRef;
            xMid          = BaseOffset+xOffset+(x-0.5)+dx*(x-0.5-nxRef/2);
            xBot          = floor(xMid);
            xTop          = xBot+1;
            delta         = xMid-xBot;
            imageInc(x,:) = (1-delta)*imageAdd(xBot,:)+delta*imageAdd(xTop,:);
         end
         
         prod       = (imageRef-mean(imageRef(:))).*(imageInc-mean(imageInc(:)));
         
         score(p,q) = mean(prod(:))/(std(imageRef(:))*std(imageInc(:)));

         if score(p,q) > maxScore
            maxScore = score(p,q);
            pmax     = p;
            qmax     = q;
            rubber   = imageInc;
         end
      
      end
      
   end
   
end

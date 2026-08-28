function [prof,S] = frameRating(xyznoise,xyzvar,NA,minScore,maxGoodScore,nFrame,Skew,condM)

prof   = zeros(3,nFrame);

S      = zeros(3,nFrame);
P      = zeros(3,nFrame);

S(1,:) = NA.*(xyzvar(3,:)./xyznoise(3,:)).*(xyznoise(2,:)./xyznoise(3,:)).^0.2;
P(1,:) = 1./abs(Skew);

S(2,:) = NA.*(xyzvar(2,:)./xyznoise(2,:)).*(xyznoise(3,:)./xyznoise(2,:)).^0.2;
P(2,:) = abs(Skew);

S(3,:) = NA.*(xyzvar(2,:)+xyzvar(3,:))./(xyznoise(2,:)+xyznoise(3,:));
P(3,:) = condM;

for profMethod = 1:3
   S(profMethod,:) = c1smooth(S(profMethod,:),2);
end

for profMethod = 1:3
      
   good                 = zeros(1,nFrame);
   for k = 2:nFrame-1
      if (S(profMethod,k) > minScore)         && ...
          S(profMethod,k) > S(profMethod,k-1) && ...
          S(profMethod,k) > S(profMethod,k+1); good(k) = 1;
      end
      if     profMethod == 1
         good(k) = good(k) && S(1,k) > S(2,k) && S(1,k) > S(3,k);
      elseif profMethod == 2
         good(k) = good(k) && S(2,k) > S(1,k) && S(2,k) > S(3,k);
      elseif profMethod == 3
         good(k) = good(k) && S(3,k) > S(1,k) && S(3,k) > S(2,k);
      end
   end
         
   kProf              = 0;
   prof1              = zeros(1,nFrame);
   minP               = 1e6;
   kmin               = [];
   for k = 1:nFrame-1
      if good(k) == 0 && good(k+1) == 1; kProf = kProf+1; minP = 1e6; end
      if good(k) == 1
         if P(k) < minP; kmin = k; minP = P(k); end
      end
      if good(k+1) == 0 && kProf > 0 && ~isempty(kmin) ; prof1(kmin) = kProf; end
   end
   
   prof(profMethod,:) = prof1;

   %-----------------------------------------------------------------------
   
   % Limit the number of good frames to maxGoodScore
   numGood            = sum(prof(profMethod,:)>0);

   if numGood > maxGoodScore
   
      allGood   = zeros(1,numGood);
      indexGood = zeros(1,numGood);

      kk      = 0;
      for k = 1:nFrame
         if prof(profMethod,k)
            kk            = kk+1;
            allGood(kk)   = S(profMethod,k);
            indexGood(kk) = k;
         end
      end

      allGood = sort(allGood,'descend');

      % Renumber the new set of good frames
      for k = 1:maxGoodScore
         prof(profMethod,indexGood(k)) = k;
      end
            
      % Wipe out the unneeded frames
      for k = 1+maxGoodScore:numGood
         prof(profMethod,indexGood(k)) = 0;
      end

   end

end

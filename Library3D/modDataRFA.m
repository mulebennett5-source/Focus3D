function [rsR,fsR,asR,dwR,tsR,xyztrueR] = modDataRFA(rsA,fsA,asA,dwA,tsA,time,NA,xyztrue,lambda2)

% Interpolate target reports to the centers of the frames and then sort
% by range

[Nmax,nFrame] = size(rsA);

% Temporary values after interpolation but before sorting
rsA_r         = zeros(Nmax,nFrame);
fsA_r         = zeros(Nmax,nFrame);
asA_r         = zeros(Nmax,nFrame);
dwA_r         = zeros(Nmax,nFrame);
tsA_r         = zeros(Nmax,nFrame);

% Output values
rsR           = zeros(Nmax,nFrame);
fsR           = zeros(Nmax,nFrame);
asR           = zeros(Nmax,nFrame);
dwR           = zeros(Nmax,nFrame);
tsR           = zeros(Nmax,nFrame);

if ~isempty(xyztrue)
   xyztrueR = zeros(3,Nmax,nFrame);
else
   xyztrueR = [];
end

% Loop over frames, interpolating to the frame center and sorting by range
for k = 1:nFrame
   
   for m = 1:NA(k)

      tprime     = time(k)-tsA(m,k);
      fprime     = fsA(m,k)+tprime*asA(m,k);
      
      rsA_r(m,k) = rsA(m,k)+(fsA(m,k)+fprime)*tprime*lambda2/2;
      fsA_r(m,k) = fprime;
      asA_r(m,k) = asA(m,k);
      dwA_r(m,k) = dwA(m,k);
      tsA_r(m,k) = time(k);

   end
   
end

for k = 1:nFrame
   
   % Sort by range for this time, using only the index of the sort
   [~,rCell] = sort(rsA_r(1:NA(k),k),'ascend');
   
   % Apply the sorting results to all variables
   for m = 1:NA(k)
   
      rsR(m,k)        = rsA_r(rCell(m),k);
      fsR(m,k)        = fsA_r(rCell(m),k);
      asR(m,k)        = asA_r(rCell(m),k);
      dwR(m,k)        = dwA_r(rCell(m),k);
      tsR(m,k)        = tsA_r(rCell(m),k);
      
      if ~isempty(xyztrue); xyztrueR(:,m,k) = xyztrue(:,rCell(m)); end
   
   end
   
end

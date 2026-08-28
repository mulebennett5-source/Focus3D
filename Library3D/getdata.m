function [rs,fs,as,dw,ts,C,time,N,nFrame,nedit0,perf] = getdata(tgt,maxData,maxFrame,dtFrame,lambda2, ...
                                                                timeOffset,maxTime,filenumber,perf)

%---------------------------------------------------------------------------------------------------
%---------------------------------------------------------------------------------------------------

%           Set up arrays

currdata  = zeros(6,maxData);                              %  One frame of data

time      = zeros(1,maxFrame);                             %  Times for frames
N         = zeros(1,maxFrame);                             %  Number of points in each frame
C         = zeros(9,maxFrame);                             %  Fundamental stats

rs        = zeros(maxData,maxFrame);                       %  Range, Doppler, acceleration and
fs        = zeros(maxData,maxFrame);                       %  Doppler width points for plots
as        = zeros(maxData,maxFrame);
dw        = zeros(maxData,maxFrame);
ts        = zeros(maxData,maxFrame);

%---------------------------------------------------------------------------------------------------

% Determine the average number of data points per frame so we can
% set the limit for nDataMin

TotalTime = max(tgt(:,4));
mean_N    = size(tgt,1)*dtFrame/TotalTime;
nDataMin  = round(mean_N/4);                               %  Minimum number of points to run model

%---------------------------------------------------------------------------------------------------

% Implement Algorithm

currtime  = dtFrame+timeOffset;                            %  Time limit for first frame
nFrame    = 1;                                             %  Start again at frame 1
nData     = 0;                                             %  Counter for data lines in a frame
turnoff   = 0;                                             %  Reset bailout for max frames

nDataRead = 0;
nedit0    = 0;

while turnoff == 0 && nDataRead < size(tgt,1)
    
   nDataRead = nDataRead+1;
   data      = tgt(nDataRead,:);
        
   if     data(4) > timeOffset && data(4) <= currtime
                
      nData             = nData+1;
      currdata(:,nData) = data;
                
   elseif data(4) < timeOffset || data(4) > maxTime
    
   else
                
      if nData > nDataMin
                    
         mydata             = currdata(:,1:nData);            % Shorten to pulses read
         
         s                  = mydata(1,:)';                   %  SNR (dB)
         a                  = mydata(2,:)';                   %  Acceleration (Hz/sec)
         d                  = mydata(3,:)';                   %  Doppler width (Hz)
         t                  = mydata(4,:)';                   %  Time (s)
         r                  = mydata(5,:)';                   %  Range (m)
         f                  = mydata(6,:)';                   %  Doppler frequency (Hz)

         A                  = mean(a);
         R                  = mean(r);
         F                  = mean(f);
            
         if filenumber > 0                                    %  Don't edit perfect cases
                
            % Remove outliers
            stdr          = std(r);
            stdf          = std(f);
            meand         = mean(d);
            
            for k = 1:nData
               
               if abs(r(k)-R) > 3*stdr || ...
                  abs(f(k)-F) > 3*stdf || ...
                  d(k)        > 3*meand

                  a(k)   = A; r(k) = R; f(k) = F;
                  nedit0 = nedit0+1;
                  
               end
               
            end
                
         end

         %--------------------------------------------------------------------------

         % Calculate basic statistics

         A                  = mean_d(a,d,0);
         R                  = mean_d(r,d,0);
         F                  = mean_d(f,d,0);
         AA                 = mean_d(a.*a,d,0)-A^2;
         RR                 = mean_d(r.*r,d,0)-R^2;
         FF                 = mean_d(f.*f,d,0)-F^2;

         AR                 = mean_d(a.*r,d,0)-A*R;
         AF                 = mean_d(a.*f,d,0)-A*F;
         RF                 = mean_d(r.*f,d,0)-R*F;

         % If we cannot get enough points with 10 nominal frames
         % then just set the result to zeros
         if nFrame > 1 && currtime-time(nFrame-1) > 10*dtFrame
            nData_out = 0;
         else
            nData_out = nData;
         end

         % Save diagnostic information

         C(1,nFrame)        = AA;
         C(2,nFrame)        = RR;
         C(3,nFrame)        = FF;
         C(4,nFrame)        = AR;
         C(5,nFrame)        = AF;
         C(6,nFrame)        = RF;
         C(7,nFrame)        = AR/sqrt(AA*RR);                 % Correlation a,r
         C(8,nFrame)        = AF/sqrt(AA*FF);                 % Correlation a,f
         C(9,nFrame)        = RF/sqrt(RR*FF);                 % Correlation r,f

%---------------------------------------------------------------------------------------------------

         N(nFrame)          = nData_out;
         time(nFrame)       = mean(t(:));

         tprime             = t-time(nFrame);                 % Time offset to center of group
         fprime             = f-a.*tprime;                    % Doppler offset to center of group
         
         rs(1:nData,nFrame) = r-(fprime+f).*tprime*lambda2/2; % Time-corrected range
         fs(1:nData,nFrame) = fprime;                         % Time-corrected Doppler
         dw(1:nData,nFrame) = d;                              % Same Doppler wdith
         as(1:nData,nFrame) = a;                              % Same acceleration
         
         ts(1:nData,nFrame) = time(nFrame);                   % All targets have the same nominal time now
                
         nFrame             = nFrame+1;
         if nFrame > maxFrame
            turnoff = 1;
         end

         % Reset data line counter for new frame
         nData              = 1;
         currdata(:,1)      = data;

      end    %  if nData > nDataMin

      currtime = currtime+dtFrame;

   end	    %  if data(4) < currtime

end          %  while turnoff == 0

%---------------------------------------------------------------------------------------------------

% Shorten arrays to actual number of frames and maximum data points in a frame

nFrame    = nFrame-1;                     % Correct count for last
if mod(nFrame,2); nFrame = nFrame-1; end  % Even number of frames

N         = N(1:nFrame);                  % Shorten target count per frame
maxN      = max(N);                       % Max number of targets per frame

% Shorten all the arrays to the minimum
rs        = rs(1:maxN,1:nFrame);
fs        = fs(1:maxN,1:nFrame);
as        = as(1:maxN,1:nFrame);
dw        = dw(1:maxN,1:nFrame);
ts        = ts(1:maxN,1:nFrame);

time      = time(1:nFrame);
C         = C(:,1:nFrame);

% Do time interpolations for cases for which there is a perfect solution
if filenumber <= 9
   
   perftimes = unique(perf.time);
   dtime     = mean(diff(perftimes));
   
   % Find the perfect times that bracket the first time for this file.
   % k is chosen so that the time(1) is > perftimes(k) and < perftimes(k+1)
   % and the offset from perftimes(k) is delta*dtime.
   for k = 1:numel(perftimes)
      if time(1) >= perftimes(k) && time(1) < perftimes(k+1)
         ddtime = time(1)-perftimes(k);
         delta  = ddtime/dtime;
         break
      end
   end
   
   % Now interpolate all the perfect parameters and the nominal times to
   % this offset time. This process assumes that the mean time difference
   % for the perfect times and the actual times is the same.
   time       = zeros(1,nFrame);
   phip       = zeros(1,nFrame);
   phidotp    = zeros(1,nFrame);
   phidotdotp = zeros(1,nFrame);
   thetap     = zeros(1,nFrame);
   omegap     = zeros(1,nFrame);
   omegadotp  = zeros(1,nFrame);
   
   for m = 1:nFrame
   
      n             = m+k-1;
      time(m)       = (1-delta)*perf.time(n)+delta*perf.time(n+1);
      phip(m)       = (1-delta)*perf.phip(n)+delta*perf.phip(n+1);
      phidotp(m)    = (1-delta)*perf.phidotp(n)+delta*perf.phidotp(n+1);
      phidotdotp(m) = (1-delta)*perf.phidotdotp(n)+delta*perf.phidotdotp(n+1);
      thetap(m)     = (1-delta)*perf.thetap(n)+delta*perf.thetap(n+1);
      omegap(m)     = (1-delta)*perf.omegap(n)+delta*perf.omegap(n+1);
      omegadotp(m)  = (1-delta)*perf.omegadotp(n)+delta*perf.omegadotp(n+1);
   
   end
   
   perf.time          = time;
   perf.phip          = phip;
   perf.phidotp       = phidotp;
   perf.phidotdotp    = phidotdotp;
   perf.thetap        = thetap;
   perf.omegap        = omegap;
   perf.omegadotp     = omegadotp;

end

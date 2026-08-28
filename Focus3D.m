function Focus3D(varargin)

% Collect the number of arguments for scripts to use - the new Matlab
% does not let scripts see the internal variable 'nargin'
narginUse    = nargin;

% Introductory comments, default graphic parameters, define default program
% parameters and test cases
Focus3D_Introduction;

Focus3D_GetInputParameters;  % Get default parameters

%---------------------------------------------------------------------------------------------------
%---------------------------------------------------------------------------------------------------

% The program is set up to execute multiple files but normally only one
% is run at a time

%---------------------------------------------------------------------------------------------------
%---------------------------------------------------------------------------------------------------

% Loop over file numbers

% Log file for all cases
fidallname   = ['Focus3DAll' '_' sprintf('%i',firstfile)  '_' sprintf('%i',lastfile) ...
                             '_' sprintf('%i',UsePGAtgts) '_' sprintf('%i',Do3D) '.txt'];
fidall       = fopen(fidallname,'wt');
fprintf(fidall,' AutoRegistration: %10i\n',autoRegister);
fprintf(fidall,' Use PGA Targets:  %10i\n',UsePGAtgts);
fprintf(fidall,' Use Mean Angle:   %10i\n',UseMeanAngle);
fprintf(fidall,' Do3D:             %10i\n',Do3D);

% Text file for certain statistics
datname    = ['Focus3Ddat' '_' sprintf('%i',firstfile)  '_' sprintf('%i',lastfile) ...
                           '_' sprintf('%i',UsePGAtgts) '_' sprintf('%i',Do3D) '.txt'];
fiddat     = fopen(datname,'wt');

% Text file for frame statistics
framesname = ['Focus3Dframes' '_' sprintf('%i',firstfile)  '_' sprintf('%i',lastfile) ...
                              '_' sprintf('%i',UsePGAtgts) '_' sprintf('%i',Do3D) '.txt'];
fidframes  = fopen(framesname,'wt');

for filenumber = firstfile:lastfile

   fprintf(fidall,'\n ==========================  File Number: %4i  ===========================\n',filenumber);
   fprintf(     1,'\n ==========================  File Number: %4i  ===========================\n',filenumber);
   
   % Close all figures
   close all
   
   Focus3D_GetInputParameters;    % Get default parameters
   
   % Define test cases
   Focus3D_TestCases;             % Get file-specific parameters - can override default parameters
   
   % Set the signed value of the mean aspect angle to empty - if this is
   % not set later then the value of phi0_User is interpreted as the signed
   % value of the mean aspect. If phi0_Sign is set then it is used as the
   % mean aspect angle and the deviations are set to be consistent with it.
   phi0_Sign                = [];
   
   if filenumber <= 9
      Focus3D_GetTestInfo_Ideal;  % Simulated cases
   else
      Focus3D_GetTestInfo_Real;   % Real data
   end
   
   % Add an error term to the aspect for tests of aspect angle sensitivity
   phi0_User                = phi0_User+phi0ErrorDeg*pi/180;

   fprintf(     1,['\n File Name:        ' ifile '\n']);
   fprintf(fidall,['\n File Name:        ' ifile '\n\n']);
   
   %------------------------------------------------------------------------------------------------
   %------------------------------------------------------------------------------------------------

   %               Data covariance functions

   if doFortranTgts && filenumber > 9  % New data input routine
   
      [nr,nf,dr,df,efghz,~,dbinc,prf,naskip,~,nspt,color] = parse_logFile([infile '.log']);
   
      % Derived parameters

      tint             = naskip*nspt/prf;                %  ISAR integration time
      
      lambda2          = 0.3/efghz/2;                    %  Half-wavelength
   
      % Define error bars on r, rdot, rdotdot for analysis of xyz errors
      rrrsd            = zeros(1,3);
      rrrsd(1)         = dr/4;                           % One quarter range pixel
      rrrsd(2)         = lambda2*0.25*(1/tint);          % One quarter Doppler pixel
      rrrsd(3)         = lambda2*0.25*(1/tint)/(tint/2); % Doppler error over tint/2
   
      perf             = [];
      
      %---------------------------------------------------------------------------------------------

      % Read covariance and target input from the Fortran ISAR processor - Float32
      fidgta           = fopen([infile '.gta'],'rb');
      b                = dir([infile '.gta']);
      nFrame           = floor(b.bytes/(4*14));
      gta              = zeros(14,nFrame);
      for k = 1:nFrame
         if feof(fidgta); break; end
         gta(:,k) = fread(fidgta,14,'float32');
      end
      
      % Fortran inputs for acceleration derivatives wrt range and
      % Doppler from the Global Motion Model
      gmm              = load([infile '.gmm'],'-ascii');
      gmm              = gmm';

      gtime            = gmm(3,:);
      argmm            = lambda2*gmm(8,:);
      afgmm            = gmm(9,:);

      % Find the limits to the covariance variables that cover the times for
      % the GMM data
      
      gtimefirst       = gtime(1);
      gtimelast        = gtime(end);
      kfirst           = 0;
      klast            = 0;
      for k = 1:size(gta,2)
         if gta(3,k) > gtimefirst; kfirst = k; end
         if kfirst > 0; break; end
      end
      for k = 1:size(gta,2)
         if gta(3,k) < gtimelast;  klast  = k; end
      end
      gta              = gta(:,kfirst:klast);
      nFrame           = klast-kfirst+1;

      % Offset into the target reports to be consistent with the GMM data
      NA               = round(gta(1,:));
      if kfirst == 1
         ktgtoff = 0;
      else
         ktgtoff = sum(NA(1:kfirst-1));
      end
      
      % Shorten the data to a factor of 12 time steps - this allows for
      % downsampling by 2 or 3 (UseLowPass) and leaving an even result
      mod12            = mod(size(gta,2),12);
      if mod12; gta = gta(:,1:end-mod12); nFrame = nFrame-mod12; end
      
      NA               = round(gta(1,:));
      nedit0f          = sum(round(gta(2,:)));
      time             = gta(3,:);
      rfcov            = gta(4,:);
      ffcov            = gta(5,:);
      rrcov            = gta(6,:);
      racov            = gta(7,:);
      facov            = gta(8,:);
      aacov            = gta(9,:);

      skewF            = gta(10,:);

      rmin             = gta(11,:);
      rmax             = gta(12,:);
      
      fprintf(     1,'\n Raw RMS Doppler (Hz):       %8.4f\n',sqrt(mean(ffcov)));
      fprintf(fidall,'\n Raw RMS Doppler (Hz):       %8.4f\n',sqrt(mean(ffcov)));
      
      % Fortran inputs for Doppler and acceleration are in Hertz - change to
      % m/s, m/s^2
      arf              = lambda2*gta(13,:);
      aff              = gta(14,:);

      %---------------------------------------------------------------------------------------------
      
      % Read the target reports

      tgts             = load([infile '.tgt'],'-ascii');
   
      % Reformat the target reports into frame arrays for use here

      tgtmax           = max(NA);

      nFrame0          = nFrame;
      
      ss               = zeros(tgtmax,nFrame0);
      as               = zeros(tgtmax,nFrame0);
      ds               = zeros(tgtmax,nFrame0);
      ts               = zeros(tgtmax,nFrame0);
      rs               = zeros(tgtmax,nFrame0);
      fs               = zeros(tgtmax,nFrame0);

      ktgt             = 0+ktgtoff;
      tsstd            = zeros(1,nFrame);
      for k = 1:nFrame

         for kk = 1:NA(k)

            ktgt     = ktgt+1;
            
            ss(kk,k) = tgts(ktgt,1);
            as(kk,k) = tgts(ktgt,2);
            ds(kk,k) = tgts(ktgt,3);
            ts(kk,k) = tgts(ktgt,4);
            rs(kk,k) = tgts(ktgt,5);
            fs(kk,k) = tgts(ktgt,6);

         end
      
         % Check - This should be nearly zero since all targets for a frame
         % should have the same time
         tsstd(k) = std(ts(1:NA(k),k));

      end
      
      %---------------------------------------------------------------------------------------------
      %---------------------------------------------------------------------------------------------
      %
      % Check that the logic rearranging the order for the two-parameter
      % regression formulas is correct
      %
      % Formulas for ar, af according to the notes of Feb. 7, 2013 with
      % flipped signs for numerators and denominators
      determ1          = rrcov.*ffcov-rfcov.^2;
      ar1              = lambda2*(ffcov.*racov-rfcov.*facov)./determ1;
      af1              = (rrcov.*facov-rfcov.*racov)./determ1;

      % Formulas for ar, af after dividing numerator and denominator by
      % rrcov^2
      determ2          = (ffcov./rrcov)-(rfcov./rrcov).^2;
      ar2              = lambda2*((ffcov./rrcov).*(racov./rrcov)- ...
                                  (rfcov./rrcov).*(facov./rrcov))./determ2;
      af2              = ((facov./rrcov)-(rfcov./rrcov).*(racov./rrcov))./determ2;

      % Formulas for ar, af after multiplying numerator and denominator by
      % lambda2^2
      determ3          = (lambda2^2)*((ffcov./rrcov)-(rfcov./rrcov).^2);
      ar3              = (lambda2^3)*((ffcov./rrcov).*(racov./rrcov)-(rfcov./rrcov).*(facov./rrcov))./determ3;
      af3              = (lambda2^2)*((facov./rrcov)-(rfcov./rrcov).*(racov./rrcov))./determ3;

      % fprintf(1,'\n %20.16f %20.16f %20.16f %20.16f\n', ...
      %               std(ar3-ar2),std(ar2-ar1),std(af3-af2),std(af2-af1));
      
      %---------------------------------------------------------------------------------------------
      
      % Now apply the results of the above math checks
       
      CovRF_raw        = lambda2*  rfcov./rrcov;
      CovFF_raw        = lambda2^2*ffcov./rrcov;
      CovRR_raw        = rrcov;
      CovRA_raw        = lambda2*  racov./rrcov;
      CovFA_raw        = lambda2^2*facov./rrcov;
      CovAA_raw        = lambda2^2*aacov./rrcov;

      % Final answer for ar, af using m/s and local definitions
      Determ_raw       = CovFF_raw-CovRF_raw.^2;
      ar_raw           = (CovFF_raw.*CovRA_raw-CovRF_raw.*CovFA_raw)./Determ_raw;
      af_raw           = (CovFA_raw-CovRF_raw.*CovRA_raw)./Determ_raw;
      
      %---------------------------------------------------------------------------------------------
      %---------------------------------------------------------------------------------------------
      
      % Options for doing a low pass filter of the inputs
      
      % The default for UseLowPass is 2, the 2-to-1 downsample. However,
      % UseLowPass = 3, the 3-1 downsample, is also good.
       
      if     UseLowPass == 2

         % Do a 2-to-1 downsample of the covariance estimates and the targets
         
         rfcov2 = zeros(1,nFrame/2);
         ffcov2 = zeros(1,nFrame/2);
         rrcov2 = zeros(1,nFrame/2);
         racov2 = zeros(1,nFrame/2);
         facov2 = zeros(1,nFrame/2);
         aacov2 = zeros(1,nFrame/2);
         time2  = zeros(1,nFrame/2);
         arf2   = zeros(1,nFrame/2);
         aff2   = zeros(1,nFrame/2);

         for k = 1:nFrame/2

            rfcov2(k) = mean(rfcov(2*k-1:2*k));
            ffcov2(k) = mean(ffcov(2*k-1:2*k));
            rrcov2(k) = mean(rrcov(2*k-1:2*k));
            racov2(k) = mean(racov(2*k-1:2*k));
            facov2(k) = mean(facov(2*k-1:2*k));
            aacov2(k) = mean(aacov(2*k-1:2*k));
            time2(k)  = mean(time(2*k-1:2*k));
            arf2(k)   = mean(arf(2*k-1:2*k));
            aff2(k)   = mean(aff(2*k-1:2*k));

         end
         
         rfcov  = rfcov2;
         ffcov  = ffcov2;
         rrcov  = rrcov2;
         racov  = racov2;
         facov  = facov2;
         aacov  = aacov2;
         nFrame = nFrame/2;
         time   = time2;
         arf    = arf2;
         aff    = aff2;

         ss2    = zeros(2*tgtmax,nFrame);
         as2    = zeros(2*tgtmax,nFrame);
         ds2    = zeros(2*tgtmax,nFrame);
         ts2    = zeros(2*tgtmax,nFrame);
         rs2    = zeros(2*tgtmax,nFrame);
         fs2    = zeros(2*tgtmax,nFrame);

         NA2    = zeros(1,nFrame);

         for k = 1:nFrame
         
            k0     = 2*k-1;

            NA2(k) = NA(k0)+NA(k0+1);
            
            % First block
            ss2(1:NA(k0),k)        = ss(1:NA(k0),k0);
            as2(1:NA(k0),k)        = as(1:NA(k0),k0);
            ds2(1:NA(k0),k)        = ds(1:NA(k0),k0);
            ts2(1:NA(k0),k)        = ts(1:NA(k0),k0);
            rs2(1:NA(k0),k)        = rs(1:NA(k0),k0);
            fs2(1:NA(k0),k)        = fs(1:NA(k0),k0);

            % Second block
            ss2(1+NA(k0):NA2(k),k) = ss(1:NA(k0+1),k0+1);
            as2(1+NA(k0):NA2(k),k) = as(1:NA(k0+1),k0+1);
            ds2(1+NA(k0):NA2(k),k) = ds(1:NA(k0+1),k0+1);
            ts2(1+NA(k0):NA2(k),k) = ts(1:NA(k0+1),k0+1);
            rs2(1+NA(k0):NA2(k),k) = rs(1:NA(k0+1),k0+1);
            fs2(1+NA(k0):NA2(k),k) = fs(1:NA(k0+1),k0+1);
         
         end

         NA = NA2;
         ss = ss2; as = as2; ds = ds2; ts = ts2; rs = rs2; fs = fs2;
               
      elseif UseLowPass == 3

         % Do a 3-to-1 downsample of the covariance estimates and the targets
         
         rfcov3 = zeros(1,nFrame/3);
         ffcov3 = zeros(1,nFrame/3);
         rrcov3 = zeros(1,nFrame/3);
         racov3 = zeros(1,nFrame/3);
         facov3 = zeros(1,nFrame/3);
         aacov3 = zeros(1,nFrame/3);
         time3  = zeros(1,nFrame/3);
         arf3   = zeros(1,nFrame/3);
         aff3   = zeros(1,nFrame/3);

         for k = 1:nFrame/3

            rfcov3(k) = mean(rfcov(3*k-2:3*k));
            ffcov3(k) = mean(ffcov(3*k-2:3*k));
            rrcov3(k) = mean(rrcov(3*k-2:3*k));
            racov3(k) = mean(racov(3*k-2:3*k));
            facov3(k) = mean(facov(3*k-2:3*k));
            aacov3(k) = mean(aacov(3*k-2:3*k));
            time3(k)  = mean(time(3*k-2:3*k));
            arf3(k)   = mean(arf(3*k-2:3*k));
            aff3(k)   = mean(aff(3*k-2:3*k));

         end
         
         rfcov  = rfcov3;
         ffcov  = ffcov3;
         rrcov  = rrcov3;
         racov  = racov3;
         facov  = facov3;
         aacov  = aacov3;
         nFrame = nFrame/3;
         time   = time3;
         arf    = arf3;
         aff    = aff3;
      
         ss3    = zeros(3*tgtmax,nFrame);
         as3    = zeros(3*tgtmax,nFrame);
         ds3    = zeros(3*tgtmax,nFrame);
         ts3    = zeros(3*tgtmax,nFrame);
         rs3    = zeros(3*tgtmax,nFrame);
         fs3    = zeros(3*tgtmax,nFrame);
      
         NA3    = zeros(1,nFrame);

         for k = 1:nFrame
         
            k0                    = 3*k-2;

            NA3(k)                 = NA(k0)+NA(k0+1)+NA(k0+2);
            
            % First block
            ss2(1:NA(k0),k)        = ss(1:NA(k0),k0);
            as2(1:NA(k0),k)        = as(1:NA(k0),k0);
            ds2(1:NA(k0),k)        = ds(1:NA(k0),k0);
            ts2(1:NA(k0),k)        = ts(1:NA(k0),k0);
            rs2(1:NA(k0),k)        = rs(1:NA(k0),k0);
            fs2(1:NA(k0),k)        = fs(1:NA(k0),k0);

            % Second block
            NA3End                 = NA(k0)+NA(k0+1);
            
            ss3(1+NA(k0):NA3End,k) = ss(1:NA(k0+1),k0+1);
            as3(1+NA(k0):NA3End,k) = as(1:NA(k0+1),k0+1);
            ds3(1+NA(k0):NA3End,k) = ds(1:NA(k0+1),k0+1);
            ts3(1+NA(k0):NA3End,k) = ts(1:NA(k0+1),k0+1);
            rs3(1+NA(k0):NA3End,k) = rs(1:NA(k0+1),k0+1);
            fs3(1+NA(k0):NA3End,k) = fs(1:NA(k0+1),k0+1);
         
            % Third block

            ss3(1+NA3End:NA3(k),k) = ss(1:NA(k0+2),k0+2);
            as3(1+NA3End:NA3(k),k) = as(1:NA(k0+2),k0+2);
            ds3(1+NA3End:NA3(k),k) = ds(1:NA(k0+2),k0+2);
            ts3(1+NA3End:NA3(k),k) = ts(1:NA(k0+2),k0+2);
            rs3(1+NA3End:NA3(k),k) = rs(1:NA(k0+2),k0+2);
            fs3(1+NA3End:NA3(k),k) = fs(1:NA(k0+2),k0+2);
         
         end

         NA = NA3;
         ss = ss3; as = as3; ds = ds3; ts = ts3; rs = rs3; fs = fs3;
               
      end

      %---------------------------------------------------------------------------------------------

      % Repeat the definitions of the raw variables if necessary
      
      if UseLowPass > 0
	  
         CovRF_raw        = lambda2*  rfcov./rrcov;
         CovFF_raw        = lambda2^2*ffcov./rrcov;
         CovRR_raw        = rrcov;
         CovRA_raw        = lambda2*  racov./rrcov;
         CovFA_raw        = lambda2^2*facov./rrcov;
         CovAA_raw        = lambda2^2*aacov./rrcov;
		 
      end
	  
      %---------------------------------------------------------------------------------------------
      
      % For data cases remove global mean range

      if filenumber > 0
         
         rsbar = sum(rs(:))/sum(NA); % Assumes zeroes in non-target positions
         
         % Remove mean from only actual target reports
         for kt = 1:nFrame
            for ktgt = 1:NA(kt)
               rs(ktgt,kt) = rs(ktgt,kt) - rsbar;
            end
         end
         
      else
         
         rsbar = 0;
      
      end
         
      % No aggregation - just copy the data into the 'A' arrays
      asA              = as;
      dsA              = ds;
      tsA              = ts;   
      rsA              = rs;
      fsA              = fs;
      
      % Zero out accelerations for test of methods that are image-based
      if NoAccel; asA(:) = 0; end
      
      xyztrue          = [];
      
      % Interpolate in time and sort by range
      [rsR,fsR,asR,dwR,tsR,xyztrueR] = modDataRFA(rsA,fsA,asA,dsA,tsA,time,NA,xyztrue,lambda2);

      if doFortranTgts == 2
      
         % Re-calculate estimates of the covariances the way that GETACC does
         tgtmax4          = tgtmax+4;
         asG              = zeros(tgtmax4,nFrame);
         rsG              = zeros(tgtmax4,nFrame);
         fsG              = zeros(tgtmax4,nFrame);
   
         rfG0             = zeros(1,nFrame);
         rrG0             = zeros(1,nFrame);
         ffG0             = zeros(1,nFrame);
         raG0             = zeros(1,nFrame);
         faG0             = zeros(1,nFrame);
         aaG0             = zeros(1,nFrame);

         rfG              = zeros(1,nFrame);
         rrG              = zeros(1,nFrame);
         ffG              = zeros(1,nFrame);
         raG              = zeros(1,nFrame);
         faG              = zeros(1,nFrame);
         aaG              = zeros(1,nFrame);

         for kt = 1:nFrame
         
            % Load the actual target reports
            for ktgt = 1:NA(kt)
               rsG(ktgt,kt) = rsR(ktgt,kt);
               fsG(ktgt,kt) = fsR(ktgt,kt);
               asG(ktgt,kt) = asR(ktgt,kt);
            end
         
            % Fill the ghost target positions with the average acceleration
            rsGmin           = min(rsG(:,kt));
            rsGmax           = max(rsG(:,kt));
            fsGmin           = min(fsG(:,kt));
            fsGmax           = max(fsG(:,kt));
   
            asBar            = mean(asR(1:NA(kt),kt));
   
            asG(NA(kt)+1,kt) = asBar; rsG(NA(kt)+1,kt) = rsGmin; fsG(NA(kt)+1,kt) = fsGmin;
            asG(NA(kt)+2,kt) = asBar; rsG(NA(kt)+2,kt) = rsGmin; fsG(NA(kt)+2,kt) = fsGmax;
            asG(NA(kt)+3,kt) = asBar; rsG(NA(kt)+3,kt) = rsGmax; fsG(NA(kt)+3,kt) = fsGmin;
            asG(NA(kt)+4,kt) = asBar; rsG(NA(kt)+4,kt) = rsGmax; fsG(NA(kt)+4,kt) = fsGmax;
   
            % Calculate the original statistics for comparison
            rfG0(kt)         = mean(rsG(1:NA(kt)+0,kt).*fsG(1:NA(kt)+0,kt));
            rrG0(kt)         = mean(rsG(1:NA(kt)+0,kt).*rsG(1:NA(kt)+0,kt));
            ffG0(kt)         = mean(fsG(1:NA(kt)+0,kt).*fsG(1:NA(kt)+0,kt));
            raG0(kt)         = mean(rsG(1:NA(kt)+0,kt).*asG(1:NA(kt)+0,kt));
            faG0(kt)         = mean(fsG(1:NA(kt)+0,kt).*asG(1:NA(kt)+0,kt));
            aaG0(kt)         = mean(asG(1:NA(kt)+0,kt).*asG(1:NA(kt)+0,kt));
   
            % Calculate the estimated statistics for the enhanced set of targets
            rfG(kt)          = mean(rsG(1:NA(kt)+4,kt).*fsG(1:NA(kt)+4,kt));
            rrG(kt)          = mean(rsG(1:NA(kt)+4,kt).*rsG(1:NA(kt)+4,kt));
            ffG(kt)          = mean(fsG(1:NA(kt)+4,kt).*fsG(1:NA(kt)+4,kt));
            raG(kt)          = mean(rsG(1:NA(kt)+4,kt).*asG(1:NA(kt)+4,kt));
            faG(kt)          = mean(fsG(1:NA(kt)+4,kt).*asG(1:NA(kt)+4,kt));
            aaG(kt)          = mean(asG(1:NA(kt)+4,kt).*asG(1:NA(kt)+4,kt));
   
         end
      
         % Ar and Af for the original data
         determ0          = rrG0.*ffG0-rfG0.^2;
         ar0              = lambda2*(ffG0.*raG0-rfG0.*faG0)./determ0;
         af0              = (rrG0.*faG0-rfG0.*raG0)./determ0;

         % Ar and Af for the enhanced data
         determ4          = rrG.*ffG-rfG.^2;
         ar4              = lambda2*(ffG.*raG-rfG.*faG)./determ4;
         af4              = (rrG.*faG-rfG.*raG)./determ4;

         figure(7051);clf
         plot(time,arf,'b')
         hold on
         plot(time,ar0,'r')
         plot(time,ar4,'g')
         plot(gtime,argmm,'k')
         title ('doFortranTgts = 2')
         legend('arf','ar0','ar4','argmm')
         axis tight; grid on; hold off
         
         figure(7052);clf
         plot(time,aff,'b')
         hold on
         plot(time,af0,'r')
         plot(time,af4,'g')
         plot(gtime,afgmm,'k')
         title ('doFortranTgts = 2')
         legend('aff','af0','af4','afgmm')
         axis tight; grid on; hold off
         
         % Force the acceleration covariances to be consistent with the GMM values
         argmmp         = interp1(gtime,argmm,time);
         afgmmp         = interp1(gtime,afgmm,time);
         
         tempr          = determ4.*argmmp/lambda2;
         tempf          = determ4.*afgmmp;

         raprime        = (rrG.*tempr+rfG.*tempf)./determ4;
         faprime        = (rfG.*tempr+ffG.*tempf)./determ4;
         
         figure(7053);clf
         plot(time,raG,'b')
         hold on
         plot(time,raprime,'r')
         title ('RACov for doFortranTgts = 2')
         legend('raG','raprime')
         xlabel('Time (s)')
         axis tight; grid on; hold off

         figure(7054);clf
         plot(time,faG,'b')
         hold on
         plot(time,faprime,'r')
         title ('FACov for doFortranTgts = 2')
         legend('faG','faprime')
         xlabel('Time (s)')
         axis tight; grid on; hold off

         raG            = raprime;
         faG            = faprime;

         figure(7055);clf
         plot(time,rfcov,'b')
         hold on
         plot(time,rfG0,'r')
         plot(time,rfG,'g')
         title ('RFCov for doFortranTgts = 2')
         legend('rfcov','rfG0','rfG')
         xlabel('Time (s)')
         axis tight; grid on; hold off
         
         figure(7056);clf
         plot(time,ffcov,'b')
         hold on
         plot(time,ffG0,'r')
         plot(time,ffG,'g')
         title ('FFCov for doFortranTgts = 2')
         legend('ffcov','ffG0','ffG')
         xlabel('Time (s)')
         axis tight; grid on; hold off
         
         figure(7057);clf
         plot(time,rrcov,'b')
         hold on
         plot(time,rrG0,'r')
         plot(time,rrG,'g')
         title ('RRCov for doFortranTgts = 2')
         legend('rrcov','rrG0','rrG')
         xlabel('Time (s)')
         axis tight; grid on; hold off
         
         figure(7058);clf
         plot(time,racov,'b')
         hold on
         plot(time,raG0,'r')
         plot(time,raG,'g')
         title ('RACov for doFortranTgts = 2')
         legend('racov','raG0','raG')
         xlabel('Time (s)')
         axis tight; grid on; hold off
         
         figure(7059);clf
         plot(time,facov,'b')
         hold on
         plot(time,faG0,'r')
         plot(time,faG,'g')
         title ('FACov for doFortranTgts = 2')
         legend('facov','faG0','faG')
         xlabel('Time (s)')
         axis tight; grid on; hold off
         
         CovRF_raw        = lambda2*  rfG./rrG;
         CovFF_raw        = lambda2^2*ffG./rrG;
         CovRR_raw        = rrG;
         CovRA_raw        = lambda2*  raG./rrG;
         CovFA_raw        = lambda2^2*faG./rrG;
         CovAA_raw        = lambda2^2*aaG./rrG;
         
      end  % doFortranTgts == 2
      
      figure(5005);clf
      plot(NA)
      xlabel('Frame')
      ylabel('Targets per Frame')
      title ('Targets per Frame')
      axis tight; grid on
      saveas(gcf,['Length\' sprintf('%i',filenumber) '_' sprintf('%i',UsePGAtgts) '_NA'],'fig')
   
      fprintf(1,'\n Total targets, targets/frame, SD:   %8i %8.2f %8.2f\n',sum(NA),mean(NA),std(NA));

      % End of new data input: doFortranTgts && filenumber > 9

   else                              % Use the classical data input method
      
      Focus3D_ReadRawData;           % Read or generate the data for this file
      
      % Optional statistical plots   
      if plotcoefs > 0; plot_coefs_2; end
      
      if filenumber <= 2
         
         thetap     = perf.thetap;
         omegap     = perf.omegap;
         omegadotp  = perf.omegadotp;
         phip       = perf.thetap;
         phidotp    = perf.phidotp;
         phidotdotp = perf.phidotdotp;
      
      end
      
      NA                    = N;

      % RF Covariance with Doppler converted to m/s
      CovRF_raw             = lambda2  *C(6,:)./C(2,:);
   
      % FF Covariance with Doppler converted to m/s
      CovFF_raw             = lambda2^2*C(3,:)./C(2,:);
   
      % RR covariance (not used)
      CovRR_raw             = C(2,:);
   
      % RA Covariance (used only for diagnostics)
      CovRA_raw             = lambda2  *C(4,:)./C(2,:);

      % FA Covariance (used only for diagnostics)
      CovFA_raw             = lambda2^2*C(5,:)./C(2,:);

      % AA Covariance (used only for diagnostics)
      CovAA_raw             = lambda2^2*C(1,:)./C(2,:);

      % Smooth covariances
      nSmooth               = 0;
      CovRF_raw             = c1smooth(CovRF_raw,nSmooth);
      CovFF_raw             = c1smooth(CovFF_raw,nSmooth);
      CovRR_raw             = c1smooth(CovRR_raw,nSmooth);
      CovRA_raw             = c1smooth(CovRA_raw,nSmooth);
      CovFA_raw             = c1smooth(CovFA_raw,nSmooth);
      CovAA_raw             = c1smooth(CovAA_raw,nSmooth);
      
      ff                    = CovFF_raw.*CovRR_raw/lambda2^2;
      fprintf(     1,'\n Raw RMS Doppler (Hz):       %8.4f\n',sqrt(mean(ff)));
      fprintf(fidall,'\n Raw RMS Doppler (Hz):       %8.4f\n',sqrt(mean(ff)));
      
   end  % Classical or new data input routines

   ff                       = CovFF_raw.*CovRR_raw/lambda2^2;
   fprintf(     1,'\n Used RMS Doppler (Hz):      %8.4f\n',sqrt(mean(ff)));
   fprintf(fidall,'\n Used RMS Doppler (Hz):      %8.4f\n',sqrt(mean(ff)));
      
   fprintf(     1,'\n Last time:                  %8.4f\n',time(end));
   fprintf(fidall,'\n Last time:                  %8.4f\n',time(end));

   time_s                   = time;
   dtbar                    = mean(diff(time));    % Mean delta-time
   nFrame                   = numel(time);         % Number of frames

   bsq                      = bsq0;
   hsq                      = hsq0;
      
   % %------------------------------------------------------------------------------------------------
   % %------------------------------------------------------------------------------------------------
   % %
   % % Reduce time span to avoid having the aspect angle cross zero, setting off
   % % a singular math problem
   % 
   % kFirst                   = 1;
   % kLast                    = nFrame;
   % 
   % CovRF_Mean               = mean(CovRF_raw);
   % 
   % phitest                  = phi0_User-(CovRF_Mean/tan(phi0_User))*(time-mean(time));
   % 
   % for k = 1:nFrame
   %    if phitest(k) > 0.5*phi0_User
   %       kFirst = k;
   %       break
   %    end
   % end
   % 
   % for k = 1:nFrame
   %    if phitest(k) > 0.5*phi0_User
   %       kLast = k;
   %    end
   % end
   % 
   % if kFirst ~= 1 || kLast ~= nFrame
   % 
   %    if mod(kFirst,2) == 0; kFirst = kFirst+1; end
   %    kLast     = kLast-mod(kLast,2);
   % 
   %    fprintf(1,' New time limits - kFirst, kLast: %4i %4i\n',kFirst,kLast);
   % 
   %    kRange    = kFirst:kLast;
   %    if ~doFortranTgts; C = C(:,kRange); end
   %    CovRF_raw = CovRF_raw(kRange);
   %    CovFF_raw = CovFF_raw(kRange);
   %    CovRA_raw = CovRA_raw(kRange);
   %    CovFA_raw = CovFA_raw(kRange);
   %    CovAA_raw = CovAA_raw(kRange);
   %    CovRR_raw = CovRR_raw(kRange);
   %    time      = time(kRange);
   % 
   %    if doFortranTgts && filenumber > 9
   %       arf       = arf(kRange);
   %       ar_raw    = ar_raw(kRange);
   %       aff       = aff(kRange);
   %       af_raw    = af_raw(kRange);
   %    end
   % 
   %    NA        = NA(kRange);
   %    rsR       = rsR(:,kRange);
   %    fsR       = fsR(:,kRange);
   %    asR       = asR(:,kRange);
   %    dwR       = dwR(:,kRange);
   %    tsR       = tsR(:,kRange);
   % 
   % end
   % 
   % nFrame                   = kLast+1-kFirst;
   % nFrame                   = nFrame-mod(nFrame,2);
   % phi0_User                = mean(phitest(kFirst:kLast));
   % 
   % % END: Reduce time span to avoid having the aspect angle cross zero, setting off
   % % a singular math problem
   % 
   % %------------------------------------------------------------------------------------------------
   
   [P,Q]                    = PQ(phi0_User,bsq0,hsq0);
   denom0                   = 1+bsq0*tan(phi0_User)^2+ ...
                                hsq0*(tan(theta0_User)/cos(phi0_User))^2;

   CovRF_data               = denom0*CovRF_raw;

   CovFF_data               = denom0*CovFF_raw;

   CovRR_data               = CovRR_raw;

   CovRA_data               = denom0*CovRA_raw;

   CovFA_data               = denom0*CovFA_raw;

   CovAA_data               = denom0*CovAA_raw;

   D_data                   = CovFF_data-CovRF_data.^2;

   dd                       = D_data.*CovRR_raw/lambda2^2;
   fprintf(     1,'\n Intrinsic RMS Doppler (Hz): %8.4f\n',sqrt(mean(dd)));
   fprintf(fidall,'\n Intrinsic RMS Doppler (Hz): %8.4f\n',sqrt(mean(dd)));
      
%------------------------------------------------------------------------------------------------

   % Final answer for ar, af using m/s and local definitions
   Determ_data              = CovFF_data-CovRF_data.^2;
   ar_data                  = (CovFF_data.*CovRA_data-CovRF_data.*CovFA_data)./Determ_data;
   af_data                  = (CovFA_data-CovRF_data.*CovRA_data)./Determ_data;

   RF_Cor_data              = (CovRF_data.^2)./CovFF_data;
   
   for k = 1:nFrame
      if RF_Cor_data(k) > 0.9
         ar_data(k) = CovRA_data(k);
         af_data(k) = CovFA_data(k);
      end
   end
      
   save(['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_Moments'], ...
         'CovRF_data','CovFF_data','CovRA_data','CovFA_data','CovAA_data','D_data');
	  
   if doFortranTgts && filenumber > 9
   
      figure(7020);clf
      plot(time,arf,'b')
      hold on
      plot(gtime,argmm,'r')
      plot(time,ar_data,'g')
      legend('arf', 'argmm','ar\_data')
      xlabel('Time (s)')
      ylabel('ar')
      axis tight; grid on; hold off
      saveas(gcf,['Fortran\' sprintf('%i',filenumber) 'ar'],'fig')
   
      figure(7021);clf
      plot(time,aff,'b')
      hold on
      plot(gtime,afgmm,'r')
      plot(time,af_data,'g')
      legend('aff', 'afgmm','af\_data')
      xlabel('Time (s)')
      ylabel('af')
      axis tight; grid on; hold off
      saveas(gcf,['Fortran\' sprintf('%i',filenumber) 'af'],'fig')

   end
   
   EstLOA                   = EstimateLOA(fidall,time,nFrame,NA,rsR,phi0_User, ...
                                          theta0_User,UsePGAtgts,outfile,      ...
                                          filenumber,figType,[]);

   %------------------------------------------------------------------------------------------------
   %------------------------------------------------------------------------------------------------
      
   % Advanced diagnostics - for simulated cases only
      
   if filenumber <= 9 && ~doFortranTgts; Focus3D_Diagnostics; end
   
   %------------------------------------------------------------------------------------------------
   %------------------------------------------------------------------------------------------------

   % Execute the algorithm, using CovRF_data from above.
   
   % This first stage is to identify the spectral bands for the RF
   % covariance function:
   %
   %     CovRFBar = mean value of the covariance
   %
   %     Adot     = Linear part of the tangent function (i.e., first term
   %                of the Taylor expansion)
   %
   %     Bdot     = Quadratic region (second term of the Taylor expansion)
   %
   % The fundamental relation between the covariance and the angles is:
   %
   %     CovRF    = -tan(phi)*phidot-tan(theta)*omega
   %
   % Here phidot is the first derivative of the azimuth angle w.r.t. time
   % and omega is the first derivative of the grazing angle w.r.t. time.
   %
   % In addition the algorithm uses additional relationships between
   % statistical moments of the observations. For example, in decodeAB the
   % Doppler Variance estimated from the data is used as a constraint on
   % the solution and the estimated Skew statistic is used to filter the
   % data to home in on the desired spectral region and reduce the
   % contribution of noise regions.
   %
   % The fundamental mathematical method is to assume that we know the mean
   % values of phi and theta from the imaging geometry and the ship's
   % tracking information.
   %
   % It is also assumed that there is a low frequency component of motion
   % that can be assigned to slow variations of azimuth angle only - one
   % can think of this as motion due to the combined effects of the turning
   % of the ship and the the motion of the radar. Low frequency here means
   % lower than the dominant swell and wind waves.
   %
   
   %------------------------------------------------------------------------------------------------
   
   % In the first stage of the algorithm the goal is to make an estimate of
   % the dividing line between Adot and Bdot. This is done by first
   % estimating the very low frequency motions and then correcting the raw
   % data for this. Then the corrected data is used to estimate the second
   % moment (Doppler Variance) and the third moment (Skew). The dominant
   % frequencies for both these fields and then combined to form the limit
   % frequency (period) between Adot and Bdot. This divide is labelled
   % wavePeriod_0 and is passed to decodeAB to complete the estimate of the
   % angles and their derivatives.
   %
   
   %=====================================================================================================
   %
   % Special calculation for the SCATR data of the USCG Tybee. Use a nominal period of 10 seconds, which
   % is the limit for the differential GPS data collected on March 6, 1998. Save the information required
   % to run the ship length estimator using the low-pass aspect angle, phi_M.
   
   save(['Composite\' ifile '_EstLOA_Input'],'time','nFrame','NA','rsR','phi0_Sign','theta0_User', ...
                            'outfile','filenumber','EstLOA');
   %
   %=====================================================================================================
	  
   % First guess at wave period using the RF covariance
   [wavePeriod_p,~]                         = getWavePeriod(-CovRF_data,time,0.025,0.5,1,'RF Covariance');
   
   % Separate CovRF_data into the mean, first harmonic and second harmonic
   [CRFbar,Adot0,Bdot0,phi_M,phi_A,phi_Max] = covRF2phi(time,phi0_User,P,-CovRF_data,wavePeriod_p,0);

   [Skew,dopVar]                            = dopStats(CRFbar+Adot0,time,rsR,fsR,NA,lambda2);
   
   % Estimate the wave period for the skew statistic
   [wavePeriod_s,~]                         = getWavePeriod(Skew,time,0.025,0.5,2,       'Skew         ');

   % Estimate the wave period for the Doppler variance statistic
   [wavePeriod_d,~]                         = getWavePeriod(dopVar,time,0.025,0.5,3,     'Dop. Var.    ');
   
   % Estimate the wave period for the second harmonic estimate (diagnostic only)
   [wavePeriod_b,~]                         = getWavePeriod(Bdot0,time,0.025,0.5,4,      'Bdot0        ');

   %------------------------------------------------------------------------------------------------
   
   % Make a combined estimate assuming that the Doppler variance number is a second
   % harmonic. This estimate is a first guess - it will be fine-tuned in decodeAB by
   % searching over nearby periods.
   wavePeriod_0                             = sqrt(wavePeriod_p*2*wavePeriod_d);
   
   fprintf(     1,'\n Wave Period Combined (sec)                   %8.4f\n\n',wavePeriod_0);
   fprintf(fidall,'\n Wave Period Combined (sec)                     %8.4f\n',wavePeriod_0);

   %------------------------------------------------------------------------------------------------

   % Complete the algorithm by estimating the azimuth and tilt angles
   [phi,phidot,phidotdot,theta,omega,omegadot, ...
    bsqU,hsqU,wavePeriod_u]                 = decodeAB(CovRF_data,D_data,time,wavePeriod_0,phip,    ...
                                                       phi0_User,thetap,theta0_User,omegap,phidotp, ...
                                                       Skew,dopVar,bsq0,hsq0,CovRF_raw);  
														  
   fprintf(     1,  ' Wave Period Used (sec)                       %8.4f\n',wavePeriod_u);
   fprintf(fidall,'\n Wave Period Used (sec)                         %8.4f\n',wavePeriod_u);

   %------------------------------------------------------------------------------------------------
   %
   % Special calculations for perfect cases
   %
   if filenumber <= 0
      
      % Uncomment these to test which terms are most important
      
      % theta     = thetap;
      % omega     = omegap;
      % omegadot  = omegadotp;
      % phi       = phip;
      % phidot    = phidotp;
      % phidotdot = phidotdotp;
   
      [theta,omega,omegadot, ...
       phi,phidot,phidotdot] = plotPerfectAngles(perf,time,theta,omega,omegadot,phi,phidot,phidotdot, ...
                                                 phi0_User,theta0_User,ifile,outfile,figType);
   
   end
   
   %------------------------------------------------------------------------------------------------
   %------------------------------------------------------------------------------------------------
   %

   CovStatsOut;
   
   % Do final plots and other diagnostics
   Focus3D_FinalDiagnostics;
   
   % Optional statistical plots from raw data   
   if plotcoefs > 0; plotcoefs_2; end

   EstLOA                                   = EstimateLOA(fidall,time,nFrame,NA,rsR,phi,theta,UsePGAtgts, ...
                                                          outfile,filenumber,figType,BadFit);

   %------------------------------------------------------------------------------------------------
   %------------------------------------------------------------------------------------------------

   % Reconcile the aspect angles with the original signed value of the mean
   
   if ~isempty(phi0_Sign)
      
      if     phi0_Sign >   -pi && phi0_Sign <  -pi/2
         phi       = phi-pi;
      elseif phi0_Sign > -pi/2 && phi0_Sign <  0
         phi       = -phi;
         phidot    = -phidot;
         phidotdot = -phidotdot;
      elseif phi0_Sign >  pi/2 && phi0_Sign <= pi
         phi       = pi-phi;
         phidot    = -phidot;
         phidotdot = -phidotdot;
      end
      
      fprintf(fidall,'\n phi0_Sign, phi0_User:    %10.4f %10.4f'  ,phi0_Sign*180/pi,phi0_User*180/pi);
      fprintf(fidall,'\n Mean(phi), Mean(phidot): %10.4f %10.4f\n',mean(phi)*180/pi,mean(phidot)*180/pi);
   
   end
   
   %------------------------------------------------------------------------------------------------
   %------------------------------------------------------------------------------------------------

   % All angle calculations are complete - present results
   
   %------------------------------------------------------------------------------------------------
   %------------------------------------------------------------------------------------------------
   %
   if internalTest == 1
   
      %
      % Test code for symmetry of aspect angle about zero
      %
      phi0_User       = -phi0_User;
      phi             = -phi;
      phidot          = -phidot;
      phidotdot       = -phidotdot;

      if filenumber <= 9

         % Flip signs of angles and angle rates
         phip            = -phip;
         phidotp         = -phidotp;
         phidotdotp      = -phidotdotp;
         perf.phip       = -perf.phip;
         perf.phidotp    = -perf.phidotp;
         perf.phidotdotp = -perf.phidotdotp;
         
         % Flip true Y-coordinate
         xyztrueR(2,:,:) = -xyztrueR(2,:,:);

      end
   
   end
   
   if filenumber <= 9 && ~doFortranTgts
   
   %
   % Special diagnostics for perfect cases
   %
      
      if internalTest == 2
         
         %
         % Test code to verify that the perfect case gets the exact answer
         %
         theta     = thetap;
         omega     = omegap;
         omegadot  = omegadotp;
         phi       = phip;
         phidot    = phidotp;
         phidotdot = phidotdotp;
      
         PerfectDiagnostics;
      
      end
      
   end
      
   if PostProcess
   
      % Process diagnostics on the motion matrix inversion and other things
      Focus3D_PostProcess;
      
      %---------------------------------------------------------------------------------------------
      %---------------------------------------------------------------------------------------------
      
      fprintf(1,        '\n [3-D Results] - # Profile: %d | # Plan: %d | # 3D: %d | # SOP: %d\n', max(prof(1,:)),max(prof(2,:)),max(prof(3,:)),sum(SOPScore));
         
      fprintf(fidall,   '\n [3-D Results] - # Profile: %d | # Plan: %d | # 3D: %d | # SOP: %d\n', max(prof(1,:)),max(prof(2,:)),max(prof(3,:)),sum(SOPScore));
         
      sprintf(            ' [3-D Results] - # Profile: %d | # Plan: %d | # 3D: %d | # SOP: %d',   max(prof(1,:)),max(prof(2,:)),max(prof(3,:)),sum(SOPScore));
         
      fprintf(fidframes,  '  %6i %6i %6i %6i\n', max(prof(1,:)),max(prof(2,:)),max(prof(3,:)),sum(SOPScore));
         
      if outNumber > 0   
         outfileNumber = [outfile '_' sprintf('%i',outNumber)];
      else                                                                          
         outfileNumber = [outfile '_3d'];    
      end
         
      save(outfileNumber,'time','theta','omega','omegadot','phi','phidot','phidotdot','perf');
      
      if filenumber > 0; saveOutput([outfileNumber '.best_2'],prof,fScore,time',time_s); end
      
      save([outfileNumber '.3Doutput.mat'],'time','theta','omega','omegadot','phi','phidot','phidotdot', ...
                                           'perf','xyzvar','xyznoise','fScore','infile','nr','nf',       ...
                                           'CovRF_data','CovFF_data');

   end

end  % Loop over files

fclose(fidall);
fclose(fiddat);
fclose(fidframes);

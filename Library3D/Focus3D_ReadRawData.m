   %------------------------------------------------------------------------------------------------
   %------------------------------------------------------------------------------------------------

   % Get times and parameters from ISART output files, read tgt-file

   % Parse log file for parameters from the ISAR Processor
    
   if filenumber <= 1
      infileUse = [workd 'metronome_perfect'];
   elseif filenumber <= size(ifiles,1)
      infileUse = infile;
   end
   
   if abs(filenumber) == 3
      infileUse = [workd 'metronome_fat5'];
   end
   
   %
   % APS-153 shore Test movies
   %
   % rmd2avi('dwell_1335',512,672,1,439,1)
   % rmd2avi('dwell_1433',512,656,1,445,1)
   % rmd2avi('dwell_1582',512,1888,1,165,1)
   % rmd2avi('dwell_1774',512,672,1,1258,1)
   % rmd2avi('dwell_841',512,656,1,129,1)
   % rmd2avi('dwell_1438',512,1312,1,135,1)
   
   if filenumber > 31 && filenumber <= 37
      
      nr     = 672;
      nf     = 512;
      dr     = 0.456305;
      df     = 1/2;
      efghz  = 9.3;
      prf    = 490.023;
      naskip = 24;
      nspf   = 20;
      
      if filenumber == 32
         nr  = 656;
         dr  = 0.15374;
      end
      
      if filenumber == 33
         nr  = 1888;
         dr  = 0.15374;
      end
      
      if filenumber == 35
         dr  = 0.15374;
         nr  = 656;
      end
      
      if filenumber == 36
         dr  = 0.15374;
         nr  = 1312;
      end
      
   elseif filenumber <= size(ifiles,1)
      
      [nr,nf,dr,df,efghz,~,dbinc,prf,naskip,~,nspt,color] = parse_logFile([infileUse '.log']);
   
   elseif filenumber > 200 && filenumber <=220   % Fire Scout cases
   
      workdir     = 'c:\NG\FireScout\';
      ifile       = 'IMGISAR20';
      infile      = [workdir ifile];
      outfile     = infile;

      nr          = 512;
      nf          = 512;
      dr          = 1;
      df          = 1;
      efghz       = 10;
      dbinc       = 0.25;
      prf         = 512;
      naskip      = 32;
      nspt        = 16;
      color       = 0;

      phi0_Sign   = 45*pi/180;
      theta0_User = 0;

      % If the system range of values is [0 to 360] then the 'negative aspect
      % angles are > 180. Change back to negative by shifting by a cycle.
      if phi0_Sign > pi; phi0_Sign = phi0_Sign-2*pi; end
   
      phi0_User    = abs(phi0_Sign);
      phi0_User    = min(phi0_User,abs(pi-phi0_Sign));
      phi0_User    = min(phi0_User,abs(pi+phi0_Sign));
      
      frtimes = zeros(1,110);
      for k = 1:110
         frtimes(k) = (k-1)*2*naskip/prf;
      end

   else
      
      %====================================================================
      %
      
      workd        = '/home/morgan/Dsektop/ForJohn/triton_output';
      workdout     = '/home/morgan/Dsektop/ForJohn/triton_output/outdir';
      %
      % Morgan fills in these arrays and directories ----------------------
      %
      tritonFiles  = load('TritonFiles.txt','-ascii');
      romeoFiles   = load('RomeoFiles.txt','-ascii');
      
      %====================================================================

      if filenumber > 500 && filenumber <= 600
         ifile = tritonFiles(filenumber-500);
      else
         ifile = romeoFiles(filenumber-600);
      end

      infile       = [workd '/' ifile];
      outfile      = [workdout '/' ifile];
   
      inFileUse    = infile;
      
      [nr,nf,dr,df,efghz,~,~,prf,naskip,~,nspt,color,phi0Deg,theta0Deg,frtimes,altitude,rnge] = ...
                                                                             tritonExec(inFileUse);
      phi0_Sign    = phi0Deg*pi/180;
      thet0_User   = theta0Deg*pi/180;
      
      % Triton dbinc
      if filenumber > 500 && filenumber <= 600; dbinc = 45/255; end
      
      % If the system range of values is [0 to 360] then the 'negative aspect
      % angles are > 180. Change back to negative by shifting by a cycle.
      if phi0_Sign > pi; phi0_Sign = phi0_Sign-2*pi; end
   
      phi0_User    = abs(phi0_Sign);
      phi0_User    = min(phi0_User,abs(pi-phi0_Sign));
      phi0_User    = min(phi0_User,abs(pi+phi0_Sign));
      
   end
   
   % Derived parameters

   tint             = naskip*nspt/prf;                %  ISAR integration time
   
   % Triton integration time
   if filenumber > 500 && filenumber <= 600; tint = 2; end

   lambda2          = 0.3/efghz/2;                    %  Half-wavelength

   % Define error bars on r, rdot, rdotdot for analysis of xyz errors
   rrrsd            = zeros(1,3);
   rrrsd(1)         = dr/4;                           % One quarter range pixel
   rrrsd(2)         = lambda2*0.25*(1/tint);          % One quarter Doppler pixel
   rrrsd(3)         = lambda2*0.25*(1/tint)/(tint/2); % Doppler error over tint/2
   
   % Read or generate target file
    
   if     filenumber <= 0                              % Internal (perfect) generation of targets
        
      % Internal simulation cases
      [tgt,xyztrue,bsq0,hsq0,perf] = makeperfect(perf,dtFrame,lambda2,rrrsd,1);
      
   else                                               %  All other cases
    
      % Simulation cases simulated by Fortran code
      if filenumber > 0 && filenumber <= 9
	      [~,~,bsq0,hsq0,perf] = makeperfect(perf,dtFrame,lambda2,rrrsd,0);
      end
      
      disp(' '); disp([' Processing data from file: ' infile]);
    
      % Read target file
      
      if     UsePGAtgts == 1
         
         tgtext = '.tgp';
      
      elseif UsePGAtgts == 2
         
         tgtext = '.tgi';
         
         if filenumber <= size(ifiles,1)
            
            % Create target file from intensity images
            mca    = load([infile '.mca2']);

            if ~isempty(mca)

               time_s = mca(:,3)';          % Frame times from ISAR processor
               N_s    = numel(time_s);      % Number of frames

            end
         
         else
            
            % Triton data is only quantized at 1 second so we need to
            % replace these times with a linear fit for Triton and Romeo
            
            time_s = frtimes-frtimes(1);
            N_s    = numel(time_s);
            dtime  = time_s(end)/N_s;
            
            for k = 1:N_s
               time_s(k) = (k-1)*dtime;
            end
            
         end
         
         % File for 8-bit intensity images created by the ISAR processor
         if color
            InFile = [infile '.rmc'];
         else
            InFile = [infile '.rmd'];
         end
         fdir       = dir(InFile);
         frames     = fdir.bytes/(nf*nr);
         fidrmd     = fopen(InFile,'rb');

         %-----------------------------------------------------------------
         
         % Output 8-bit histogram and compute low45Ratio
         
         if filenumber <= size(ifiles,1) || filenumber > 200
            
            rmdimageAll = fread(fidrmd,[nf frames*nr],'uint8=>uint8');
         
            figure(5001);clf
            histogram(rmdimageAll(:),256,'BinMethod','integers','normalization','probability')
            grid on
            xlabel('8-bit Bin')
            ylabel('Probability')
            % ylim([0 1/256])
            saveas(gcf,['Length\' sprintf('%i',filenumber) '_' sprintf('%i',UsePGAtgts) '_8bit'],'fig')
                 
            fseek(fidrmd,0,-1);
               
            low45Ratio  = zeros(1,frames);
            low45Image  = zeros(1,frames);
            framenoise  = zeros(1,frames);
            zeroRatio   = zeros(1,frames);
            
            for kframe = 1:frames
            
               rmdimage = fread(fidrmd,[nf nr],'uint8=>uint8');
               
               TopDown  = round(255-37.5/abs(dbinc));
               N45      = round(255-45/abs(dbinc));

               NLevel45           = zeros(1,nf*nr);
               NLevel0            = zeros(1,nf*nr);
               for k = 1:nf*nr
                  NLevel45(k) = rmdimage(k) < TopDown && rmdimage(k) > N45;
                  NLevel0(k)  = rmdimage(k) == 0;
               end
               low45Ratio(kframe) = sum(NLevel45)/(nf*nr);
               low45Image(kframe) = sum(rmdimage(NLevel45>0))/(nf*nr);
               zeroRatio(kframe)  = sum(NLevel0)/(nf*nr);
               
               framenoise(kframe) = median(rmdimage(:));

               if framenoise(kframe) == 0

                  a5         = zeros(1,nf*nr);
                  a15        = zeros(1,nf*nr);
                  a25        = zeros(1,nf*nr);
                  for k = 1:nf*nr
                     a5(k)  = a5(k) +rmdimage(k) >  0 && rmdimage(k) < 10;
                     a15(k) = a15(k)+rmdimage(k) > 10 && rmdimage(k) < 20;
                     a25(k) = a25(k)+rmdimage(k) > 20 && rmdimage(k) < 30;
                  end
                  a5         = sum(a5) /(9*nf*nr);
                  a15        = sum(a15)/(9*nf*nr);
                  a25        = sum(a25)/(9*nf*nr);

                  if a5 < a15 || a15 < a25

                     framenoise(kframe) = -100;
                  
                  else
                     
                     % Estimate slope of the cumulative histogram
                     aslope             = max(a5,(a5+a15+a25)/3);

                     % Cumulative histogram above zero
                     cumHistZero        = 1-sum(NLevel0)/(nf*nr);

                     % Cumulative histogram to be made up by extrapolation
                     histDeficit        = cumHistZero-0.5;
                     
                     % Extrapolate the median estimate of noise below zero
                     framenoise(kframe) = max(-100,histDeficit/aslope);
                  
                  end

               end
                                    
            end
         
            fseek(fidrmd,0,-1);
               
         end
         
         % Evaluate saturation
         
         if dbinc < 0
            
            ntop      = zeros(1,5);
            for k = 1:5
               ntop(k) = sum(rdimageAll(:) == 250+k);
            end

            numsat     = ntop(5);
            numnonsat  = round(mean(ntop(1:4)));

            if numsat > 2*numnonsat
               addtopimg = min(100,numsat/numnonsat);
            else
               addtopimg = 0;
            end
         
         else
            
            numsat    = 0;
            numnonsat = 0;
            addtopimg = 0;
         
         end
         
         %-----------------------------------------------------------------
         
         % Doppler coordinate
         fLim       = ((1:nf)-fix(nf/2))'*df;

         % Range coordinate
         rLim       = ((1:nr)-fix(nr/2))'*dr;
         
         fidout     = fopen([infile tgtext],'wt');
         
         outline    = zeros(1,6);  % One line of target report
         outline(3) = 1;           % Doppler width (Hz)

         % Find targets from intensity image - only need outline(4:6) [time, range
         % and Doppler]
         
         ntgt       = 0;            
         imgT       = zeros(1,N_s);
         imgN       = zeros(1,N_s);
         rmsR       = zeros(1,N_s);
         maxImgBar  = 0;
         for kframe = 1:N_s
            
            nrmsR        = 0;
            outline(4)   = time_s(kframe);
            
            % Read image frame in 8-bit form
            fseek(fidrmd,(kframe-1)*nf*nr,'bof');
            rdimageIn    = fread(fidrmd,[nf nr],'uint8');
            
            imgrange     = 37.5;
            snrmin       = 20;
            
            maxImgBar    = maxImgBar+max(rdimageIn(:));
			
            imgbottomT   = max(rdimageIn(:))+addtopimg-imgrange/abs(dbinc);

            imgbottomN   = framenoise(kframe)+snrmin/abs(dbinc);

            if filenumber > 200 && filenumber <= 280
               imgbottomN = median(rdimageIn(:))+64;
            end
            
            if filenumber > 500 && filenumber <= 600
               % Choose one of these two statements for the noise estimate
               imgbottomN   = 400*low45Ratio(kframe)-75+snrmin/abs(dbinc);
            end

            imMin        = max(imgbottomT,imgbottomN);
            
            imgT(kframe) = double(imgbottomT);
            imgN(kframe) = double(imgbottomN);

            leeway       = round(0.5/abs(dbinc));
            
            flose        = round(0.1*nf);
            maxpixel     = max(rdimageIn(:));
            
            for kr = 3:nr-2
               
               ntgttmp = 0;
               
               outtmp  = zeros(1,nf);
               
               for kf = 3+flose:nf-flose-2
                  
                  im = rdimageIn(kf,kr)-leeway;
                  
                  isolated = im > imMin-leeway                                 ...                                          ...
                     && im > rdimageIn(kf,kr+1)   && im > rdimageIn(kf,kr-1)   ...
                     && im > rdimageIn(kf+1,kr)   && im > rdimageIn(kf-1,kr)   ...
                     && im > rdimageIn(kf,kr+2)   && im > rdimageIn(kf,kr-2)   ...
                     && im > rdimageIn(kf+2,kr)   && im > rdimageIn(kf-2,kr)   ...
                     && im > rdimageIn(kf+1,kr+1) && im > rdimageIn(kf-1,kr-1) ...
                     && im > rdimageIn(kf-1,kr+1) && im > rdimageIn(kf+1,kr-1);
                  
                  if isolated
                     ntgttmp    = ntgttmp+1;
                     outtmp(kf) = rdimageIn(kf,kr)*abs(dbinc);
                  end
               
               end  % Loop over Doppler
                                  
               % Get primary target for this range cell
               if ntgttmp > 0
                  
                  [smax,kfmax]  = max(outtmp);  % Find the maximum Doppler cell
               
                  ntgt          = ntgt+1;
                  outline(1)    = rdimageIn(kfmax,kr)*abs(dbinc);
                  outline(5)    = rLim(kr);
                  outline(6)    = fLim(kfmax);
                  fprintf(fidout,'%12.3f %10.3f %10.3f %10.3f %10.3f %10.3f\n',outline);
               
                  nrmsR         = nrmsR+1;
                  rmsR(kframe)  = rmsR(kframe)+rLim(kr)^2;

               end

               % Get secondary target for this range cell
               if ntgttmp > 1
                  
                  outtmp(kfmax) = 0;            % Zero out the primary target
                  [smax,kfmax]  = max(outtmp);  % Get the second rank target

                  ntgt          = ntgt+1;
                  outline(1)    = rdimageIn(kfmax,kr)*abs(dbinc);
                  outline(5)    = rLim(kr);
                  outline(6)    = fLim(kfmax);
                  fprintf(fidout,'%12.3f %10.3f %10.3f %10.3f %10.3f %10.3f\n',outline);
               
                  nrmsR         = nrmsR+1;
                  rmsR(kframe)  = rmsR(kframe)+rLim(kr)^2;
                  
               end

            end       % Range
         
            rmsR(kframe) = sqrt(rmsR(kframe)/nrmsR);

         end          % Frames
         
         maxImgBar       = maxImgBar/N_s;
				  
         fclose(fidout);
         
      elseif UsePGAtgts == 3
         
         tgtext = '.tgs';
      
      elseif UsePGAtgts == 4
         
         tgtext = '.tgc';
      
      else
         
         tgtext = '.tgt';
      
      end % Loop over tgtext
         
      if maxtgt == 0
      
         % If the target file is written perfectly it can simply be loaded
         tgt           = load([infile tgtext]);
      
      else
         
         % Load the target file line-by-line in case some lines were formatted incorrectly
         fidtgt        = fopen([infile tgtext],'rt');
         tgt           = zeros(maxtgt,6);
         dcount        = 0;
         for k = 1:maxtgt
            line         = fgetl(fidtgt);
            if ~ischar(line), break, end
            [data,count] = sscanf(line,'%f %f %f %f %f %f ',[6, 1]);
            if count == 6; tgt(k,:) = data; dcount = dcount+1; end
         end
         tgt           = tgt(1:dcount,:);
         if dcount >= maxtgt; error('\nTry increasing maxtgt.\n'); end
         save([infile '.tgt2'],'tgt','-ascii');
      
      end
      
      if filenumber > 9; perf = []; end
      xyztrue = [];
      
   end
    
   if MultipathFix && ( filenumber > 0 ) && ( abs(phi0_Sign) < pi/2 )
      
      tgt    = fixMultipath(tgt,MultipathFix);
   
   end
     
   % Output modified input data
   if     UsePGAtgts == 1
      tgtfil = fopen([infile '.tgpmpf'],'wt');
   elseif UsePGAtgts == 2
      tgtfil = fopen([infile '.tgimpf'],'wt');
   elseif UsePGAtgts == 3
      tgtfil = fopen([infile '.tgsmpf'],'wt');
   else
      tgtfil = fopen([infile '.tgtmpf'],'wt');
   end
   
   for k = 1:size(tgt,1)
      fprintf(tgtfil,'%11.3f %11.3f %11.3f %11.3f %11.3f %11.3f\n',tgt(k,:));
   end
   fclose(tgtfil);
   
   %------------------------------------------------------------------------------------------------
   %------------------------------------------------------------------------------------------------

   % Execute data processing - read data and compute various statistics
   
   timeOffset                                   = tint+timeOffset0;
   % dtFrame                                      = median(diff(time_s));

   
   [rs,fs,as,ds,ts,C,time,N,nFrame,nedit0,perf] = getdata(tgt,maxData,maxFrame,dtFrame,lambda2, ...
                                                          timeOffset,maxTime,filenumber,perf);
   
   %-----------------------------------------------------------------------
   %
   % Output file with all remaining targets
   %
   if     UsePGAtgts == 1
      tgtfil = fopen([infile '.tgpedit'],'wt');
   elseif UsePGAtgts == 2
      tgtfil = fopen([infile '.tgiedit'],'wt');
   elseif UsePGAtgts == 3
      tgtfil = fopen([infile '.tgsedit'],'wt');
   else
      tgtfil = fopen([infile '.tgtedit'],'wt');
   end
   
   alltgts          = zeros(sum(N),6);
   
   ktgt             = 0;
   for k = 1:nFrame
      for kk = 1:N(k)
         ktgt            = ktgt+1;
         alltgts(ktgt,1) = 20;
         alltgts(ktgt,2) = as(kk,k);
         alltgts(ktgt,3) = ds(kk,k);
         alltgts(ktgt,4) = ts(kk,k);
         alltgts(ktgt,5) = rs(kk,k);
         alltgts(ktgt,6) = fs(kk,k);
      end
   end
   
   for k = 1:sum(N)
      fprintf(tgtfil,'%11.3f %11.3f %11.3f %11.3f %11.3f %11.3f\n',alltgts(k,:));
   end
   fclose(tgtfil);
   
   fprintf(fidall,['\n File Name: ' ifile '\n']);
   if UsePGAtgts == 2 && filenumber > 500

      fprintf(fidall,'\n Mean, S.D. imgbottomT,imgbottomN:     %8.2f %8.2f %8.2f %8.2f\n',mean(imgT),std(imgT),mean(imgN),std(imgN));        
      fprintf(fidall,  ' Number of frames and targets, targets per frame: %6i %8i %8.2f\n',   ...
                         N_s,ntgt,ntgt/N_s);
      fprintf(fidall,  ' Nedit0, maxImgBar, mean(low45Ratio):             %6i %8.2f %8.3f\n', ...
                         nedit0,maxImgBar,mean(low45Ratio));
      fprintf(fidall,  ' ZeroRatio:                                       %6.3f\n',           ...
                         mean(zeroRatio));
      fprintf(fidall,  ' Phi0_User (deg):                                 %6.2f\n',phi0_User*180/pi);
      if filenumber > 500
         fprintf(fidall,  ' RangeKm, altitudeM, GrazingDeg:                  %6.2f %8.2f %8.2f\n',range*0.001,altitude,theta0Deg);
      end

      figure(5002);clf
      plot(imgT,'b')
      hold on
      plot(imgN,'r')
      plot(rmsR,'g')
      legend('imgT','imgN','rmsR')
      title ('Image Thresholds and RMS Range')
      xlabel('Frame')
      ylabel('Threshold (8-bit), Range (m)')
      axis tight; grid on; hold off
      saveas(gcf,['Length\' sprintf('%i',filenumber) '_' sprintf('%i',UsePGAtgts) '_Thresh'],'fig')
       
      figure(5003);clf
      plot(100*low45Ratio,'b')
      hold on
      plot(5*low45Image,'r')
      title ('Fraction of Pixels > 45 dB Below Peak, < Threshold')
      xlabel('Frame')
      ylabel('low45Ratio (percent)')
      legend('low45Ratio','low45Image')
      axis tight; grid on; hold off
      ylim([0 100])
      saveas(gcf,['Length\' sprintf('%i',filenumber) '_' sprintf('%i',UsePGAtgts) '_nonZero'],'fig')
       
      figure(5004);clf
      plot(framenoise,'r')
      hold on
      plot(250*low45Ratio-100,'g')
      title ('Frame Noise (8-bit)')
      xlabel('Frame')
      ylabel('Noise Level, low45Ratio(%)')
      legend('Noise Level','low45Ratio')
      axis tight; grid on; hold off
      saveas(gcf,['Length\' sprintf('%i',filenumber) '_' sprintf('%i',UsePGAtgts) '_framenoise'],'fig')
       
   end

   %------------------------------------------------------------------------------------------------
   %------------------------------------------------------------------------------------------------
   %
   % For data cases remove global mean range
   %
   if filenumber > 0
      
      rsbar = sum(rs(:))/sum(N); % Assumes zeroes in non-target positions
      
      % Remove mean from only actual target reports
      for kt = 1:nFrame
         for ktgt = 1:N(kt)
            rs(ktgt,kt) = rs(ktgt,kt) - rsbar;
         end
      end
      
   else
      
      rsbar = 0;
   
   end
      
   % No aggregation - just copy the data into the 'A' arrays
   NA               = N;
   rsA              = rs;
   fsA              = fs;
   asA              = as;
   dsA              = ds;
   tsA              = ts;   
   
   % Zero out accelerations for test of methods that are image-based
   if NoAccel; asA(:) = 0; end
   
   % Interpolate in time and sort by range
   [rsR,fsR,asR,dwR,tsR,xyztrueR] = modDataRFA(rsA,fsA,asA,dsA,tsA,time,NA,xyztrue,lambda2);

   figure(5005);clf
   plot(NA)
   xlabel('Frame')
   ylabel('Targets per Frame')
   title ('Targets per Frame')
   axis tight; grid on
   saveas(gcf,['Length\' sprintf('%i',filenumber) '_' sprintf('%i',UsePGAtgts) '_NA'],'fig')

   fprintf(1,'\n Total targets, targets/frame, SD:   %8i %8.2f %8.2f\n',sum(NA),mean(NA),std(NA));

   %------------------------------------------------------------------------------------------------
   %------------------------------------------------------------------------------------------------
   
   %                   Composite profile and plan images
   
   %------------------------------------------------------------------------------------------------
   %------------------------------------------------------------------------------------------------
   
   outAll_Prof = [];
   outAll_Plan = [];
   
   % Set up the figure for the final summary images for profile and plan
   if filenumber > 0 && ((max(prof(1,:)) > 0 || max(prof(2,:)) > 0))
      
      figure(1003);clf
      maxOffset       = 8;
      optionRS        = 2;
      topdb           = 0;
      secondPass      = 0;
      scorePower      = 1.5;
      
      rLim            = ((1:nr)-fix(nr/2))'*dr;
      
      % Output the cross-range dimension 
      nf_p            = 2*round(nf/2.5);
      if mod(nf_p,2); nf_p = nf_p-1; end
      xLim_p          = ((1:nf_p)-fix(nf_p/2))'*dr;
      nf_p_Offset     = (nf-nf_p)/2;
      outX            = 1+nf_p_Offset:nf-nf_p_Offset;
      
      nwin            = 2;
      set(gcf,'position',[50 300 nwin*nr nf_p])
      colormap('bone')
   
   end
      
   %------------------------------------------------------------------------------------------------
   %------------------------------------------------------------------------------------------------
   
   % Form composite profile image
   
   nProfiles = max(prof(1,:));
   if filenumber > 0 && nProfiles > 0
      
      % Set up the figure
      figure(1001);clf
      set(gcf,'position',[150 50 nwin*nr nwin*nf_p])
      colormap('bone')
      
      profScore = zeros(1,nProfiles);
      
      % Get the raw images
      rawImage  = zeros(nProfiles,nf,nr);
      outImage  = zeros(nProfiles,nf,nr);
      outImage2 = zeros(nProfiles,nf,nr);
      
      for kp = 1:nProfiles
         
         for k = 1:nFrame1
         
            if prof(1,k) == kp && k_rmd(k) > 0
               
               profScore(kp)      = (fScore(1,k)/minScore)^scorePower;
               
               [rawImage(kp,:,:), ...
                outImage(kp,:,:)] = rmd2fig_s1(infile,outfile,kp,nf,nr,k_rmd(k),time(k),        ...
                                               phi(k),phidot(k),theta(k),omega(k),df,dr,        ...
                                               lambda2,color,rs(1:NA(k),k),rsbar,fs(1:NA(k),k), ...
                                               xyz(4,1:NA(k),k),xyz(3,1:NA(k),k),800);
               
               outImage2(kp,:,:)  = outImage(kp,:,:);
               
               if omega(k) < 0
                  outImage(kp,:,:) = outImage(kp,end:-1:1,:);
               end
               
            end
            
         end
         
      end
      
      save(['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_RawProfileFrames'],'rawImage')
      save(['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_ProfileFrames'],   'outImage2')
      
      if topdb ~= 0; outImage = 10.^(0.1*abs(dbinc)*outImage); end
      
      % Simple composite image (sum)
      outAll    = squeeze(sum(outImage,1));
      outAll    = outAll(outX,:);
      
      figure(1001);subplot(nwin,nwin,1);
      imagesc(rLim,xLim_p,scaledb(outAll,topdb))
      xlabel('Alongship (m)')
      ylabel('Vertical (m)')
      axis xy
      title ('Composite Profile Image')
   
      % Composite image weighted by score
      outAllSc  = zeros(nf_p,nr);
      sumwt     = 0;
      for kp = 1:nProfiles
         outAllSc = outAllSc+squeeze(outImage(kp,outX,:))*profScore(kp);
         sumwt    = sumwt+profScore(kp);
      end
      outAllSc  = outAllSc/sumwt;

      figure(1001);subplot(nwin,nwin,3);
      imagesc(rLim,xLim_p,scaledb(outAllSc,topdb))
      xlabel('Alongship (m)')
      ylabel('Vertical (m)')
      axis xy
      title ('Weighted Profile Image')
   
      % Composite image with rubbersheet auto-registration
      image1    = outAll;
      outAll2   = 0*image1;
      for kp = 1:nProfiles
         image2  = squeeze(outImage(kp,:,:));
         outAll2 = outAll2+rubberSheet(image1,image2,maxOffset,optionRS);
      end
      
      if secondPass
         image1    = outAll2;
         outAll2   = 0*image1;
         for kp = 1:nProfiles
            image2  = squeeze(outImage(kp,:,:));
            outAll2 = outAll2+rubberSheet(image1,image2,maxOffset,optionRS);
         end
      end
   
      figure(1001);subplot(nwin,nwin,2);      
      imagesc(rLim,xLim_p,scaledb(outAll2,topdb))
      xlabel('Alongship (m)')
      ylabel('Vertical (m)')
      axis xy
      title ('Composite Profile Image (Auto-registered)')
   
      % Composite image with score weighting and rubbersheet auto-registration
      image1    = outAllSc;
      outAll2   = 0*image1;
      ntotal    = 0;
      for kp = 1:nProfiles
         image2  = squeeze(outImage(kp,:,:))*profScore(kp);
         outAll2 = outAll2+rubberSheet(image1,image2,maxOffset,optionRS);
      end
   
      if secondPass
         image1    = outAll2;
         outAll2   = 0*image1;
         for kp = 1:nProfiles
            image2  = squeeze(outImage(kp,:,:))*profScore(kp);
            outAll2 = outAll2+rubberSheet(image1,image2,maxOffset,optionRS);
            if ~reject; ntotal = ntotal+1; end
         end
      end
   
      % Last panel in profile figure
      figure(1001);subplot(nwin,nwin,4);      
      imagesc(rLim,xLim_p,scaledb(outAll2,topdb))
      xlabel('Alongship (m)')
      ylabel('Vertical (m)')
      axis xy
      title ('Weighted Profile Image (Auto-registered)')
   
      % Panel in summary figure
      figure(1003);subplot(1,nwin,1);      
      imagesc(rLim,xLim_p,scaledb(outAll2,topdb))
      xlabel('Alongship (m)')
      ylabel('Vertical (m)')
      axis xy
      title ('Composite Profile Image')
   
      saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_Composite'],'fig')
      saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_Composite'],'png')
   
      % Standalone composite profile
      figure(1004);clf
      colormap('bone')
      scale_Prof   = scaledb(outAll2,topdb);
      imagesc(rLim,xLim_p,scale_Prof)
      xlabel('Alongship (m)')
      ylabel('Vertical (m)')
      axis xy
      title ('Composite Profile Image')
   
      outAll_Prof  = scale_Prof;
   
   end
      
   %------------------------------------------------------------------------------------------------
   %------------------------------------------------------------------------------------------------
   
   % Form composite plan image
   
   nPlans = max(prof(2,:));
   if filenumber > 0 && nPlans > 0
      
      % Set up the figure
      figure(1002);clf
      set(gcf,'position',[100 50 nwin*nr nwin*nf_p])
      colormap('bone')

      planScore = zeros(1,nPlans);
      
      % Get the raw images
      rawImage  = zeros(nPlans,nf,nr);
      outImage  = zeros(nPlans,nf,nr);
      outImage2 = zeros(nPlans,nf,nr);
      
      for kp = 1:nPlans
      
         for k = 1:nFrame1
         
            if prof(2,k) == kp && k_rmd(k) > 0
            
               planScore(kp)      = (fScore(2,k)/minScore)^scorePower;
               
               [rawImage(kp,:,:), ...
                outImage(kp,:,:)] = rmd2fig_s1(infile,outfile,kp,nf,nr,k_rmd(k),time(k),phi(k),phidot(k),theta(k), ...
                                                omega(k),df,dr,lambda2,color,rs(1:NA(k),k),rsbar,fs(1:NA(k),k),     ...
                                                xyz(4,1:NA(k),k),xyz(2,1:NA(k),k),900);
               
               outImage2(kp,:,:)  = outImage(kp,:,:);
               
               if phidot(k) < 0
                  outImage(kp,:,:) = outImage(kp,end:-1:1,:);                 
               end
               
            end
            
         end
         
      end
      
      save(['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_RawPlanFrames'],'rawImage')
      save(['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_PlanFrames'],'outImage2')
      
      if topdb ~= 0; outImage = 10.^(0.1*abs(dbinc)*outImage); end
      
      % Simple composite image (sum)
      outAll    = squeeze(sum(outImage,1));
      outAll    = outAll(outX,:);
      
      figure(1002);subplot(nwin,nwin,1);
      imagesc(rLim,xLim_p,scaledb(outAll,topdb))
      xlabel('Alongship (m)')
      ylabel('Beam (m)')
      axis xy
      title ('Composite Plan Image')
   
      % Composite image weighted by score
      outAllSc  = zeros(nf_p,nr);
      sumwt     = 0;
      for kp = 1:nPlans
         outAllSc = outAllSc+squeeze(outImage(kp,outX,:))*planScore(kp);
         sumwt    = sumwt+planScore(kp);
      end
      outAllSc  = outAllSc/sumwt;

      figure(1002);subplot(nwin,nwin,3);
      imagesc(rLim,xLim_p,scaledb(outAllSc,topdb))
      xlabel('Alongship (m)')
      ylabel('Beam (m)')
      axis xy
      title ('Weighted Plan Image')
   
      % Composite image with rubbersheet auto-registration
      image1    = outAll;
      outAll2   = 0*image1;
      for kp = 1:nPlans
         image2  = squeeze(outImage(kp,:,:));
         outAll2 = outAll2+rubberSheet(image1,image2,maxOffset,optionRS);
      end
   
      if secondPass
         image1    = outAll2;
         outAll2   = 0*image1;
         for kp = 1:nPlans
            image2  = squeeze(outImage(kp,:,:));
            outAll2 = outAll2+rubberSheet(image1,image2,maxOffset,optionRS);
         end
      end
      figure(1002);subplot(nwin,nwin,2)      
      imagesc(rLim,xLim_p,scaledb(outAll2,topdb))
      xlabel('Alongship (m)')
      ylabel('Beam (m)')
      axis xy
      title ('Composite Plan Image (Auto-registered)')
   
      % Composite image with score weighting and rubbersheet auto-registration
      image1    = outAllSc;
      outAll2   = 0*image1;
      for kp = 1:nPlans
         image2  = squeeze(outImage(kp,:,:))*planScore(kp);
         outAll2 = outAll2+rubberSheet(image1,image2,maxOffset,optionRS);
      end
   
      if secondPass
         image1    = outAll2;
         outAll2   = 0*image1;
         for kp = 1:nPlans
            image2  = squeeze(outImage(kp,:,:))*planScore(kp);
            outAll2 = outAll2+rubberSheet(image1,image2,maxOffset,optionRS);
         end
      end
   
      % Last panel in plan figure
      figure(1002);subplot(nwin,nwin,4)      
      imagesc(rLim,xLim_p,scaledb(outAll2,topdb))
      xlabel('Alongship (m)')
      ylabel('Beam (m)')
      axis xy
      title ('Weighted Plan Image (Auto-registered)')
   
      % Panel in summary figure
      figure(1003);subplot(1,nwin,2)      
      imagesc(rLim,xLim_p,scaledb(outAll2,topdb))
      xlabel('Alongship (m)')
      ylabel('Beam (m)')
      axis xy
      title ('Composite Plan Image')
      
      saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_Composite'],'fig')
      saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_Composite'],'png')
   
      % Standalone composite plan
      figure(1005);clf      
      colormap('bone')
      scale_Plan   = scaledb(outAll2,topdb);
      imagesc(rLim,xLim_p,scale_Plan)
      xlabel('Alongship (m)')
      ylabel('Beam (m)')
      axis xy
      title ('Composite Plan Image')
      
      outAll_Plan  = scale_Plan;
   
   end

%    %------------------------------------------------------------------------------------------------
%    %------------------------------------------------------------------------------------------------
%    
%    % Form 3-D images
%    
%    nThreeD = max(prof(3,:));
%    if filenumber > 0 && nThreeD > 0
%       
%       profScore = zeros(1,nThreeD);
%       
%       % Get the raw images
%       rawImage  = zeros(nThreeD,nf,nr);
%       outImage  = zeros(nThreeD,nf,nr);
%       outImage2 = zeros(nThreeD,nf,nr);
%       
%       for kp = 1:nThreeD
%          
%          for k = 1:nFrame1
%          
%             if prof(3,k) == kp && k_rmd(k) > 0
%                
%                pThreeDScore(kp)   = (fScore(3,k)/minScore)^scorePower;
%                
%                [rawImage(kp,:,:), ...
%                 outImage(kp,:,:)] = rmd2fig_s1(infile,outfile,kp,nf,nr,k_rmd(k),time(k),        ...
%                                                phi(k),phidot(k),theta(k),omega(k),df,dr,        ...
%                                                lambda2,color,rs(1:NA(k),k),rsbar,fs(1:NA(k),k), ...
%                                                xyz(4,1:NA(k),k),xyz(3,1:NA(k),k),4000);
%                
%                outImage2(kp,:,:)  = outImage(kp,:,:);
%                
%                if omega(k) < 0
%                   outImage(kp,:,:) = outImage(kp,end:-1:1,:);
%                end
%                
%             end
%             
%          end
%          
%       end
%       
%       save(['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_RawThreeDFrames'],'rawImage')
%       save(['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_ThreeDFrames'],   'outImage2')
%    
%    end

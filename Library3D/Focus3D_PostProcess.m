   
   %---------------------------------------------------------------------------------------------
   %---------------------------------------------------------------------------------------------

   % PostProcess_PlotDop;
   
   %---------------------------------------------------------------------------------------------
   %---------------------------------------------------------------------------------------------

   % PostProcess_DopMovie;
   
   %---------------------------------------------------------------------------------------------
   %---------------------------------------------------------------------------------------------

   [xyz,condM,xyznoise,xyzerr] = computeXYZ(NA,nFrame,filenumber,lambda2,rsR,fsR,asR, ...
                                            xyztrueR,theta,omega,omegadot,phi,phidot, ...
                                            phidotdot,rrrsd,BadFit);
   
   condLim                     = max(75,2.5*min(condM));
   
   % Condition number for perfect rotation matrix
   if filenumber <= 0
      condMP = zeros(1,nFrame);N
      for k = 1:nFrame
         [MP,~]    = makeRotM(thetap(k),omegap(k),omegadotp(k), ...
                              phip(k),phidotp(k),phidotdotp(k),0);
         condMP(k) = cond(MP);
      end
   end

   %---------------------------------------------------------------------------------------------
   %---------------------------------------------------------------------------------------------

   % PostProcess_AutoRegister;  % Removed to reserve status

   %---------------------------------------------------------------------------------------------
   %---------------------------------------------------------------------------------------------

   PostProcess_ModNoise;
   
   %---------------------------------------------------------------------------------------------
   %---------------------------------------------------------------------------------------------
   %
   % Compute scores for profile, plan and 3-D views
   %
   
   [prof,fScore] = frameRating(xyznoise,xyzvar,NA,minScore,maxGoodScore,nFrame,Skew,condM);

   for profMethod = 1:3

      firstfigP     = 400+100*(profMethod-1);
      
      if plotXYZ && max(prof(profMethod,:)) > 0
         plotProfiles(prof(profMethod,:),time,nFrame,xyz,xyznoise,xyztrue,nr,dr,NA,1, ...
                      profMethod,firstfigP,maxData,condM,theta,omega,omegadot,phi,    ...
                      phidot,phidotdot,thetap,omegap,omegadotp,phip,phidotp,          ...
                      phidotdotp,filenumber,outfile,figType);
      end

   end

   % Compute score for String-of-Pearls
   SOPScore    = zeros(1,nFrame);
   
   ffcorr      = c1smooth(abs(CovFF_data),8);
   ffcorr      = 1-ffcorr/max(ffcorr);
   
   ffcorrbar   = max(0.9*mean(ffcorr),0.7);
   for k = 2:nFrame-1
      if ffcorr(k) > ffcorr(k-1) && ffcorr(k) > ffcorr(k+1)
         if ffcorr(k) > ffcorrbar; SOPScore(k) = 1; end
      end
   end
   
   MCA_Prof    = (SOPScore+prof(1,:))>0;
   MCA_Plan    = (SOPScore+prof(2,:))>0;

   %---------------------------------------------------------------------------------------------
   %---------------------------------------------------------------------------------------------

   PostProcess_PlotXYZNoise;
   
   %---------------------------------------------------------------------------------------------
   %---------------------------------------------------------------------------------------------

   % PostProcess_Length;  % Removed to reserve status
   
   %---------------------------------------------------------------------------------------------
   %---------------------------------------------------------------------------------------------
   
   PostProcess_ScorePlots;
   
   %---------------------------------------------------------------------------------------------
   %---------------------------------------------------------------------------------------------

   PostProcess_EstBsqHsq;
   
   %---------------------------------------------------------------------------------------------
   %---------------------------------------------------------------------------------------------
      
   PostProcess_AnalyzeMovies;

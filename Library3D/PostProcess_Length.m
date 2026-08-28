   
   % Length estimates using the old method
   
   % Condition weight functions
   condwt          = (1./(condM.^4)).*(condM<condLim);
   condwt          = condwt/sum(condwt);
   condwtBar       = mean(condwt(condM<condLim));

   % Raw length estimates for 3-D and ThinShip results
   lxyz1           = zeros(1,nFrame);
   lxyzUse         = zeros(1,nFrame);
   lxyzUMax        = zeros(1,nFrame);
   lxyzUMin        = zeros(1,nFrame);
   for k = 1:nFrame   
      lxyz1(k)    = max(xyz(1,:,k))-min(xyz(1,:,k));
      if UseMeanAngle > 0
         lxyzUse(k)  =   (UseMeanAngle)*(max(xyz(5,:,k))-min(xyz(5,:,k)))+ ...
                       (1-UseMeanAngle)*(max(xyz(4,:,k))-min(xyz(4,:,k)));
         lxyzUMax(k) = max(xyz(5,:,k));
         lxyzUMin(k) = min(xyz(5,:,k));
      else
         lxyzUse(k)  = max(xyz(4,:,k))-min(xyz(4,:,k));
         lxyzUMax(k) = max(xyz(4,:,k));
         lxyzUMin(k) = min(xyz(4,:,k));
      end
   end
   
   %-----------------------------------------------------------------------

   % Various median estimates of the ThinShip length
   
   % 1 - median of the raw thin-ship length
   TSLength_1      = median(lxyzUse);
   
   % 2 - Difference of the medians for the max and min target range
   TSLength_2      = median(lxyzUMax)-median(lxyzUMin);
   
   % 3 - Difference of the medians for the max and min target range, using
   %     a 'double median' for only the minimum range
   TSLength_3      = median(lxyzUMax)- ...
                     median(lxyzUMin(lxyzUMin<median(lxyzUMin)));
   
   % 4 - Difference of the medians for the max and min target range, using
   %     double medians for both the maximum and minimum ranges
   hq              = lxyzUMax(lxyzUMax>median(lxyzUMax));
   lq              = lxyzUMin(lxyzUMin<median(lxyzUMin));
   TSLength_4      = median(hq) - median(lq);

   % 8 - Difference of the medians for the max and min target range, using
   %     triple medians for both the maximum and minimum ranges
   TSLength_8      = median(hq(hq>median(hq))) - median(lq(lq<median(lq)));
   
   % 5 - Difference of the medians for the max and min target range, using
   %     double medians for both the maximum and minimum ranges but
   %     limiting the contribution for the maximum range
   doubleMin       = median(lxyzUMin)-median(lxyzUMin(lxyzUMin<median(lxyzUMin)));
   doubleMax       = median(lxyzUMax(lxyzUMax>median(lxyzUMax)))-median(lxyzUMax);
   TSLength_5      = TSLength_2+doubleMin+min(doubleMax,4*doubleMin);
   
   % Select the value to be used in the algorithm
   TSLength_Use    = TSLength_3;
   
   %-----------------------------------------------------------------------

   % Condition length estimates
   LengthEst1      = sum(condwt.*lxyz1);
   LengthEst4      = sum(condwt.*lxyzUse);
    
   % Profile and Plan Weighting Thin Ship Approximations
   pr              = fScore(1,:)/sum(fScore(1,:));
   pl              = fScore(2,:)/sum(fScore(2,:));
   LengthEst4pr    = sum(pr.*lxyzUse);
   LengthEst4pl    = sum(pl.*lxyzUse);
   
   % MCA median estimators for Profile+SOP and Plan+SOP frames
   LengthMCAprof   = MCA_Prof.*lxyzUse;
   LengthMCAprof   = median(LengthMCAprof(MCA_Prof>0));
   LengthMCAplan   = MCA_Plan.*lxyzUse;
   LengthMCAplan   = median(LengthMCAplan(MCA_Plan>0));
   
   % Plot for the original algorithm
   figure(163);clf
   plot(time,25*(condwt/condwtBar),'b')
   hold on
   plot(time,lxyz1.*(condM<condLim),'r')
   plot(time,lxyzUse.*(condM<condLim),'g')
   if filenumber < 1; plot(time,10*sqrt(sum(xyzerr(4,:)).*condwt),'m'); end
   title(['Weighted length estimate = ' num2str(LengthEst1)])
   xlabel('Time (s)')
   ylabel('Condition, Length (m)')
   xlim([time(1) time(end)])
   grid on; axis tight; hold off
   if filenumber < 1
      fprintf(1,' Mean xyz error (m) = %10.6f \n\n',sum(sqrt(xyzerr(4,:)).*condwt));
      legend('location','northeast')
      legend('Condition Weight','3-D Length','ThinShip Length','3-D RMS Error (0.1 m)')
   else
      legend('location','northeast')
      legend('Condition Weight','3-D Length','ThinShip Length')
   end
   saveas(gcf,[outfile '_wtL'],figType)

   %-----------------------------------------------------------------------
   %-----------------------------------------------------------------------
   
   % New version of length estimates - May 2020
   
   % X-weight based on the inverse of the x-noise variance
   xwt             = 1./xyznoise(1,:);
   xwt             = xwt/sum(xwt);
   
   % X-weighted length estimates for 3-D and ThinShip
   LengthEst1x     = sum(xwt.*lxyz1);
   LengthEst4x     = sum(xwt.*lxyzUse);
   
   %-----------------------------------------------------------------------
   
   %                Extra diagnostics
   
   % Y-weight based on the inverse of the y-noise variance
   ywt             = 1./xyznoise(2,:);
   ywt             = ywt/sum(ywt);
   
   % Z-weight based on the inverse of the z-noise variance
   zwt             = 1./xyznoise(3,:);
   zwt             = zwt/sum(zwt);
   
   % Raw width estimate for 3-D results
   Rwin            = max(round(NA(end)/10),5);
   Rwin            = min(Rwin,floor(NA(end)/2));
   MinR            = 1:Rwin;
   MaxR            = NA(end)-(Rwin-1):NA(end);
   wxyzMinR        = zeros(1,nFrame);
   wxyzMaxR        = zeros(1,nFrame);
   for k = 1:nFrame   
      wxyzMinR(k) = max(xyz(2,MinR,k))-min(xyz(2,MinR,k));
      wxyzMaxR(k) = max(xyz(2,MaxR,k))-min(xyz(2,MaxR,k));
   end
   
   % Y-weighted length estimate for 3-D
   WidthEstMinR    = sum(ywt.*wxyzMinR);
   WidthEstMaxR    = sum(ywt.*wxyzMaxR);
   
   XstdEst         = sqrt(sum(xyznoise(1,:).*xwt));
   YstdEst         = sqrt(sum(xyznoise(2,:).*ywt));
   ZstdEst         = sqrt(sum(xyznoise(3,:).*zwt));
   
   %-----------------------------------------------------------------------

   % Two alternate methods for estimating the half-width of the stern
   
   % Estimate length via the regression of the ThinShip estimate versus the
   % tangent of the aspect angle - this formula results in estimates of the
   % ship length and the half-width of the stern
   SternHalfWidthR = regression(abs(tan(phi)),lxyzUse);
   L_ThinShip_Lin  = mean(lxyzUse)-mean(abs(tan(phi)))*SternHalfWidthR;
   
   % Stern Half-width estimated for condition number weighting
   meantanphiC     = sum(condwt.*abs(tan(phi)));
   SternHalfWidthC = (LengthEst4-LengthEst1)/meantanphiC;

   %-----------------------------------------------------------------------
   %
   % Stern half-width and length estimated for X-Noise weighting
   %
   % The two above algorithms for determining the stern half-width are not
   % used for the calculation of the Best Estimate of Length. The method
   % for determining the BEL is based on the weighting by the X-noise,
   % modified to use the Rule of Thumb ship beam estimate when the data do
   % not allow a good estimate of the stern half-width.
   %
   %-----------------------------------------------------------------------

   % Rule of Thumb estimate of ship beam versus Length Overall (LOA)
   
   % Some literature on relation of beam to length
   % https://en.wikipedia.org/wiki/Beam_(nautical)#Rule_of_thumb_-_formula
   % https://en.wikipedia.org/wiki/Panamax
   % https://en.wikipedia.org/wiki/Seawaymax
   
   LOAft           = LengthEst1x/0.3048;      % LOA in feet
   Beamft          = 1+LOAft^(2/3);           % Rule of Thumb beam in feet
   BeamROT         = Beamft*0.3048;           % Beam in meters
  
   %-----------------------------------------------------------------------
   
   % X-weighted mean of abs(tan(AspectAngle)) - the absolute value allows
   % for the fact that the sign of aspect angle is irrelevant
   meantanphiX     = sum(xwt.*abs(tan(phi))); % Mean tan(phi)
   meantanphi      = mean(abs(tan(phi)));

   % X-weighted estimate of the stern half-width
   SternHalfWidthX = (LengthEst4x-LengthEst1x)/meantanphiX;
   
   % Apply the ROT limit
   if WidthROT
      
      % First guess, Width Rule of Thumb starting with the Thin Ship
      % Approximation
      meanlxyzU       = mean(lxyzUse);           % LOA in meters
      
      LOAft           = meanlxyzU/0.3048;        % LOA in feet
      Beamft          = 1+LOAft^(2/3);           % Rule of Thumb beam in feet
      BeamROT         = Beamft*0.3048;           % Beam in meters
      SternHalfWidthL = BeamROT/2;
      
      % Second guess, using correction from first guess
      meanlxyzU       = mean(lxyzUse)- ...       % LOA in meters
                        SternHalfWidthL*meantanphi;
      
      LOAft           = meanlxyzU/0.3048;        % LOA in feet
      Beamft          = 1+LOAft^(2/3);           % Rule of Thumb beam in feet
      BeamROT         = Beamft*0.3048;           % Beam in meters
      SternHalfWidthL = BeamROT/2;
      
   else
      
      SternHalfWidthL = max(BeamROT/2,SternHalfWidthX);
   
   end

   % Apply the final estimate of the stern half-width to get the Best Length
   L_Corr          = SternHalfWidthL*meantanphi;
   BestLengthX     = LengthEst4x -L_Corr;
   BestLengthM     = TSLength_Use-L_Corr;
   foreshortenedL  = max(rsA)-min(rsA);
   AvgAllLength    = (LengthEst1+LengthEst1x+BestLengthX+BestLengthM)/4;
   
   %-----------------------------------------------------------------------
   
   fprintf(1,'\n 3-D estimate of length (cond):               %10.4f\n',LengthEst1);
   fprintf(1,  ' 3-D estimate of length (Xwt):                %10.4f\n',LengthEst1x);
   fprintf(1,  ' 3-D estimate of width (Ywt):                 %10.4f %10.4f\n',WidthEstMinR,WidthEstMaxR);
   fprintf(1,  ' Estimate of XYZ errors:                      %10.4f %10.4f %10.4f\n',XstdEst,YstdEst,ZstdEst);
   
   fprintf(1,'\n ThinShip/3D estimate of length (cond):       %10.4f\n',LengthEst4);
   fprintf(1,  ' ThinShip/3D estimate of length (Xwt):        %10.4f\n',LengthEst4x);
   fprintf(1,  ' Thinship Length standard deviation:          %10.4f\n',std(lxyzUse));
   
   fprintf(1,'\n Std. Dev. Rmin, Rmax:                        %10.4f %10.4f\n',std(lxyzUMin),std(lxyzUMax));
   fprintf(1,  ' TSLength_1, TSLength_2:                      %10.4f %10.4f\n',TSLength_1,TSLength_2);
   fprintf(1,  ' TSLength_3, TSLength_4:                      %10.4f %10.4f\n',TSLength_3,TSLength_4);
   fprintf(1,  ' TSLength_5, TSLength_Use:                    %10.4f %10.4f\n',TSLength_5,TSLength_Use);
   
   fprintf(1,'\n SternHalfWidth-Cond (m):                     %10.4f\n',               ...
                 SternHalfWidthC);
   
   fprintf(1,'\n Mean Tangent of Aspect Angle, ROT Beam:      %10.4f %10.4f\n',        ...
                 meantanphiX,BeamROT);

   fprintf(1,'\n SternHalfWidth-Xwt (m), Max-Limited:         %10.4f %10.4f\n',        ...
                 SternHalfWidthX,SternHalfWidthL);

   fprintf(1,'\n Width Correction, Best Lengths (Xwt,Med):    %10.4f %10.4f %10.4f\n', ...
                 L_Corr,BestLengthX,BestLengthM);
   fprintf(1,'\n TS Length Double and Triple Medians:         %10.4f %10.4f\n',        ...
                 TSLength_4-L_Corr,TSLength_8-L_Corr);
   
   fprintf(fidall,'\n Width Correction, Best Lengths (Xwt,Med):      %8.2f %8.2f %8.2f', ...
                 L_Corr,BestLengthX,BestLengthM);
   fprintf(fidall,'\n TS Length Double and Triple Medians:           %8.2f %8.2f\n',      ...
                 TSLength_4-L_Corr,TSLength_8-L_Corr);
   fprintf(fidall,  ' Std. Dev. of Rmin, Rmax:                       %8.2f %8.2f\n',std(lxyzUMin),std(lxyzUMax));
         
   
   fprintf(1,'\n TS Length Profile and Plan Weight:           %10.4f %10.4f\n',        ...
                 LengthEst4pr-L_Corr,LengthEst4pl-L_Corr);
   fprintf(1,'\n TS Length MCA_Prof and MCA_Plan:             %10.4f %10.4f\n',        ...
                 LengthMCAprof-L_Corr,LengthMCAplan-L_Corr);
              
   fprintf(1,'\n Lengths from 4 Methods:                      %10.4f %10.4f %10.4f %10.4f\n', ...
                 LengthEst1,LengthEst1x,BestLengthX,BestLengthM);
   fprintf(1,'\n Average Lengths from 4 Methods:              %10.4f\n',               ...
                 AvgAllLength);
              
   fprintf(1,'\n Correction for aspect angle from initial cue:%10.4f\n\n',           ...
                 sign(mean(phi))*(phi(end)-phi(1))*180/pi/2);
              
   %-----------------------------------------------------------------------
   
   figure(164);clf
   plot(time,25*(xwt/mean(xwt)),'b')
   hold on
   plot(time,lxyz1.*(xwt>0.05*mean(xwt)),'r')
   plot(time,lxyzUse.*(xwt>0.05*mean(xwt)),'g')
   if filenumber < 1; plot(time,10*sqrt(xyzerr(4,:)).*(xwt>0.05*mean(xwt)),'m'); end
   title(['Weighted length estimate = ' num2str(BestLengthM)])
   xlabel('Time (s)')
   ylabel('X-Weight, Length (m)')
   xlim([time(1) time(end)])
   grid on; axis tight; hold off
   if filenumber < 1
      fprintf(1,' Mean xyz error (m) = %10.6f \n\n',sum(sqrt(xyzerr(4,:)).*xwt));
      legend('location','northeast')
      legend('X-Weight','3-D Length','ThinShip Length','3-D RMS Error (0.1 m)')
   else
      legend('location','northeast')
      legend('X-Weight','3-D Length','ThinShip Length')
   end
   saveas(gcf,[outfile '_wtL'],figType)

   figure(164);clf
   hold on
   plot(time,foreshortenedL,'m')
   plot(time,lxyz1,'r')
   plot(time,lxyzUse,'g')
   plot(time,BestLengthX*ones(1,numel(time)),'--r')
   plot(time,BestLengthM*ones(1,numel(time)),'--g')
   title ('Elementary Length Estimates')
   xlabel('Time (s)')
   ylabel('Length (m)')
   legend('location','east')
   legend('Foreshortened','3-D','ThinShip','Final Length X','Final Length M')
   axis tight; grid on; hold off
   ylim([min(foreshortenedL) max(lxyzUse)])
   saveas(gcf,[outfile '_wtLength'],figType)
   saveas(gcf,['Length\' sprintf('%i',filenumber) '_' sprintf('%i',UsePGAtgts) '_L'],'fig')
   
   figure(165);clf
   scatter(abs(tan(phi)),lxyzUse)
   hold on
   plot(abs(tan(phi)),L_ThinShip_Lin+abs(tan(phi))*SternHalfWidthR,'r')
   title ('Regression of ThinShip Length vs Tangent(phi)')
   xlabel('Tangent(phi)')
   ylabel('ThinShip Length (m)')
   axis tight; grid on
   
   figure(166);clf
   hold on
   histogram(lxyzUse,200,'FaceColor','r')
   axis tight; grid on
   
   figure(167);clf
   plot(time,lxyzUse,'b')
   hold on
   plot(time,lxyzUMax,'r')
   plot(time,lxyzUMin,'g')
   plot(time,median(lxyzUse)*ones(1,nFrame),'--b')
   plot(time,median(lxyzUMax)*ones(1,nFrame),'--r')
   plot(time,median(lxyzUMin)*ones(1,nFrame),'--g')
   legend('ThinShip','TS\_Max','TS\_Min')
   xlabel('Time (s)')
   ylabel('Length (m)')
   axis tight; grid on; hold off
   saveas(gcf,[outfile '_rminmax'],figType)
   saveas(gcf,['Length\' sprintf('%i',filenumber) '_' sprintf('%i',UsePGAtgts) '_RMinMax'],'fig')

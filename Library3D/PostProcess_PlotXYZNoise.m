   
   figure(153);clf
   plot(time,condM/max(condM),'b')
   hold on
   plot(time,ffcorr,'r')
   plot(time,SOPScore,'g')
   plot(time,prof(1,:)>0,'m')
   title ('Scores for String-of-Pearls')
   xlabel('Time (s)')
   ylabel('Normalized Score')
   legend('Condition Number','1-Doppler Variance','SOP Score','Profile Score')
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_SOP'],figType)
   
   figure(154);clf
   plot(time,10*log10(condM))
   hold on
   plot(time,10*log10(xyznoise(4,:)),'--b')
   plot(time,10*log10(condLim*ones(nFrame,1)),'r')
   if filenumber <= 0
      plot(time,10*log10(condMP),'g')
      legend('location','northeast')
      legend('Estimated','TotalNoise XYZ (dbm2)','Threshold','Exact')
   else
      legend('location','northeast')
      legend('Estimated','TotalNoise XYZ (dbm2)','Threshold')
   end
   xlabel('Time (sec)')
   ylabel('Condition number (dB)')
   title ('underscore_wanted','Interpreter','none')
   title ([ifile ': Condition Number for 3-D Matrix Inversion'])
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_cond'],figType)

   figure(155);clf
   plot(time,10*log10(condM))
   hold on
   plot(time,10*log10(xyznoise(4,:)),'--b')
   plot(time,10*log10(condLim*ones(nFrame,1)),'r')
   plot(time,20*D_data/std(D_data),'g')
   legend('location','northeast')
   legend('Estimated','TotalNoise XYZ (dbm2)','Threshold','D\_data')
   xlabel('Time (sec)')
   ylabel('Condition number (dB)')
   title ('underscore_wanted','Interpreter','none')
   title ([ifile ': Condition Number for 3-D Matrix Inversion'])
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_cond'],figType)

   if filenumber < 1  %  Perfect cases - plot actual errors

      figure(156);clf
      plot(time,10*log10(xyzerr(1,:)),'b')
      hold on
      plot(time,10*log10(xyzerr(2,:)),'r')
      plot(time,10*log10(xyzerr(3,:)),'g')
      plot(time,10*log10(xyzerr(4,:)),'k')
      title ('Perfect Case - Errors in scatterer location')
      legend('location','northeast')
      legend('X-Error','Y-Error','Z-Error','TotalError')
      xlabel('Time (s)')
      ylabel('Error of [X,Y,Z] (dbm2)')
      grid on; axis tight; hold off
      saveas(gcf,[outfile '_perfXYZerrors'],figType)

   end

   figure(157);clf
   plot(time,10*log10(xyznoise(1,:)),'b')
   hold on
   plot(time,10*log10(xyznoise(2,:)),'r')
   plot(time,10*log10(xyznoise(3,:)),'g')
   plot(time,10*log10(xyznoise(4,:)),'k')
   title ('Modeled noise in scatterer location based on the Rotation Matrix')
   legend('location','northeast')
   legend('X-Noise','Y-Noise','Z-Noise','TotalNoise')
   xlabel('Time (s)')
   ylabel('Variance of [X,Y,Z] (dbm2)')
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_modeledNoise'],figType)

   figure(158);clf
   plot(time,10*log10(xyzvar(1,:)),'b')
   hold on
   plot(time,10*log10(xyzvar(2,:)),'r')
   plot(time,10*log10(xyzvar(3,:)),'g')
   plot(time,10*log10(xyzvar(4,:)),'k')
   title ('Variance of estimated scatterer location')
   legend('location','northeast')
   legend('X-Var','Y-Var','Z-Var','TotalVar')
   xlabel('Time (s)')
   ylabel('Variance of [X,Y,Z] (dbm2)')
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_XYZvar'],figType)

   %---------------------------------------------------------------------------------------------
   %---------------------------------------------------------------------------------------------

   figure(159);clf
   plot(time,10*log10(xyznoise(1,:)),'b')
   hold on
   plot(time,10*log10(xyzvar(1,:)),'r')
   title ('Modeled noise versus X-variance')
   legend('location','northeast')
   legend('X-Noise','X-Var')
   xlabel('Time (s)')
   ylabel('Variance of X (dbm2)')
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_X'],figType)

   figure(160);clf
   plot(time,10*log10(xyznoise(2,:)),'b')
   hold on
   plot(time,10*log10(xyzvar(2,:)),'r')
   title ('Modeled noise versus Y-Variance')
   legend('location','northeast')
   legend('Y-Noise','Y-Var')
   xlabel('Time (s)')
   ylabel('Variance of Y (dbm2)')
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_Y'],figType)

   figure(161);clf
   plot(time,10*log10(xyznoise(3,:)),'b')
   hold on
   plot(time,10*log10(xyzvar(3,:)),'r')
   title ('Modeled noise versus Z-Variance')
   legend('location','northeast')
   legend('Z-Noise','Z-Var')
   xlabel('Time (s)')
   ylabel('Variance of Z (dbm2)')
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_Z'],figType)

   figure(162);clf
   plot(time,10*log10(xyzvar(5,:)),'b')
   hold on
   plot(time,10*log10(xyznoise(1,:)),'r')
   title ('Variance of X-r/cos')
   legend('location','northeast')
   legend('X-r/(cos(phi)*cos(theta))','Modeled X-Noise')
   xlabel('Time (s)')
   ylabel('Variance (dbm2)')
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_XRCos'],figType)

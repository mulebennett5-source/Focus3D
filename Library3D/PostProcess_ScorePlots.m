   
   figure(168);clf
   plot(time,log10(fScore(1,:)),'b','LineWidth',2)
   hold on
   plot(time,log10(xyznoise(1,:)),'r','LineWidth',2)
   plot(time,log10(xyzvar(5,:)),'m','LineWidth',2)
   plot(time,delta,'g','LineWidth',2);
   title ('X-Score Analysis')
   xlabel('Time (s)')
   ylabel('Log10 X-Score, etc, delta-weight')
   legend('location','south')
   legend('X-Score','X-Noise','Var(x-r/cos)','r/(cos(phi)*cos(theta)) Weight')
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_Xscore'],figType)
   
   % All-score plot without limit and threshold
   
   figureALL   = figure(169);clf
   axesALL     = axes('Parent',figureALL,'FontWeight','bold','FontSize',14);
   box(axesALL,'on'); grid(axesALL,'on'); hold(axesALL,'on');
   plot(time,10*log10(fScore(1,:)),'b','LineWidth',2)
   plot(time,10*log10(fScore(2,:)),'r','LineWidth',2)
   plot(time,10*log10(fScore(3,:)),'g','LineWidth',2)
   plot(time,10*log10(minScore)+0*(1:nFrame),'--m','LineWidth',2)
   title ('Scores for Profile, Plan and 3-D Views')
   xlabel('Time (s)')
   ylabel('dB(Score)')
   legend('location','south')
   legend('Z-Score','Y-Score','3D-Score','Threshold')
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_allScores'],figType)

   % Individual score plots

   fScore(:)   = max(fScore(:),1);
   
   smax        = 10*log10(minScore);
   smax        = max(smax,max(10*log10(fScore(1,:))));
   smax        = max(smax,max(abs(omega)*10000/pi));
   smax        = max(smax,max(abs(phidot)*10000/pi));
   
   figurePR    = figure(170);clf
   axesPR      = axes('Parent',figurePR,'FontWeight','bold','FontSize',14);
   box(axesPR,'on'); grid(axesPR,'on'); hold(axesPR,'on');
   plot(time,10*log10(fScore(1,:)),'b','LineWidth',2)
   plot(time,abs(phidot)*10000/pi,'r','LineWidth',2)
   plot(time,abs(omega)*10000/pi,'g','LineWidth',2)
   plot(time,10*log10(minScore)+0*(1:nFrame),'--m','LineWidth',2)
   if max(prof(1,:)) > 0
      for k = 1:nFrame
         if prof(1,k) > 0
            if prof(1,k) == 1
               plot((time(k):1e-6:time(k)+1e-6),(0:smax:smax),'--k','LineWidth',2);
               legend('location','south')
               legend('log(Z-Score)','Azimuth Rate','Tilt Rate','Threshold','Selected Frames')
            else
               hline = plot((time(k):1e-6:time(k)+1e-6),(0:smax:smax),'--k','LineWidth',2);
               set(get(get(hline,'Annotation'),'LegendInformation'),...
                   'IconDisplayStyle','off'); % Exclude line from legend
            end
         end
      end
   else
      legend('location','south')
      legend('log(Z-Score)','Azimuth Rate','Tilt Rate','Threshold')
   end
   title ('Profile Score vs Azimuth and Tilt Rates')
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_ProfScore'],figType)
      
   smax        = 10*log10(minScore);
   smax        = max(smax,max(10*log10(fScore(:,2))));
   smax        = max(smax,max(abs(omega)*10000/pi));
   smax        = max(smax,max(abs(phidot)*10000/pi));
   
   figurePL    = figure(171);clf
   axesPL      = axes('Parent',figurePL,'FontWeight','bold','FontSize',14);
   box(axesPL,'on'); grid(axesPL,'on'); hold(axesPL,'on');
   plot(time,10*log10(fScore(2,:)),'b','LineWidth',3)
   plot(time,abs(phidot)*10000/pi,'r','LineWidth',2)
   plot(time,abs(omega)*10000/pi,'g','LineWidth',2)
   plot(time,10*log10(minScore)+0*(1:nFrame),'--m','LineWidth',2)
   if max(prof(2,:)) > 0
      for k = 1:nFrame
         if prof(2,k) > 0
            if prof(2,k) == 1
               plot((time(k):1e-6:time(k)+1e-6),(0:smax:smax),'--k','LineWidth',2);
               legend('location','south')
               legend('log(Y-Score)','Azimuth Rate','Tilt Rate','Threshold','Selected Frames')
            else
               hline = plot((time(k):1e-6:time(k)+1e-6),(0:smax:smax),'--k','LineWidth',2);
               set(get(get(hline,'Annotation'),'LegendInformation'),...
                   'IconDisplayStyle','off'); % Exclude line from legend
            end
         end
      end
   else
      legend('location','south')
      legend('log(Y-Score)','Azimuth Rate','Tilt Rate','Threshold')
   end
   title ('Plan Score vs Azimuth and Tilt Rates')
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_PlanScore'],figType)
      
   smax        = 10*log10(minScore);
   smax        = max(smax,max(10*log10(fScore(3,:))));
   smax        = max(smax,max(abs(omega)*10000/pi));
   smax        = max(smax,max(abs(phidot)*10000/pi));
   
   figure3D    = figure(172);clf
   axes3D      = axes('Parent',figure3D,'FontWeight','bold','FontSize',14);
   box(axes3D,'on'); grid(axes3D,'on'); hold(axes3D,'on');
   plot(time,10*log10(fScore(3,:)),'b','LineWidth',3)
   plot(time,abs(phidot)*10000/pi,'r','LineWidth',2)
   plot(time,abs(omega)*10000/pi,'g','LineWidth',2)
   plot(time,10*log10(minScore)+0*(1:nFrame),'--m','LineWidth',2)
   if max(prof(3,:)) > 0
      for k = 1:nFrame
         if prof(3,k) > 0
            if prof(3,k) == 1
               plot((time(k):1e-6:time(k)+1e-6),(0:smax:smax),'--k','LineWidth',2);
               legend('location','south')
               legend('log(3D-Score)','Azimuth Rate','Tilt Rate','Threshold','Selected Frames')
            else
               hline = plot((time(k):1e-6:time(k)+1e-6),(0:smax:smax),'--k','LineWidth',2);
               set(get(get(hline,'Annotation'),'LegendInformation'),...
                   'IconDisplayStyle','off'); % Exclude line from legend
            end
         end
      end
   else
      legend('location','south')
      legend('log(3D-Score)','Azimuth Rate','Tilt Rate','Threshold')
   end
   title ('3-D Score vs Azimuth and Tilt Rates')
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_3DScore'],figType)
      
   ywt           = fScore(2,:)/sum(fScore(2,:));  % Plan weight
   zwt           = fScore(1,:)/sum(fScore(1,:));  % Profile weight

   [BarY,StdY,~, ...
    BarZ,StdZ,~] = ellipseAngleCompute(xyz,nFrame,ywt,zwt);
   
   fprintf(1,' Mean and Std of X-Y X-Z Angles (degrees):    %10.4f %10.4f %10.4f %10.4f\n', ...
               BarY,StdY,BarZ,StdZ);
   
   figure(173)
   plot(ywt,'b')
   hold on
   plot(zwt,'r')
   title ('Elliptical Weights')
   xlabel('Time (s)')
   ylabel('Weight')
   legend('Y','Z')
   axis tight; grid on; hold off

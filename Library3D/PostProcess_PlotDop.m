   % Plot Doppler variance
   
   figure(221);clf
   plot(time,C(3,:),'b')
   hold on
   plot(time,dopVar/lambda2^2,'r')
   title ('underscore_wanted','Interpreter','none')
   title ([ifile ': Doppler Variance'])
   xlabel('Time (s)')
   ylabel('Doppler Variance (Hz^2)')
   legend('location','north')
   legend('Raw Data','Centerline Corrected')
   axis tight; grid on; hold off
   saveas(gcf,[outfile '_dopVar'],figType)

   % Plot Doppler skewness

   figure(222);clf
   plot(time,Skew,'b')
   legend('location','northeast')
   legend('Skew')
   title ('underscore_wanted','Interpreter','none')
   title ([ifile ': Doppler Skewness'])
   xlabel('Time (s)')
   ylabel('Doppler Skewness')
   axis tight; grid on; hold off
   saveas(gcf,[outfile '_Skew'],figType)

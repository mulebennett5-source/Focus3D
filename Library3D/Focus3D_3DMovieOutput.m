
movie            = VideoWriter([outfile '_xyztgts']);
movie.FrameRate  = 15;
open(movie)

figure(191);clf
set(gcf,'position',[100 50 nr+160 nr+140])

kf               = 0;

for k = 1:nFrame

   if condM(k) < condLim

      kf      = kf+1;

      plot3(xyz(1,1:NA(k),k),xyz(2,1:NA(k),k),xyz(3,1:NA(k),k),'.')

      xlim([-nr*dr/2 nr*dr/2])
      ylim([-nr*dr/4 nr*dr/4])
      zlim([-nr*dr/4 nr*dr/4])

      title (['Frame number ' num2str(k) ' Time = ' num2str(time(k)) ...
              ' Cond = ' num2str(condM(k))]);
      axis xy
      xlabel('Long Axis (m)')
      ylabel('Beam (m)')
      zlabel('Height (m)')

      % Write each frame to the movie file
      set(gca,'nextplot','replacechildren');
      currFrame = getframe(gcf);
      writeVideo(movie,currFrame);

   end  %  if condM(k) < condLim

end     %  Loop over frames

close(movie)

if filenumber < 1

   % Plot xyz error for frames selected by condition number
   figure(192);clf
   plot(time,log10(xyzerr(1,:)').*(condM<condLim),'b')
   hold on
   plot(time,log10(xyzerr(2,:)').*(condM<condLim),'r')
   plot(time,log10(xyzerr(3,:)').*(condM<condLim),'g')
   title ('xyz error for frames selected by condition number')
   legend('location','northeast')
   legend('x-StdDev (m)','y-StdDev (m)','z-StdDev (m)')
   grid on; axis tight
   hold off

   % Plot xyz error for all frames
   figure(193);clf
   plot(time,log10(xyzerr(1,:)'),'b')
   hold on
   plot(time,log10(xyzerr(2,:)'),'r')
   plot(time,log10(xyzerr(3,:)'),'g')
   plot(time,log10(condM),'m')
   title ('xyz error for all frames')
   legend('location','northeast')
   legend('x-StdDev (m)','y-StdDev (m)','z-StdDev (m)','Condition Number')
   grid on; axis tight
   hold off

end

   %------------------------------------------------------------------------------------------------
   %------------------------------------------------------------------------------------------------
   %
   % Produce a movie of the raw range-Doppler positions of the selected scatterers - this is useful
   % for identifying outliers due to clutter, etc
   %
   if scatterMovie
   
      % Create avi object
      movie           = VideoWriter([ifile '_rf']);
      movie.FrameRate = 15;
      open(movie)

      % Doppler coordinate
      fLim            = ((1:nf)-fix(nf/2))'*df;

      % Plot both axes in cross-range image using the range cell value
      rLim            = ((1:nr)-fix(nr/2))'*dr;
      
      figure(151);clf
 
      for k = 1:nFrame
         
         scatter(rs(1:NA(k),k),fs(1:NA(k),k))
         xlim([min(rLim) max(rLim)])
         ylim([min(fLim)/2 max(fLim)/2])
         title(['Time = ' sprintf('%10.2f',time(k))])
      
         % pause
         
         % Write each frame to the file
         set(gca,'nextplot','replacechildren');
         currFrame = getframe(gcf);
         writeVideo(movie,currFrame);
      
      end

      close(movie)
   
   end

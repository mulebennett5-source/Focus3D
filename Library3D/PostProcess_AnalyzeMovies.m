   
   if filenumber > 0  && UsePGAtgts ~= 4 %  No mca and rmd files are expected for Case 0 or less
    
      % Interpolate omega and other variables to the times of the range-Doppler movie frames
      
      if filenumber <= size(ifiles,1)

         % Create target file from intensity images
         mca    = load([infile '.mca2']);

         if ~isempty(mca)

            time_s = mca(:,3)';          % Frame times from ISAR processor
            N_s    = numel(time_s);      % Number of frames

         end

      else

         % Triton data is only quantized at 1 second so we need to
         % replace these times with a linear fit

         time_s = frtimes-frtimes(1);
         N_s    = numel(time_s);
         dtime  = time_s(end)/N_s;

         for k = 1:N_s
            time_s(k) = (k-1)*dtime;
         end

      end
         
      % Determine nearest frame in time

      k_rmd   = zeros(1,nFrame);

      dtbar   = mean(diff(time));

      nFrame1 = 0;
      for k = 1:nFrame

         timeDiff     = abs(time_s-time(k));
         [dtmin,kmin] = min(timeDiff);

         if dtmin < dtbar/2
            k_rmd(k) = kmin;
            nFrame1  = nFrame1+1;
         end

      end

      if nFrame1 > 0; prof = prof(:,1:nFrame1); end

      Focus3D_CompositeImages;

      if nProfiles+nPlans > 0

         figure(1621);clf
         hold on

         if nProfiles && exist('rLim','var')
            mean_Prof = mean(outAll_Prof);
            plot(rLim,mean_Prof/mean(mean_Prof),'b')
         end
   
         if nPlans && exist('rLim','var')
            mean_Plan = mean(outAll_Plan);
            plot(rLim,mean_Plan/mean(mean_Plan),'r')
         end

         title ('Relative Power vs Along Ship')
         xlabel('Along Ship (m)')
         ylabel('Relative Power')
         if     nPlans    == 0
            legend('Profile')
         elseif nProfiles == 0
            legend('Plan')
         else
            legend('Profile','Plan')
         end
         axis tight; grid on; hold off

         saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_ProfPlanPower'],'fig')
         saveas(gcf,['Composite\' sprintf('%i',filenumber) '_' ifile '_' sprintf('%i',UsePGAtgts) '_ProfPlanPower'],'png')
   
      end

      %  Output movie frames

      if mod(do_xymovie,2) == 1

         % Output the image interpolated to range/cross-range in the slant plane

         Focus3D_MovieOutput;

      end

   end
   
   % Experimental version of 3-D inversion for the point targets

   if do_xymovie > 1; Focus3D_3DMovieOutput; end

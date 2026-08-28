   
   figure(174);clf
   plot(time,10*log10(xyzvar(2,:)),'b')
   hold on
   plot(time,10*log10(xyzvar(1,:)*bsqU),'--b')
   plot(time,10*log10(xyzvar(3,:)),'r')
   plot(time,10*log10(xyzvar(1,:)*hsqU),'--r')
   title ('Y and Z Variance vs Expected')
   xlabel('Time (s)')
   ylabel('Variance (dbm2)')
   legend('location','north')
   legend('Y-Variance','Expected Y-Var.','Z-Variance','Expected Z-Var.')
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_YZVar'],figType)
   
   BsqOut = zeros(1,nFrame);
   HsqOut = zeros(1,nFrame);   
   for k = 1:nFrame
      m         = 1:NA(k);
      BsqOut(k) = min(var(xyz(2,m,k))/mean(var(xyz(1,m,k))),2*bsqU);
      HsqOut(k) = min(var(xyz(3,m,k))/mean(var(xyz(1,m,k))),2*hsqU);
   end

   % All estimates of the ratios of Y and Z variances to the X variance
   fprintf(     1,'\n Bsq0, Hsq0 - Initial value:                  %10.4f %10.4f\n  ',bsq0,hsq0);
   fprintf(     1,'\n BsqU, HsqU - Final used value:               %10.4f %10.4f\n  ',bsqU,hsqU);
   fprintf(fidall,'\n Bsq0, Hsq0 - Initial value:                  %10.4f %10.4f\n  ',bsq0,hsq0);
   fprintf(fidall,'\n BsqU, HsqU - Final used value:               %10.4f %10.4f\n  ',bsqU,hsqU);
   bsqOutBar  = median(BsqOut(condM<condLim));
   hsqOutBar  = median(HsqOut(condM<condLim));
   fprintf(     1,'\n BsqOut, HsqOut - From matrix inversion:      %10.4f %10.4f\n  ',bsqOutBar,hsqOutBar);
   fprintf(fidall,'\n BsqOut, HsqOut - From matrix inversion:      %10.4f %10.4f\n  ',bsqOutBar,hsqOutBar);
     
   bsqOutBarS = mean(BsqOut.*fScore(2,:))/mean(fScore(2,:));
   hsqOutBarS = mean(HsqOut.*fScore(1,:))/mean(fScore(1,:));
   fprintf(     1,'\n BsqOut, HsqOut - From Scores:                %10.4f %10.4f\n',bsqOutBarS,hsqOutBarS);
   fprintf(fidall,'\n BsqOut, HsqOut - From Scores:                %10.4f %10.4f\n',bsqOutBarS,hsqOutBarS);
     
   figure(175);clf
   plot(time,bsq0*ones(1,nFrame),'--b')
   hold on
   plot(time,hsq0*ones(1,nFrame),'--r')
   plot(time,BsqOut.*(condM<condLim),'b')
   plot(time,HsqOut.*(condM<condLim),'r')
   title ('Ratios of Variances [bsq=var(y)/var(x),hsq=var(z)/var(x)]')
   legend('location','north')
   legend('BsqInp','HsqInp','BsqOut','HsqOut')
   grid on; axis tight; hold off
   saveas(gcf,[outfile '_BsqHsq'],figType)

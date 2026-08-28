function rmd2avi_s(rmdname,outfile,nf,nr,n1,nfr,ns,time_s,phi_s,phidot_s,theta_s, ...
                   omega_s,df,dr,lambda2)
%
% Produces AVI-file from the output of the RDRTec ISAR processor
%
%==================================================================================
%
% Input:
%
%      rmdname   Radar Movie Data file (8-bit intensity from the ISAR processor)
%
%      nf        Number of Doppler pixels per frame
%      nr        Number of range pixels per frame
%
%      n1        First frame to plot
%      nfr       Last frame to plot
%      ns        Number of frames to skip in file between output
%      time_s    Times for image frames
%      phi_s     Phase angle in the horizontal plane
%      phidot_s  Estimated horizontal rotation rate, time-dependent
%      theta_s   Estimated tilt angle, time-dependent
%      omega_s   Estimated tilt rotation rate, time-dependent
%      df        Doppler pixel (Hz) from original ISAR movie
%      dr        Range pixel (m) from original ISAR movie
%      lambda2   Half-wavelength
%
%==================================================================================
%
% File for 8-bit intensity images created by the ISAR processor
InFile          = [rmdname '.rmd'];
fidrmd = fopen(InFile,'rb');
if fidrmd <= 0
   InFile = [rmdname '.rmc'];
   fidrmd = fopen(InFile,'rb');
end 

% Create avi object
movie           = VideoWriter([outfile '_xy']);
movie.FrameRate = 15;
open(movie)

% Doppler coordinate
fLim            = ((1:nf)-fix(nf/2))'*df;

% Plot both axes in cross-range image using the range cell value
rLim            = ((1:nr)-fix(nr/2))'*dr;

% Create figure for Left and Right Images
figure(181);clf
nwin            = 2;
set(gcf,'position',[100 20 nwin*(nr+240) nr+140])
colormap('bone')

fscalelim       = 0.2*sqrt(var(phidot_s)+var(omega_s));
    
kframe          = 0;

for k = n1:ns:nfr

   kk     = k+1-n1;
    
   fscale = sqrt(phidot_s(kk)^2+omega_s(kk)^2);
    
   if fscale > fscalelim

      kframe    = kframe+1;

      % Read image frame in 8-bit form
      fseek(fidrmd,(k-1)*nf*nr,'bof');
      rdimage   = fread(fidrmd,[nf nr],'uint8=>uint8');

      %--------------------------------------------------------------------------
      %
      %       Left Image - the range-Doppler image
      %
      subplot(1,nwin,1);

      imagesc(rLim,fLim,rdimage,[0 255]);
        
      grid on

      title (['Frame number ' num2str(k) ' Time = ' num2str(time_s(kk))]);
      ylabel('Doppler (Hz)')
      xlabel('Range (m)')

      %--------------------------------------------------------------------------
      %
      %       Right Image - the cross-range scaled image
      %
      subplot(1,nwin,2)

      magnify   = 1;
        
      [a_xr]    = rotateRD(rdimage,phi_s(kk),phidot_s(kk),theta_s(kk),omega_s(kk), ...
                           magnify,df,dr,lambda2);

      imagesc(rLim,rLim/magnify,a_xr,[0 255]);
        
      grid on

      title (['Frame number ' num2str(k) ' Time = ' num2str(time_s(kk)) ' Phi = '  num2str(phi_s(kk)*180/pi)]);
      ylabel('Cross (m)')
      xlabel('Long-axis (m)')

      %--------------------------------------------------------------------------
      %
      % Write each frame to the file
      set(gca,'nextplot','replacechildren');
      currFrame = getframe(gcf);
      writeVideo(movie,currFrame);
    
   end   %  if fscale > fscalelim
        
end      %  Frames

close(movie)

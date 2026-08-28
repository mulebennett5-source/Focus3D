function [rdimage,a_xr] = rmd2fig_s1(rmdname,outfile,k,nf,nr,kframe,time,  ...
                                     phi,phidot,theta,omega,df,dr,lambda2, ...
                                     color,r,rsbar,f,x,z,firstfig)
%
% Produces Fig-file from the output of the RDRTec ISAR processor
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
%      time      Time for image frame
%      phi       Phase angle in the horizontal plane
%      phidot    Estimated horizontal rotation rate
%      theta     Estimated tilt angle
%      omega     Estimated tilt rotation rate
%      df        Doppler pixel (Hz) from original ISAR movie
%      dr        Range pixel (m) from original ISAR movie
%      lambda2   Half-wavelength
%      color     Flag for color mode in the ISAR processor
%
%==================================================================================
%
% File for 8-bit intensity images created by the ISAR processor
if color
   InFile = [rmdname '.rmc'];
else
   InFile = [rmdname '.rmd'];
end
fidrmd = fopen(InFile,'rb');

% Doppler coordinate
fLim            = ((1:nf)-fix(nf/2))'*df;

% Plot both axes in cross-range image using the range cell value
rLim            = ((1:nr)-fix(nr/2))'*dr;
xLim            = ((1:nf)-fix(nf/2))'*dr;

% Create figure for Left and Right Images
figure(firstfig+k);clf
nwin            = 2;
set(gcf,'position',[100 20 nwin*(nr+240) nf+140])
colormap('bone')

% Read image frame in 8-bit form
fseek(fidrmd,(kframe-1)*nf*nr,'bof');
rdimageIn       = fread(fidrmd,[nf nr],'uint8=>uint8');

% Do a range shift on the input image to account for the correction for the
% mean range of all the targets done in the target input routine
nr_offset       = -round(rsbar/dr);
rdimage         = circshift(rdimageIn,nr_offset,2);

%--------------------------------------------------------------------------
%
%       Left Image - the range-Doppler image
%
subplot(1,nwin,1);

imagesc(rLim,fLim,rdimage,[0 255]);

hold on
scatter(r,f,2,'g')

axis xy; grid on; hold off
title (['Frame number ' num2str(kframe) ' Time = ' num2str(time)]);
ylabel('Doppler (Hz)')
xlabel('Range (m)')

%--------------------------------------------------------------------------
%
%       Right Image - the cross-range scaled image
%
subplot(1,nwin,2)

magnify   = 1;

[a_xr]    = rotateRD(rdimage,phi,phidot,theta,omega,magnify,df,dr,lambda2);

imagesc(rLim,xLim/magnify,a_xr,[0 255]);

hold on
if omega > 0
   scatter(x,z,2,'g')
else
   scatter(x,-z,2,'g')
end

axis xy; grid on; hold off
title (['Frame number ' num2str(kframe) ' Time = ' num2str(time) ' Phi = '  num2str(phi*180/pi)]);
ylabel('Cross (m)')
xlabel('Long-axis (m)')

saveas(gcf,[outfile '_' sprintf('%i',firstfig+k) '_rmd2fig'],'fig')

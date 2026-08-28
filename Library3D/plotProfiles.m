function [] = plotProfiles(prof,time,nFrame,xyz,xyznoise,xyztrue,nr,dr,NA,pRot,     ...
                           profMethod,firstfigP,maxData,condM,theta,omega,omegadot, ...
                           phi,phidot,phidotdot,thetap,omegap,omegadotp,phip,       ...
                           phidotp,phidotdotp,filenumber,outfile,figType)

isProfile = profMethod == 1;
isPlan    = profMethod == 2;
is3D      = profMethod == 3;

% Number of views
nViews    = max(prof);
TimeP     = zeros(1,nViews);

% Arrays to store data for all profiles
Xa        = zeros(1,sum(prof>0)*maxData);
Ya        = zeros(1,sum(prof>0)*maxData);
Za        = zeros(1,sum(prof>0)*maxData);
aOffset   = 0;
Noise_xa  = 0;
Noise_ya  = 0;
Noise_za  = 0;
firsta    = zeros(1,nViews);
lasta     = zeros(1,nViews);
omegaP    = zeros(1,nViews);

r_expand  = 1/(cos(mean(phi))*cos(mean(theta)));
drlim     = abs(r_expand)*nr*dr/2;

for kProf = 1:nViews

   t_range           = prof == kProf;                      % Logical array identifying frames for this profile

   tbar              = mean(time(t_range));                % Average time for this profile
   
   omegaP(kProf)     = mean(omega(t_range));

   meancondM         = mean(condM(t_range));

   Noise_x           = sqrt(mean(xyznoise(1,t_range),2));  % Average error bar estimates for this profile
   Noise_y           = sqrt(mean(xyznoise(2,t_range),2));
   Noise_z           = sqrt(mean(xyznoise(3,t_range),2));

   Noise_xa          = Noise_xa+Noise_x;                   % Mean of all frames
   Noise_ya          = Noise_ya+Noise_y;
   Noise_za          = Noise_za+Noise_z;

   phidotm           = mean(phidot(t_range));
   omegam            = mean(omega(t_range));
   
   NFrames           = sum(t_range);                       % Total frames for this profile number

   Npoints           = sum(NA(t_range));                   % Total targets for this profile number
   firsta(kProf)     = aOffset+1;
   lasta(kProf)      = aOffset+Npoints;

   X0                = zeros(1,Npoints);                   % Arrays to hold xyz for this profile
   Y0                = zeros(1,Npoints);
   Z0                = zeros(1,Npoints);
   mOffset           = 0;

   for kFrame = 1:nFrame

      if prof(kFrame) == kProf

         m             = 1:NA(kFrame);

         X0(m+mOffset) = xyz(1,m,kFrame);
         Y0(m+mOffset) = xyz(2,m,kFrame);
         Z0(m+mOffset) = xyz(3,m,kFrame);
         
         mOffset       = mOffset+NA(kFrame);

      end

   end

   %----------------------------------------------------------------------------
   %----------------------------------------------------------------------------
   
   % Remove means, possibly adaptively rotate, compute stats, add mean back in

   Xc                = X0-mean(X0);
   Yc                = Y0-mean(Y0);
   Zc                = Z0-mean(Z0);

   if pRot                          % If pRot = 0 then Xc/Yc/Zc ends up X0/Y0/Z0
      [Xc,Yc] = rotate2xy(Xc,Yc);
      [Xc,Zc] = rotate2xy(Xc,Zc);
   end
   
   Xc                = Xc+mean(X0);
   Yc                = Yc+mean(Y0);
   Zc                = Zc+mean(Z0);
   
   %----------------------------------------------------------------------------
   %----------------------------------------------------------------------------
   
   arange            = aOffset+1:aOffset+Npoints;
   Xa(1,arange)      = Xc;
   Ya(1,arange)      = Yc;
   Za(1,arange)      = Zc;
   aOffset           = aOffset+Npoints;
   TimeP(kProf)      = tbar;
   
   figure(firstfigP+kProf);clf
   set(gcf,'position',[0 0 2*(nr+360) nr+140])

   %----------------------------------------------------------------------------
   %----------------------------------------------------------------------------
   
   if isProfile || is3D

      if is3D; subplot(1,2,1); end

      scatter(Xc(:),Zc(:),'b','filled')

      if ~isempty(xyztrue)

         hold on
         scatter(xyztrue(1,:),xyztrue(3,:),'r')
         hold off

      end

      xlim  ([-drlim drlim])
      xlabel('Alongship (m)')
      title (['Profile:' '  Time = '  sprintf('%7.2f',tbar)          ...
                         '  Omega = ' sprintf('%5.1f',omegam*180/pi) ...
                         '  Noise-X = ' sprintf('%5.1f',Noise_x)         ...
                         '  Noise-Z = ' sprintf('%5.1f',Noise_z)])
      ylim  ([-drlim/2 drlim/2])
      ylabel('Vertical (m)')

   end

   %----------------------------------------------------------------------------
   %----------------------------------------------------------------------------
   
   if isPlan || is3D

      if is3D; subplot(1,2,2); end

      scatter(Xc(:),Yc(:),'g','filled')

      if ~isempty(xyztrue)

         hold on
         scatter(xyztrue(1,:),xyztrue(2,:),'r')
         hold off

      end

      xlim  ([-drlim drlim])
      xlabel('Alongship (m)')
      title (['Plan:' '  Time = '    sprintf('%7.2f',tbar)           ...
                      '  Phidot = '  sprintf('%5.1f',phidotm*180/pi) ...
                      '  Noise-X = ' sprintf('%5.1f',Noise_x)          ...
                      '  Noise-Y = ' sprintf('%5.1f',Noise_y)])
      ylim  ([-drlim/2 drlim/2])
      ylabel('Beam (m)')

   end

   saveas(gcf,[outfile '_' num2str(firstfigP+kProf) '_PrPl'],figType)

   %----------------------------------------------------------------------------
   %----------------------------------------------------------------------------
   
   if firstfigP == 600
      
      figure(700+kProf);clf
      plot3(Xc,Yc,Zc,'.')

      s           = 1;
      xlim  ([-s*nr*dr/2 s*nr*dr/2])
      ylim  ([-s*nr*dr/4 s*nr*dr/4])
      zlim  ([-s*nr*dr/4 s*nr*dr/4])

      title (['Frame number ' num2str(kProf) '   Time = ' sprintf('%8.2f',tbar) ...
              '   Cond = ' sprintf('%8.2f',meancondM)]);
      xlabel('Alongship (m)')
      ylabel('Beam (m)')
      zlabel('Height (m)')

      saveas(gcf,[outfile '_' num2str(700+kProf) '_3D'],figType)
      
   end

   fprintf(1,'\n Profile number, time, NFrames, Npoints, condition number:    %11i %6.2f %6i %6i %6.0f\n',       ...
             kProf,tbar,NFrames,Npoints,meancondM);

   degr      = 180/pi;
   fprintf(1,   ' Theta, Omega, Omegadot, phi, phidot, phidotdot:       %10.3f %6.3f %6.3f %6.3f %6.3f %6.3f\n', ...
             mean(theta(t_range))*degr,mean(omega(t_range))*degr,mean(omegadot(t_range))*degr, ...
             mean(phi(t_range))*degr,mean(phidot(t_range))*degr,mean(phidotdot(t_range))*degr);

   if filenumber <= 1
      fprintf(1,' Thetap, Omegap, Omegadotp, phip, phidopt, phidotdotp: %10.3f %6.3f %6.3f %6.3f %6.3f %6.3f\n', ...
                mean(thetap(t_range))*degr,mean(omegap(t_range))*degr,mean(omegadotp(t_range))*degr, ...
                mean(phip(t_range))*degr,mean(phidotp(t_range))*degr,mean(phidotdotp(t_range))*degr);
   end

end  %  for kProf = 1:nViews

%-------------------------------------------------------------------------------
%-------------------------------------------------------------------------------
   
% Shorten the 'all' arrays to actual points used
Xa          = Xa(1:aOffset);
Ya          = Ya(1:aOffset);
Za          = Za(1:aOffset);

% Edit the points to get a consistent set
[X,Y,Z]     = editXYZall(profMethod,Xa,Ya,Za,firsta,lasta,nViews,TimeP);

fprintf(1,'\n Variance of X, Y, Z before editing: %10.2f %10.2f %10.2f\n',  var(Xa),var(Ya),var(Za));
fprintf(1,'\n Variance ratios before editing:     %10.4f %10.4f %10.4f\n',  1,var(Ya)/var(Xa),var(Za)/var(Xa));
fprintf(1,'\n Variance of X, Y, Z after editing:  %10.2f %10.2f %10.2f\n',  var(X), var(Y), var(Z));
fprintf(1,'\n Variance ratios after editing:      %10.4f %10.4f %10.4f\n\n',1,var(Y)/var(X),var(Z)/var(X));

%-------------------------------------------------------------------------------
%-------------------------------------------------------------------------------
   
if firstfigP == 400

   figure(firstfigP);clf
   scatter(X,Z,'.')

   xlim  ([-drlim drlim])
   xlabel('Alongship (m)')
   title (['Profile:' '  Time = All'                                 ...
                      '  Noise-X = ' sprintf('%5.1f',Noise_xa/nViews) ...
                      '  Noise-Z = ' sprintf('%5.1f',Noise_za/nViews)])
   ylim  ([-drlim/2 drlim/2])
   ylabel('Vertical (m)')

   save([outfile '_Profile_XZ'],'X','Z')
   
   saveas(gcf,[outfile '_' num2str(400) '_profAll'],figType)

end

%-------------------------------------------------------------------------------
%-------------------------------------------------------------------------------
   
if firstfigP == 500

   figure(firstfigP);clf
   scatter(X,Y,'.')

   xlim  ([-drlim drlim])
   xlabel('Alongship (m)')
   title (['Plan:' '  Time = All'                                 ...
                   '  Noise-X = ' sprintf('%5.1f',Noise_xa/nViews) ...
                   '  Noise-Y = ' sprintf('%5.1f',Noise_ya/nViews)])
   ylim  ([-drlim/2 drlim/2])
   ylabel('Beam (m)')

   save([outfile '_Plan_XY'],'X','Y')
   
   saveas(gcf,[outfile '_' num2str(firstfigP) '_planAll'],figType)

end

%-------------------------------------------------------------------------------
%-------------------------------------------------------------------------------
   
if firstfigP == 600

   % 3-D scatter plot of all points
   figure(700);clf
   plot3(X,Y,Z,'.')

   s           = 1;
   xlim  ([-s*nr*dr/2 s*nr*dr/2])
   ylim  ([-s*nr*dr/4 s*nr*dr/4])
   zlim  ([-s*nr*dr/4 s*nr*dr/4])

   title ('3-D View   Time = All')
   xlabel('Alongship (m)')
   ylabel('Beam (m)')
   zlabel('Height (m)')

   saveas(gcf,[outfile '_' num2str(700) '_3DAll'],figType)

end

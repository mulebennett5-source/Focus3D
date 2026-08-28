function [X,Y,Z] = editXYZall(profMethod,Xa,Ya,Za,firsta,lasta,nProfiles,TimeP)

%-----------------------------------------------------------------------------------------------
%-----------------------------------------------------------------------------------------------

nP             = numel(Xa);

SD_x           = zeros(1,nProfiles);
SD_y           = zeros(1,nProfiles);
SD_z           = zeros(1,nProfiles);
Cor_xy         = zeros(1,nProfiles);
Cor_xz         = zeros(1,nProfiles);

fprintf(1,'\n');

for k = 1:nProfiles
   
   SD_x(k)   = std(Xa(firsta(k):lasta(k)));
   SD_y(k)   = std(Ya(firsta(k):lasta(k)));
   SD_z(k)   = std(Za(firsta(k):lasta(k)));
   Cor_xy(k) = correlation(Xa(firsta(k):lasta(k)),Ya(firsta(k):lasta(k)));
   Cor_xz(k) = correlation(Xa(firsta(k):lasta(k)),Za(firsta(k):lasta(k)));
   
   fprintf(1,' Profile, Time, SD_x, SD_y, SD_z, SD_f, SD_a, Cor_xy, Cor_xz:  %10i %10.4f %10.4f %10.4f %10.4f %10.4f %10.4f %10.4f %10.4f\n', ...
             k,TimeP(k),SD_x(k),SD_y(k),SD_z(k),Cor_xy(k),Cor_xz(k));

end

fprintf(1,'\n Profiles, MEAN SD_x, SD_y, SD_z, SD_f, SD_a, Cor_xy, Cor_xz:  %10i %21.4f %10.4f %10.4f %10.4f %10.4f %10.4f %10.4f\n\n', ...
          nProfiles,mean(SD_x),mean(SD_y),mean(SD_z),mean(Cor_xy),mean(Cor_xz));
       
%-----------------------------------------------------------------------------------------------
%-----------------------------------------------------------------------------------------------

usePoint       = ones(1,nP);

medSD_x        = median(SD_x);
medSD_y        = median(SD_y);
medSD_z        = median(SD_z);

goodProfiles   = ones(1,nProfiles);

if sum(goodProfiles) > 2
   for k = 1:nProfiles
      if SD_x(k) > 1.6*medSD_x      
         goodProfiles(k)              = 0;
         usePoint(firsta(k):lasta(k)) = 0;
         fprintf(1,'\n Profile %i removed (High Median-X)\n',k);
      end
   end
end

if sum(goodProfiles) > 2
   for k = 1:nProfiles
      if profMethod ~= 1 && SD_y(k) > 1.6*medSD_y      
         goodProfiles(k)              = 0;
         usePoint(firsta(k):lasta(k)) = 0;
         fprintf(1,'\n Profile %i removed (High Median-Y)\n',k);
      end
   end
end

if sum(goodProfiles) > 2
   for k = 1:nProfiles
      if SD_x(k) < medSD_x/1.6 || SD_y(k) < medSD_y/3.2
         goodProfiles(k)              = 0;
         usePoint(firsta(k):lasta(k)) = 0;
         fprintf(1,'\n Profile %i removed (Low Median-XY)\n',k);
      end
   end
end

if sum(goodProfiles) > 2
   for k = 1:nProfiles
      if SD_z(k) > 1.6*medSD_z || SD_z(k) < medSD_z/3.2
         goodProfiles(k)              = 0;
         usePoint(firsta(k):lasta(k)) = 0;
         fprintf(1,'\n Profile %i removed (Median-Z)\n',k);
      end
   end
end

%-----------------------------------------------------------------------------------------------
%-----------------------------------------------------------------------------------------------

% Clean up by producing shortened vectors containing the unedited points

X              = zeros(1,nP);
Y              = zeros(1,nP);
Z              = zeros(1,nP);

kk             = 0;

for k = 1:nP
   if usePoint(k)
      kk    = kk+1;
      X(kk) = Xa(k);
      Y(kk) = Ya(k);
      Z(kk) = Za(k);
   end
end

fprintf(1,'\n Points before and after thinning:  %4i %4i\n',nP,kk);

X        = X(1:kk);
Y        = Y(1:kk);
Z        = Z(1:kk);

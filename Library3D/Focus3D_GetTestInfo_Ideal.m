
   workd           = [dotlim(workdirin(1,:)) filesep];
   workdout        = [dotlim(workdirout(1,:)) filesep];

   if     filenumber == 1
      ifile = dotlim(ifiles(1,:));                %  Name for plot titles
   elseif filenumber == 2
      ifile = dotlim(ifiles(2,:));
   elseif filenumber == 3
      ifile = dotlim(ifiles(3,:));
   elseif filenumber == 4
      ifile = dotlim(ifiles(4,:));
   elseif filenumber == 5
      ifile = dotlim(ifiles(5,:));
   elseif filenumber == 6
      ifile = dotlim(ifiles(6,:));
   elseif filenumber == 7
      ifile = dotlim(ifiles(7,:));
   elseif filenumber == 8
      ifile = dotlim(ifiles(8,:));
   elseif filenumber == 9
      ifile = dotlim(ifiles(9,:));
   elseif filenumber == 0
      ifile = 'perfect_0';
   elseif filenumber == -1
      ifile = 'perfect_m1';
   elseif filenumber == -2
      ifile = 'perfect_m2';
   elseif filenumber == -3
      ifile = 'perfect_m3';
   elseif filenumber == -4
      ifile = 'perfect_m4';
   elseif filenumber == -5
      ifile = 'perfect_m5';
   elseif filenumber == -6
      ifile = 'perfect_m6';
   elseif filenumber == -7
      ifile = 'perfect_m7';
   elseif filenumber == -8
      ifile = 'perfect_m8';
   elseif filenumber == -9
      ifile = 'perfect_m9';
   elseif filenumber == -10
      ifile = 'perfect_m10';
   end

   infile          = [workd ifile];              %  File name for input files

   outfile         = [workdout ifile];           %  File name for output

   perf.phidot0    = 0.017453/8;                 %  Azimuth rotation rate (rad/s)

   perf.endtime    = 98500/1600;                 %  Total simulation time

   perf.phi0       = phi0_User;                  %  Average azimuth angle

   perf.period_y   = 1.2*wavePeriod0;            %  Period for yaw variations (s)

   perf.period_p   = wavePeriod0;                %  Period for pitch variations (s)

   perf.period_r   = 0.750*wavePeriod0;          %  Period for roll variations (s)

   perf.theta0     = 0;                          %  Mean tilt angle

   perf.amp_y      = 0.025;                      %  Amplitude yaw variations (rad)

   perf.amp_p      = 0.0707;                     %  Amplitude for pitch variations (rad)

   perf.amp_r      = 0.0;                        %  Amplitude for roll variations (rad)

   perf.shipFile   = 'metronome_perfect.shp';    %  Ship file - scatterer definitions

   perf.ThinShip   = thinship;                   %  Multiplier for width and height

   perf.addNoise   = 0;                          %  Multiplier for theoretical noise

   if filenumber == -1

      perf.addNoise   = 0.5;

   end

   if abs(filenumber) == 2

      % User inputs to override parameters for the perfect case

      perf.phi0       = 37.5*pi/180;                %  Mean azimuth angle

      perf.theta0     = 10*pi/180;                  %  Mean tilt angle

      disp(' '); disp([' Processing data from user-modified internal simulation: ' infile]);

   end

   if abs(filenumber) == 3

      % User inputs to override parameters for the perfect case

      perf.phi0       = 37.5*pi/180;                %  Mean azimuth angle

      perf.theta0     = 10*pi/180;                  %  Mean tilt angle

      perf.shipFile   = 'metronome_fat5.shp';       %  Ship file - scatterer definitions

   end
   
   if abs(filenumber) == 4

      % User inputs to override parameters for the perfect case

      perf.phi0       = 67.5*pi/180;                %  Mean azimuth angle

      perf.theta0     = 10*pi/180;                  %  Mean tilt angle

      perf.shipFile   = 'metronome_theta_30.shp';   %  Ship file - scatterer definitions

   end

   if abs(filenumber) == 5

      % User inputs to override parameters for the perfect case

      perf.phi0       = 67.5*pi/180;                %  Mean azimuth angle

      perf.theta0     = 10*pi/180;                  %  Mean tilt angle

      perf.shipFile   = 'metronome_fat5_30.shp';    %  Ship file - scatterer definitions

   end
   
   if abs(filenumber) == 6

      % User inputs to override parameters for the perfect case

      perf.phi0       = 37.5*pi/180;                %  Mean azimuth angle

      perf.theta0     = 10*pi/180;                  %  Mean tilt angle

      perf.amp_p      = 0.0;                        %  Amplitude for pitch variations (rad)

      perf.amp_r      = 0.100;                      %  Amplitude for roll variations (rad)

      perf.shipFile   = 'metronome_theta_r.shp';    %  Ship file - scatterer definitions

   end
   
   if abs(filenumber) == 7

      % User inputs to override parameters for the perfect case

      perf.phi0       = 37.5*pi/180;                %  Mean azimuth angle

      perf.theta0     = 10*pi/180;                  %  Mean tilt angle

      perf.amp_p      = 0.0;                        %  Amplitude for pitch variations (rad)

      perf.amp_r      = 0.100;                      %  Amplitude for roll variations (rad)

      perf.shipFile   = 'metronome_fat5_r.shp';     %  Ship file - scatterer definitions

   end
   
   if abs(filenumber) == 8

      % User inputs to override parameters for the perfect case

      perf.phi0       = 67.5*pi/180;                %  Mean azimuth angle

      perf.theta0     = 10*pi/180;                  %  Mean tilt angle

      perf.amp_p      = 0.0;                        %  Amplitude for pitch variations (rad)

      perf.amp_r      = 0.100;                      %  Amplitude for roll variations (rad)

      perf.shipFile   = 'metronome_theta_30_r.shp'; %  Ship file - scatterer definitions

   end
   
   if abs(filenumber) == 9

      % User inputs to override parameters for the perfect case

      perf.phi0       = 67.5*pi/180;                %  Mean azimuth angle

      perf.theta0     = 10*pi/180;                  %  Mean tilt angle

      perf.amp_p      = 0.0;                        %  Amplitude for pitch variations (rad)

      perf.amp_r      = 0.100;                      %  Amplitude for roll variations (rad)

      perf.shipFile   = 'metronome_fat5_30_r.shp';  %  Ship file - scatterer definitions

   end
   
   % General perfect test case (parameters vary)
   if filenumber == -10

      % User inputs to override parameters for the perfect case

      perf.phi0       = 37.5*pi/180;                %  Mean azimuth angle

      perf.theta0     = 10*pi/180;                  %  Mean tilt angle

      perf.addNoise   = 0.5;

      disp(' '); disp([' Processing data from user-modified internal simulation: ' infile]);

   end
   
   % Consistency checks - force the user input values to be the same
   % as the simulation values

   if theta0_User ~= perf.theta0
      theta0_User  = perf.theta0;
      fprintf(1,'\n Parameter override - theta0_User set to perf.theta0\n');
   end

   if phi0_User   ~= perf.phi0
      phi0_User    = perf.phi0;
      fprintf(1,'\n Parameter override - phi0_User set to perf.phi0\n\n');
   end
   
   phi0_Sign = phi0_User;
   

   % Parameters for special cases
   if filenumber == 26
      dtFrame      = 0.15;
      % wavePeriod   = 2.72;
      phi0_User    = pi/5;
      theta0_User  = 0;
      timeOffset   = 15;
      maxFrame     = 150;
      scatterMovie = 0;
   end
   
   if filenumber == 28
      dtFrame      = 0.15;
      % wavePeriod   = 6.96;
      phi0_User    = pi/5;
      theta0_User  = 0;
      timeOffset   = 15;
      maxFrame     = 200;
      scatterMovie = 0;
   end
   
   if filenumber == 29
      dtFrame      = 0.15;
      phi0_User    = pi/16;
      theta0_User  = 0;
   end
   
   if filenumber == 30
      dtFrame      = 0.15;
      phi0_User    = pi*40/180;
      theta0_User  = 0;
      scatterMovie = 0;
   end
   
   if filenumber == 14
      phi0_User    = pi/12;
      theta0_User  = 0;
      timeOffset   = 340;
      maxFrame     = 400;
   end
   
   if filenumber == 16
      phi0_User    = 55*pi/180;
      theta0_User  = 0;
      do_xymovie   = 0;
      scatterMovie = 0;
   end
   
   %----------------------------------------------------------------------------
   
   if filenumber == 17 || filenumber == 18 || filenumber == 19
      if filenumber == 17; phi0_User = 20*pi/180; end
      if filenumber == 18; phi0_User = 38*pi/180; end
      if filenumber == 19; phi0_User = 45*pi/180; end
      theta0_User  = 0;
      do_xymovie   = 0;
      plotXYZ      = 0;
   end
   
   %----------------------------------------------------------------------------
   
   % HyperComp simulations (VJ Shankar)
   
   if filenumber >= 43 && filenumber <= 48
      
      do_xymovie   = 0;
      plotXYZ      = 0;
      
      if filenumber == 43
         phi0_User    = pi*15/180;
         theta0_User  = pi*15/180;
      end
      
      if filenumber == 44
         phi0_User    = pi*45/180;
         theta0_User  = pi*20/180;
      end
      
      if filenumber == 45
         phi0_User    = pi*15/180;
         theta0_User  = pi*15/180;
      end
      
      if filenumber == 46
         phi0_User    = pi*45/180;
         theta0_User  = pi*20/180;
      end
      
      if filenumber == 47
         phi0_User    = pi*15/180;
         theta0_User  = pi*15/180;
      end
      
      if filenumber == 48
         phi0_User    = pi*45/180;
         theta0_User  = pi*20/180;
      end
      
   end
   
   if filenumber >= 49 && filenumber <= 51
      
      % Three large ships in the New York Bight from the MOSAIC radar
      % using aspect angles from the system tracker
      if filenumber == 49; phi0_User = pi*12.90/180; end  % Grande Riviere
      if filenumber == 50; phi0_User = pi*24.55/180; end  % KBS Star
      if filenumber == 51; phi0_User = pi*26.60/180; end  % Mercury Sky
      
      % Override to get correct length for Grande Riviere
      % if filenumber == 49; phi0_User = pi*21/180; end

      % Override to get correct length for KBS Star
      % if filenumber == 50; phi0_User = pi*36/180; end

      theta0_User  = pi*0/180;
      
   end
      
   if filenumber >= 52 && filenumber <= 58
      
      % Irish Warship (LE Samuel Beckett)
      
      if filenumber == 52; phi0_User = pi*44.2/180; end  % irishwarship1
      if filenumber == 53; phi0_User = pi*37.8/180; end  % irishwarship2
      if filenumber == 54; phi0_User = pi*35.3/180; end  % irishwarship3
      if filenumber == 55; phi0_User = pi*33.9/180; end  % irishwarship4
      if filenumber == 56; phi0_User = pi*33.1/180; end  % irishwarship5
      if filenumber == 57; phi0_User = pi*33.0/180; end  % irishwarship6
      if filenumber == 58; phi0_User = pi*31.3/180; end  % irishwarship7
      
      theta0_User  = pi*0/180;
      
   end
      
   if filenumber == 59  % Sean Chen's simulation of the Arleigh Burke
   
      phi0_User    = 37.5*pi/180;                %  Mean azimuth angle

      theta0_User  = 10*pi/180;                  %  Mean tilt angle
      
   end
   
   if filenumber >= 60 && filenumber <= 66
      
      % P. T. Barnum Ferry
      
      if filenumber == 60; phi0_User = pi*39.0/180; end  % barnum1
      if filenumber == 61; phi0_User = pi*35.4/180; end  % barnum2
      if filenumber == 62; phi0_User = pi*27.1/180; end  % barnum3
      if filenumber == 63; phi0_User = pi*1.54/180; end  % barnum4
      if filenumber == 64; phi0_User = pi*6.81/180; end  % barnum6
      if filenumber == 65; phi0_User = pi*43.1/180; end  % barnum8
      if filenumber == 66; phi0_User = pi*47.5/180; end  % barnum9
    
      theta0_User  = pi*0/180;
      
   end
      
   if filenumber >= 67 && filenumber <= 69
      
      % Antietam (CG-54)
      
      if filenumber == 67; phi0_User = pi*28.0/180; end
      if filenumber == 68; phi0_User = pi*48.0/180; end
      if filenumber == 69; phi0_User = pi*57.0/180; end
    
      theta0_User  = pi*0/180;
      
   end
      
   if filenumber >= 70 && filenumber <= 71
      
      % Independent Horizon
      
      if filenumber == 70; phi0_User = pi*15.9/180; end
      if filenumber == 71; phi0_User = pi*22.2/180; end
    
      theta0_User  = pi*0/180;
      
   end
      
   if filenumber >= 72 && filenumber <= 72
      
      % Shou Chen Shan
      
      if filenumber == 72; phi0_User = pi*15/180; end
    
      theta0_User  = pi*0/180;
      
   end
      
   if filenumber >= 73 && filenumber <= 95
      
      % October 2019 Very Best
      
      % % Use values derived from AIS data - signed values
      % if filenumber ==  73; phi0_Sign = -158.6*pi/180; end  % Monte Rosa 2
      % if filenumber ==  74; phi0_Sign =   50.0*pi/180; end  % Meishan Bridge 1
      % if filenumber ==  75; phi0_Sign =  171.1*pi/180; end  % Solviken 1
      % if filenumber ==  76; phi0_Sign = -158.3*pi/180; end  % KBS Star 1
      % if filenumber ==  77; phi0_Sign = -161.6*pi/180; end  % KBS Star 2
      % if filenumber ==  78; phi0_Sign =  162.3*pi/180; end  % MOL Partner 1
      % if filenumber ==  79; phi0_Sign =  165.7*pi/180; end  % MOL Partner 2
      % if filenumber ==  80; phi0_Sign =   30.5*pi/180; end  % OOCL Berlin 1
      % if filenumber ==  81; phi0_Sign = -145.5*pi/180; end  % Vienna Express 1
      % if filenumber ==  82; phi0_Sign = -157.8*pi/180; end  % Vienna Express 2
      % if filenumber ==  83; phi0_Sign =  150.8*pi/180; end  % SM New York 1
      % if filenumber ==  84; phi0_Sign =  134.4*pi/180; end  % Teno 1
      % if filenumber ==  85; phi0_Sign =  141.3*pi/180; end  % Teno 2
      % if filenumber ==  86; phi0_Sign =   34.0*pi/180; end  % CSCC Europe 1
      % if filenumber ==  87; phi0_Sign = -144.3*pi/180; end  % River Pearl 1
      % if filenumber ==  88; phi0_Sign =   41.7*pi/180; end  % CSCC Europe 2
      % if filenumber ==  89; phi0_Sign =   21.9*pi/180; end  % Rt. Hon. Paul E. Martin 1
      % if filenumber ==  90; phi0_Sign =   37.2*pi/180; end  % Rt. Hon. Paul E. Martin 2
      % if filenumber ==  91; phi0_Sign =   51.6*pi/180; end  % Maersk Izmir 1
      % if filenumber ==  92; phi0_Sign =   44.2*pi/180; end  % Maersk Izmir 2
      % if filenumber ==  93; phi0_Sign = -152.6*pi/180; end  % Bastille Street 1
      % if filenumber ==  94; phi0_Sign =  144.8*pi/180; end  % Silver Whisper 1
      % if filenumber ==  95; phi0_Sign =   45.4*pi/180; end  % Columbine Maersk 1
      
      % % Use values derived from Aux data - signed values
      % if filenumber ==  73; phi0_Sign = -144.3*pi/180; end  % Monte Rosa 2
      % if filenumber ==  74; phi0_Sign =   45.0*pi/180; end  % Meishan Bridge 1
      % if filenumber ==  75; phi0_Sign =  172.3*pi/180; end  % Solviken 1
      % if filenumber ==  76; phi0_Sign = -155.3*pi/180; end  % KBS Star 1
      % if filenumber ==  77; phi0_Sign =  175.5*pi/180; end  % KBS Star 2
      % if filenumber ==  78; phi0_Sign =  150.0*pi/180; end  % MOL Partner 1
      % if filenumber ==  79; phi0_Sign =  165.2*pi/180; end  % MOL Partner 2
      % if filenumber ==  80; phi0_Sign =   44.3*pi/180; end  % OOCL Berlin 1
      % if filenumber ==  81; phi0_Sign = -145.8*pi/180; end  % Vienna Express 1
      % if filenumber ==  82; phi0_Sign = -148.7*pi/180; end  % Vienna Express 2
      % if filenumber ==  83; phi0_Sign = -162.3*pi/180; end  % SM New York 1
      % if filenumber ==  84; phi0_Sign =  103.2*pi/180; end  % Teno 1
      % if filenumber ==  85; phi0_Sign =  175.1*pi/180; end  % Teno 2
      % if filenumber ==  86; phi0_Sign =   54.5*pi/180; end  % CSCC Europe 1
      % if filenumber ==  87; phi0_Sign = -135.0*pi/180; end  % River Pearl 1
      % if filenumber ==  88; phi0_Sign =   44.3*pi/180; end  % CSCC Europe 2
      % if filenumber ==  89; phi0_Sign =   18.0*pi/180; end  % Rt. Hon. Paul E. Martin 1
      % if filenumber ==  90; phi0_Sign =   23.2*pi/180; end  % Rt. Hon. Paul E. Martin 2
      % if filenumber ==  91; phi0_Sign =   52.1*pi/180; end  % Maersk Izmir 1
      % if filenumber ==  92; phi0_Sign =   43.9*pi/180; end  % Maersk Izmir 2
      % if filenumber ==  93; phi0_Sign = -152.4*pi/180; end  % Bastille Street 1
      % if filenumber ==  94; phi0_Sign =  146.1*pi/180; end  % Silver Whisper 1
      % if filenumber ==  95; phi0_Sign =   44.8*pi/180; end  % Columbine Maersk 1
      
      % Use values derived from IAT data - signed values
      if filenumber ==  73; phi0_Sign = -139.7*pi/180; end  % Monte Rosa 2
      if filenumber ==  74; phi0_Sign =   31.1*pi/180; end  % Meishan Bridge 1
      if filenumber ==  75; phi0_Sign =  172.8*pi/180; end  % Solviken 1
      if filenumber ==  76; phi0_Sign = -151.4*pi/180; end  % KBS Star 1
      if filenumber ==  77; phi0_Sign =  158.3*pi/180; end  % KBS Star 2
      if filenumber ==  78; phi0_Sign =  158.1*pi/180; end  % MOL Partner 1
      if filenumber ==  79; phi0_Sign =  158.4*pi/180; end  % MOL Partner 2
      if filenumber ==  80; phi0_Sign =   -8.8*pi/180; end  % OOCL Berlin 1
      if filenumber ==  81; phi0_Sign =  155.0*pi/180; end  % Vienna Express 1
      if filenumber ==  82; phi0_Sign = -142.0*pi/180; end  % Vienna Express 2
      if filenumber ==  83; phi0_Sign = -159.6*pi/180; end  % SM New York 1
      if filenumber ==  84; phi0_Sign =  103.6*pi/180; end  % Teno 1
      if filenumber ==  85; phi0_Sign = -138.8*pi/180; end  % Teno 2
      if filenumber ==  86; phi0_Sign =   56.8*pi/180; end  % CSCC Europe 1
      if filenumber ==  87; phi0_Sign = -145.7*pi/180; end  % River Pearl 1
      if filenumber ==  88; phi0_Sign =   46.6*pi/180; end  % CSCC Europe 2
      if filenumber ==  89; phi0_Sign =   27.4*pi/180; end  % Rt. Hon. Paul E. Martin 1
      if filenumber ==  90; phi0_Sign =   24.7*pi/180; end  % Rt. Hon. Paul E. Martin 2
      if filenumber ==  91; phi0_Sign =   51.3*pi/180; end  % Maersk Izmir 1
      if filenumber ==  92; phi0_Sign =   30.7*pi/180; end  % Maersk Izmir 2
      if filenumber ==  93; phi0_Sign =  151.7*pi/180; end  % Bastille Street 1
      if filenumber ==  94; phi0_Sign =  140.2*pi/180; end  % Silver Whisper 1
      if filenumber ==  95; phi0_Sign =   19.1*pi/180; end  % Columbine Maersk 1
      
      theta0_User  = pi*0/180;
      
      if filenumber ==  79; theta0_User = 2.9*pi/180; end   % MOL Partner 2
      if filenumber ==  80; theta0_User = 2.7*pi/180; end   % OOCL Berlin 1
      if filenumber ==  87; theta0_User = 5.9*pi/180; end   % River Pearl 1
      if filenumber ==  90; theta0_User = 2.1*pi/180; end   % Rt. Hon. Paul E. Martin 2
      
   end
      
   if filenumber >= 96 && filenumber <= 160
      
      % June 2020 Very Best
      
      % % Using AIS measured course and inferred aspect angle - signed values
      % if filenumber ==  96; phi0_Sign = -173.2*pi/180; end  % Barnum 6
      % if filenumber ==  97; phi0_Sign =   42.5*pi/180; end  % Budapest Bridge 2
      % if filenumber ==  98; phi0_Sign =    0.6*pi/180; end  % Colombo Express 2
      % if filenumber ==  99; phi0_Sign =  -19.0*pi/180; end  % Cosco Jasmine 1
      % if filenumber == 100; phi0_Sign =  -40.9*pi/180; end  % Cosco Jasmine 2
      % if filenumber == 101; phi0_Sign =   41.7*pi/180; end  % Elandra Spruce 1
      % if filenumber == 102; phi0_Sign =   31.3*pi/180; end  % Elbspirit 1
      % if filenumber == 103; phi0_Sign =  -20.7*pi/180; end  % Maersk Bahamas 1
      % if filenumber == 104; phi0_Sign =  -43.7*pi/180; end  % Maersk Columbus 2
      % if filenumber == 105; phi0_Sign =  146.9*pi/180; end  % Medi Atlantico 5
      % if filenumber == 106; phi0_Sign =  139.8*pi/180; end  % MSC Heidi 3
      % if filenumber == 107; phi0_Sign =  155.2*pi/180; end  % MSC Krystal 2
      % if filenumber == 108; phi0_Sign =  172.7*pi/180; end  % Overseas Chinook 2
      % if filenumber == 109; phi0_Sign =  -28.2*pi/180; end  % Overseas Chinook 3
      % if filenumber == 110; phi0_Sign =  140.2*pi/180; end  % Saga Adventure 5
      % if filenumber == 111; phi0_Sign =  148.7*pi/180; end  % Sea Melody 4
      % if filenumber == 112; phi0_Sign =  -59.8*pi/180; end  % Seaways Redwood 1
      % if filenumber == 113; phi0_Sign = -168.9*pi/180; end  % Seaways Redwood 2
      % if filenumber == 114; phi0_Sign =  161.6*pi/180; end  % Seaways Redwood 4
      % if filenumber == 115; phi0_Sign =  -27.4*pi/180; end  % Shou Chen Shan 1
    
      % % Using Aux measured course and inferred aspect angle - signed values
      % if filenumber ==  96; phi0_Sign = -171.2*pi/180; end  % Barnum 6
      % if filenumber ==  97; phi0_Sign =   43.7*pi/180; end  % Budapest Bridge 2
      % if filenumber ==  98; phi0_Sign =   13.7*pi/180; end  % Colombo Express 2
      % if filenumber ==  99; phi0_Sign =  -21.4*pi/180; end  % Cosco Jasmine 1
      % if filenumber == 100; phi0_Sign =  -39.3*pi/180; end  % Cosco Jasmine 2
      % if filenumber == 101; phi0_Sign =   34.8*pi/180; end  % Elandra Spruce 1
      % if filenumber == 102; phi0_Sign =   32.6*pi/180; end  % Elbspirit 1
      % if filenumber == 103; phi0_Sign =  -18.9*pi/180; end  % Maersk Bahamas 1
      % if filenumber == 104; phi0_Sign =  -42.1*pi/180; end  % Maersk Columbus 2
      % if filenumber == 105; phi0_Sign =  148.1*pi/180; end  % Medi Atlantico 5
      % if filenumber == 106; phi0_Sign =  114.7*pi/180; end  % MSC Heidi 3
      % if filenumber == 107; phi0_Sign =  155.6*pi/180; end  % MSC Krystal 2
      % if filenumber == 108; phi0_Sign =   26.1*pi/180; end  % Overseas Chinook 2
      % if filenumber == 109; phi0_Sign =  -22.6*pi/180; end  % Overseas Chinook 3
      % if filenumber == 110; phi0_Sign = -142.7*pi/180; end  % Saga Adventure 5
      % if filenumber == 111; phi0_Sign =  148.0*pi/180; end  % Sea Melody 4
      % if filenumber == 112; phi0_Sign =  -36.2*pi/180; end  % Seaways Redwood 1
      % if filenumber == 113; phi0_Sign =  145.3*pi/180; end  % Seaways Redwood 2
      % if filenumber == 114; phi0_Sign =  162.4*pi/180; end  % Seaways Redwood 4
      % if filenumber == 115; phi0_Sign =   -6.6*pi/180; end  % Shou Chen Shan 1
    
      % Using IAT measured course and inferred aspect angle - signed values
      if filenumber ==  96; phi0_Sign = -171.4*pi/180; end  % Barnum 6
      if filenumber ==  97; phi0_Sign =   42.4*pi/180; end  % Budapest Bridge 2
      if filenumber ==  98; phi0_Sign =   -1.1*pi/180; end  % Colombo Express 2
      if filenumber ==  99; phi0_Sign =   -0.6*pi/180; end  % Cosco Jasmine 1
      if filenumber == 100; phi0_Sign =  -40.9*pi/180; end  % Cosco Jasmine 2
      if filenumber == 101; phi0_Sign =   47.7*pi/180; end  % Elandra Spruce 1
      if filenumber == 102; phi0_Sign =   61.9*pi/180; end  % Elbspirit 1
      if filenumber == 103; phi0_Sign =  -19.8*pi/180; end  % Maersk Bahamas 1
      if filenumber == 104; phi0_Sign =  -43.8*pi/180; end  % Maersk Columbus 2
      if filenumber == 105; phi0_Sign =  147.1*pi/180; end  % Medi Atlantico 5
      if filenumber == 106; phi0_Sign =  150.0*pi/180; end  % MSC Heidi 3
      if filenumber == 107; phi0_Sign =  155.0*pi/180; end  % MSC Krystal 2
      if filenumber == 108; phi0_Sign =   24.4*pi/180; end  % Overseas Chinook 2
      if filenumber == 109; phi0_Sign =  -23.0*pi/180; end  % Overseas Chinook 3
      if filenumber == 110; phi0_Sign =  135.8*pi/180; end  % Saga Adventure 5
      if filenumber == 111; phi0_Sign =  145.6*pi/180; end  % Sea Melody 4
      if filenumber == 112; phi0_Sign =  -31.4*pi/180; end  % Seaways Redwood 1
      if filenumber == 113; phi0_Sign = -157.4*pi/180; end  % Seaways Redwood 2
      if filenumber == 114; phi0_Sign =  161.4*pi/180; end  % Seaways Redwood 4
      if filenumber == 115; phi0_Sign =  -26.5*pi/180; end  % Shou Chen Shan 1
    
      theta0_User  = pi*0/180;
      
      if filenumber ==  96; theta0_User = 3.3*pi/180; end   % Barnum 6
      if filenumber ==  99; theta0_User = 1.9*pi/180; end   % Cosco Jasmine 1
      if filenumber == 100; theta0_User = 2.0*pi/180; end   % Cosco Jasmine 2
      if filenumber == 101; theta0_User = 1.5*pi/180; end   % Elandra Spruce 1
      if filenumber == 102; theta0_User = 9.5*pi/180; end   % Elbspirit 1
      if filenumber == 103; theta0_User = 2.3*pi/180; end   % Maersk Bahamas 1
      if filenumber == 104; theta0_User = 1.9*pi/180; end   % Maersk Columbus 2
      if filenumber == 108; theta0_User = 5.0*pi/180; end   % Overseas Chinook 2
      if filenumber == 109; theta0_User = 1.8*pi/180; end   % Overseas Chinook 3
      if filenumber == 111; theta0_User = 2.8*pi/180; end   % Sea Melody 4
      if filenumber == 112; theta0_User = 2.2*pi/180; end   % Seaways Redwood 1
      if filenumber == 115; theta0_User = 9.1*pi/180; end   % Shou Chen Shan 1
      
      % Using AIS measured course and inferred aspect angle - signed values
      if filenumber == 116; phi0_Sign = -173.3*pi/180; end  % Barnum 6
      if filenumber == 117; phi0_Sign =  -19.1*pi/180; end  % Cosco Jasmine 1
      if filenumber == 118; phi0_Sign =  -41.0*pi/180; end  % Cosco Jasmine 2
      if filenumber == 119; phi0_Sign =   41.7*pi/180; end  % Elandra Spruce 1
      if filenumber == 120; phi0_Sign =  -20.8*pi/180; end  % Maersk Bahamas 1
      if filenumber == 121; phi0_Sign =  -43.7*pi/180; end  % Maersk Columbus 2
      if filenumber == 122; phi0_Sign =  147.0*pi/180; end  % Medi Atlantico 5
      if filenumber == 123; phi0_Sign =  139.7*pi/180; end  % MSC Heidi 3
      if filenumber == 124; phi0_Sign =  155.2*pi/180; end  % MSC Krystal 2
      if filenumber == 125; phi0_Sign =  -28.2*pi/180; end  % Overseas Chinook 3
      if filenumber == 126; phi0_Sign =  140.3*pi/180; end  % Saga Adventure 5
      if filenumber == 127; phi0_Sign =  -59.8*pi/180; end  % Seaways Redwood 1
      if filenumber == 128; phi0_Sign = -168.9*pi/180; end  % Seaways Redwood 2
      if filenumber == 129; phi0_Sign =  161.7*pi/180; end  % Seaways Redwood 4
      if filenumber == 130; phi0_Sign =  -27.9*pi/180; end  % Shou Chen Shan 1
    
      if filenumber == 116; theta0_User = 3.3*pi/180; end   % Barnum 6
      if filenumber == 117; theta0_User = 1.9*pi/180; end   % Cosco Jasmine 1
      if filenumber == 118; theta0_User = 2.0*pi/180; end   % Cosco Jasmine 2
      if filenumber == 119; theta0_User = 1.5*pi/180; end   % Elandra Spruce 1
      if filenumber == 120; theta0_User = 2.3*pi/180; end   % Maersk Bahamas 1
      if filenumber == 121; theta0_User = 1.9*pi/180; end   % Maersk Columbus 2
      if filenumber == 125; theta0_User = 1.8*pi/180; end   % Overseas Chinook 3
      if filenumber == 127; theta0_User = 2.2*pi/180; end   % Seaways Redwood 1
      if filenumber == 130; theta0_User = 9.1*pi/180; end   % Shou Chen Shan 1
            
      % Using Aux measured course and inferred aspect angle - signed values
      if filenumber == 131; phi0_Sign = -173.3*pi/180; end  % Barnum 6
      if filenumber == 132; phi0_Sign =  -22.6*pi/180; end  % Cosco Jasmine 1
      if filenumber == 133; phi0_Sign =  -40.9*pi/180; end  % Cosco Jasmine 2
      if filenumber == 134; phi0_Sign =   33.7*pi/180; end  % Elandra Spruce 1
      if filenumber == 135; phi0_Sign =  -20.8*pi/180; end  % Maersk Bahamas 1
      if filenumber == 136; phi0_Sign =  -43.8*pi/180; end  % Maersk Columbus 2
      if filenumber == 137; phi0_Sign =  147.1*pi/180; end  % Medi Atlantico 5
      if filenumber == 138; phi0_Sign =  114.1*pi/180; end  % MSC Heidi 3
      if filenumber == 139; phi0_Sign =  155.0*pi/180; end  % MSC Krystal 2
      if filenumber == 140; phi0_Sign =  -24.0*pi/180; end  % Overseas Chinook 3
      if filenumber == 141; phi0_Sign = -143.3*pi/180; end  % Saga Adventure 5
      if filenumber == 142; phi0_Sign =  -37.4*pi/180; end  % Seaways Redwood 1
      if filenumber == 143; phi0_Sign =  143.7*pi/180; end  % Seaways Redwood 2
      if filenumber == 144; phi0_Sign =  161.4*pi/180; end  % Seaways Redwood 4
      if filenumber == 145; phi0_Sign =  -12.5*pi/180; end  % Shou Chen Shan 1
    
      if filenumber == 131; theta0_User = 3.3*pi/180; end   % Barnum 6
      if filenumber == 132; theta0_User = 1.9*pi/180; end   % Cosco Jasmine 1
      if filenumber == 133; theta0_User = 2.0*pi/180; end   % Cosco Jasmine 2
      if filenumber == 134; theta0_User = 1.5*pi/180; end   % Elandra Spruce 1
      if filenumber == 135; theta0_User = 2.3*pi/180; end   % Maersk Bahamas 1
      if filenumber == 136; theta0_User = 1.9*pi/180; end   % Maersk Columbus 2
      if filenumber == 140; theta0_User = 1.8*pi/180; end   % Overseas Chinook 3
      if filenumber == 142; theta0_User = 2.2*pi/180; end   % Seaways Redwood 1
      if filenumber == 145; theta0_User = 9.1*pi/180; end   % Shou Chen Shan 1
          
      % Using IAT measured course and inferred aspect angle - signed values
      if filenumber == 146; phi0_Sign = -173.3*pi/180; end  % Barnum 6
      if filenumber == 147; phi0_Sign =  -10.2*pi/180; end  % Cosco Jasmine 1
      if filenumber == 148; phi0_Sign =  -41.9*pi/180; end  % Cosco Jasmine 2
      if filenumber == 149; phi0_Sign =   44.4*pi/180; end  % Elandra Spruce 1
      if filenumber == 150; phi0_Sign =  -20.8*pi/180; end  % Maersk Bahamas 1
      if filenumber == 151; phi0_Sign =  -43.8*pi/180; end  % Maersk Columbus 2
      if filenumber == 152; phi0_Sign =  146.1*pi/180; end  % Medi Atlantico 5
      if filenumber == 153; phi0_Sign =  142.8*pi/180; end  % MSC Heidi 3
      if filenumber == 154; phi0_Sign =  154.1*pi/180; end  % MSC Krystal 2
      if filenumber == 155; phi0_Sign =  -25.9*pi/180; end  % Overseas Chinook 3
      if filenumber == 156; phi0_Sign =  135.4*pi/180; end  % Saga Adventure 5
      if filenumber == 157; phi0_Sign =  -34.2*pi/180; end  % Seaways Redwood 1
      if filenumber == 158; phi0_Sign = -175.7*pi/180; end  % Seaways Redwood 2
      if filenumber == 159; phi0_Sign =  159.6*pi/180; end  % Seaways Redwood 4
      if filenumber == 160; phi0_Sign =  -21.8*pi/180; end  % Shou Chen Shan 1
    
      if filenumber == 146; theta0_User = 3.3*pi/180; end   % Barnum 6
      if filenumber == 147; theta0_User = 1.9*pi/180; end   % Cosco Jasmine 1
      if filenumber == 148; theta0_User = 2.0*pi/180; end   % Cosco Jasmine 2
      if filenumber == 149; theta0_User = 1.5*pi/180; end   % Elandra Spruce 1
      if filenumber == 150; theta0_User = 2.3*pi/180; end   % Maersk Bahamas 1
      if filenumber == 151; theta0_User = 1.9*pi/180; end   % Maersk Columbus 2
      if filenumber == 155; theta0_User = 1.8*pi/180; end   % Overseas Chinook 3
      if filenumber == 157; theta0_User = 2.2*pi/180; end   % Seaways Redwood 1
      if filenumber == 160; theta0_User = 9.1*pi/180; end   % Shou Chen Shan 1
            
   end
      
   if filenumber >= 161 && filenumber <= 168
      
      % October 2019 Very Best
      
      % Use values derived from IAT data - signed values
      % if filenumber == 161; phi0_Sign =   41.5*pi/180; end  % Meishan Bridge 1
      % if filenumber == 162; phi0_Sign =  175.2*pi/180; end  % Solviken 1
      % if filenumber == 163; phi0_Sign =  157.6*pi/180; end  % MOL Partner 2
      % if filenumber == 164; phi0_Sign =   27.0*pi/180; end  % OOCL Berlin 1
      % if filenumber == 165; phi0_Sign = -147.5*pi/180; end  % River Pearl 1
      % if filenumber == 166; phi0_Sign =   51.3*pi/180; end  % Maersk Izmir 1
      % if filenumber == 167; phi0_Sign =   34.3*pi/180; end  % Maersk Izmir 2
      % if filenumber == 168; phi0_Sign =  144.4*pi/180; end  % Silver Whisper 1
      
      % % Use values derived from AIS data - signed values
      % if filenumber == 161; phi0_Sign =   34.4*pi/180; end  % Meishan Bridge 1
      % if filenumber == 162; phi0_Sign =  169.8*pi/180; end  % Solviken 1
      % if filenumber == 163; phi0_Sign =  166.5*pi/180; end  % MOL Partner 2
      % if filenumber == 164; phi0_Sign =   30.5*pi/180; end  % OOCL Berlin 1
      % if filenumber == 165; phi0_Sign = -144.2*pi/180; end  % River Pearl 1
      % if filenumber == 166; phi0_Sign =   51.7*pi/180; end  % Maersk Izmir 1
      % if filenumber == 167; phi0_Sign =   44.6*pi/180; end  % Maersk Izmir 2
      % if filenumber == 168; phi0_Sign =  144.8*pi/180; end  % Silver Whisper 1
      
      % Use values derived from Aux data - signed values
      if filenumber == 161; phi0_Sign =   47.2*pi/180; end  % Meishan Bridge 1
      if filenumber == 162; phi0_Sign =  173.8*pi/180; end  % Solviken 1
      if filenumber == 163; phi0_Sign =  166.4*pi/180; end  % MOL Partner 2
      if filenumber == 164; phi0_Sign =   43.3*pi/180; end  % OOCL Berlin 1
      if filenumber == 165; phi0_Sign = -139.7*pi/180; end  % River Pearl 1
      if filenumber == 166; phi0_Sign =   51.3*pi/180; end  % Maersk Izmir 1
      if filenumber == 167; phi0_Sign =   42.8*pi/180; end  % Maersk Izmir 2
      if filenumber == 168; phi0_Sign =  145.2*pi/180; end  % Silver Whisper 1
      
      theta0_User  = pi*0/180;
      
      if filenumber == 163; theta0_User = 2.9*pi/180; end   % MOL Partner 2
      if filenumber == 164; theta0_User = 2.7*pi/180; end   % OOCL Berlin 1
      if filenumber == 165; theta0_User = 5.9*pi/180; end   % River Pearl 1
      
   end
   
   if filenumber >= 169 && filenumber <= 190
      
      % June 2020 NotAISAided
      
      % % Use values derived from IAT data with Aux Lat/Lon - signed values
      % if filenumber == 169; phi0_Sign =   46.5*pi/180; end  % Elandra Spruce 1
      % if filenumber == 170; phi0_Sign =  -10.7*pi/180; end  % Transsib Bridge 2
      % if filenumber == 171; phi0_Sign =  -10.2*pi/180; end  % Atlantic Sail 1
      % if filenumber == 172; phi0_Sign =   54.5*pi/180; end  % Maersk Denver 1
      % if filenumber == 173; phi0_Sign =  139.0*pi/180; end  % Maersk Shams 2
      % if filenumber == 174; phi0_Sign =    5.7*pi/180; end  % Colombo Express 2
      % if filenumber == 175; phi0_Sign =  150.1*pi/180; end  % Stolt Creativity 2
      % if filenumber == 176; phi0_Sign =  140.4*pi/180; end  % MSC Krystal 4
      % if filenumber == 177; phi0_Sign =  -24.2*pi/180; end  % Shou Chen Shan 1
      % if filenumber == 178; phi0_Sign =   24.0*pi/180; end  % Independent Horizon 2
      % if filenumber == 179; phi0_Sign =  -15.1*pi/180; end  % Overseas Chinook 3
      % if filenumber == 180; phi0_Sign =  149.1*pi/180; end  % Sea Melody 4
      % if filenumber == 181; phi0_Sign =  -37.6*pi/180; end  % Seaways Redwood 1
      % if filenumber == 182; phi0_Sign = -167.6*pi/180; end  % Seaways Redwood 2
      % if filenumber == 183; phi0_Sign =   -5.3*pi/180; end  % Cosco Jasmine 1
      % if filenumber == 184; phi0_Sign =  143.2*pi/180; end  % MSC Heidi 3
      % if filenumber == 185; phi0_Sign =  159.7*pi/180; end  % Saga Adventure 3
      % if filenumber == 186; phi0_Sign =  146.3*pi/180; end  % Medi Atlantico 6
      % if filenumber == 187; phi0_Sign =  149.1*pi/180; end  % Angeles 4
      % if filenumber == 188; phi0_Sign =  158.2*pi/180; end  % Saga Adventure 4
      % if filenumber == 189; phi0_Sign =  134.1*pi/180; end  % Saga Adventure 5
      % if filenumber == 190; phi0_Sign =   48.7*pi/180; end  % Georg Maersk 1
      
      % Use values derived from IAT data with AIS Lat/Lon - signed values
      if filenumber == 169; phi0_Sign =   43.9*pi/180; end  % Elandra Spruce 1
      if filenumber == 170; phi0_Sign =   3.72*pi/180; end  % Transsib Bridge 2
      if filenumber == 171; phi0_Sign =  -7.41*pi/180; end  % Atlantic Sail 1
      if filenumber == 172; phi0_Sign =   40.0*pi/180; end  % Maersk Denver 1
      if filenumber == 173; phi0_Sign =  139.2*pi/180; end  % Maersk Shams 2
      if filenumber == 174; phi0_Sign =    1.1*pi/180; end  % Colombo Express 2
      if filenumber == 175; phi0_Sign =  154.4*pi/180; end  % Stolt Creativity 2
      if filenumber == 176; phi0_Sign =  142.7*pi/180; end  % MSC Krystal 4
      if filenumber == 177; phi0_Sign =  -30.4*pi/180; end  % Shou Chen Shan 1
      if filenumber == 178; phi0_Sign =   27.1*pi/180; end  % Independent Horizon 2
      if filenumber == 179; phi0_Sign =  -22.5*pi/180; end  % Overseas Chinook 3
      if filenumber == 180; phi0_Sign =  148.8*pi/180; end  % Sea Melody 4
      if filenumber == 181; phi0_Sign =  -60.3*pi/180; end  % Seaways Redwood 1
      if filenumber == 182; phi0_Sign = -168.6*pi/180; end  % Seaways Redwood 2
      if filenumber == 183; phi0_Sign =  -16.0*pi/180; end  % Cosco Jasmine 1
      if filenumber == 184; phi0_Sign =  132.6*pi/180; end  % MSC Heidi 3
      if filenumber == 185; phi0_Sign =  159.5*pi/180; end  % Saga Adventure 3
      if filenumber == 186; phi0_Sign =  134.7*pi/180; end  % Medi Atlantico 6
      if filenumber == 187; phi0_Sign =  141.9*pi/180; end  % Angeles 4
      if filenumber == 188; phi0_Sign =  162.5*pi/180; end  % Saga Adventure 4
      if filenumber == 189; phi0_Sign =  133.9*pi/180; end  % Saga Adventure 5
      if filenumber == 190; phi0_Sign =   46.9*pi/180; end  % Georg Maersk 1
      
      % % Use values derived from AIS data - signed values
      % if filenumber == 169; phi0_Sign =   41.7*pi/180; end  % Elandra Spruce 1
      % if filenumber == 170; phi0_Sign =   -4.2*pi/180; end  % Transsib Bridge 2
      % if filenumber == 171; phi0_Sign =   -3.5*pi/180; end  % Atlantic Sail 1
      % if filenumber == 172; phi0_Sign =   43.7*pi/180; end  % Maersk Denver 1
      % if filenumber == 173; phi0_Sign =  144.2*pi/180; end  % Maersk Shams 2
      % if filenumber == 174; phi0_Sign =    0.6*pi/180; end  % Colombo Express 2
      % if filenumber == 175; phi0_Sign =  149.1*pi/180; end  % Stolt Creativity 2
      % if filenumber == 176; phi0_Sign =  136.3*pi/180; end  % MSC Krystal 4
      % if filenumber == 177; phi0_Sign =  -27.9*pi/180; end  % Shou Chen Shan 1
      % if filenumber == 178; phi0_Sign =   27.8*pi/180; end  % Independent Horizon 2
      % if filenumber == 179; phi0_Sign =  -28.2*pi/180; end  % Overseas Chinook 3
      % if filenumber == 180; phi0_Sign =  148.7*pi/180; end  % Sea Melody 4
      % if filenumber == 181; phi0_Sign =  -59.8*pi/180; end  % Seaways Redwood 1
      % if filenumber == 182; phi0_Sign = -168.9*pi/180; end  % Seaways Redwood 2
      % if filenumber == 183; phi0_Sign =  -19.1*pi/180; end  % Cosco Jasmine 1
      % if filenumber == 184; phi0_Sign =  139.7*pi/180; end  % MSC Heidi 3
      % if filenumber == 185; phi0_Sign =  160.9*pi/180; end  % Saga Adventure 3
      % if filenumber == 186; phi0_Sign =  135.7*pi/180; end  % Medi Atlantico 6
      % if filenumber == 187; phi0_Sign =  147.7*pi/180; end  % Angeles 4
      % if filenumber == 188; phi0_Sign =  153.0*pi/180; end  % Saga Adventure 4
      % if filenumber == 189; phi0_Sign =  140.3*pi/180; end  % Saga Adventure 5
      % if filenumber == 190; phi0_Sign =   41.9*pi/180; end  % Georg Maersk 1
      
      % % Use values derived from Aux data - signed values
      % if filenumber == 169; phi0_Sign =   33.7*pi/180; end  % Elandra Spruce 1
      % if filenumber == 170; phi0_Sign =  -20.2*pi/180; end  % Transsib Bridge 2
      % if filenumber == 171; phi0_Sign =  -23.0*pi/180; end  % Atlantic Sail 1
      % if filenumber == 172; phi0_Sign =   46.1*pi/180; end  % Maersk Denver 1
      % if filenumber == 173; phi0_Sign =  148.3*pi/180; end  % Maersk Shams 2
      % if filenumber == 174; phi0_Sign =   12.9*pi/180; end  % Colombo Express 2
      % if filenumber == 175; phi0_Sign =  138.2*pi/180; end  % Stolt Creativity 2
      % if filenumber == 176; phi0_Sign =  121.1*pi/180; end  % MSC Krystal 4
      % if filenumber == 177; phi0_Sign =  -12.5*pi/180; end  % Shou Chen Shan 1
      % if filenumber == 178; phi0_Sign =  -16.7*pi/180; end  % Independent Horizon 2
      % if filenumber == 179; phi0_Sign =  -24.0*pi/180; end  % Overseas Chinook 3
      % if filenumber == 180; phi0_Sign =  145.6*pi/180; end  % Sea Melody 4
      % if filenumber == 181; phi0_Sign =  -37.4*pi/180; end  % Seaways Redwood 1
      % if filenumber == 182; phi0_Sign =  143.7*pi/180; end  % Seaways Redwood 2
      % if filenumber == 183; phi0_Sign =  -22.6*pi/180; end  % Cosco Jasmine 1
      % if filenumber == 184; phi0_Sign =  114.1*pi/180; end  % MSC Heidi 3
      % if filenumber == 185; phi0_Sign =  161.1*pi/180; end  % Saga Adventure 3
      % if filenumber == 186; phi0_Sign =  109.1*pi/180; end  % Medi Atlantico 6
      % if filenumber == 187; phi0_Sign =  115.9*pi/180; end  % Angeles 4
      % if filenumber == 188; phi0_Sign =  122.5*pi/180; end  % Saga Adventure 4
      % if filenumber == 189; phi0_Sign = -143.3*pi/180; end  % Saga Adventure 5
      % if filenumber == 190; phi0_Sign =   52.9*pi/180; end  % Georg Maersk 1
      
      theta0_User  = pi*0/180;
      
   end
   
   if filenumber >= 190 && filenumber <= 206
      
      % SCATR Tybee cases for ISAR AutoTrack - 244-second Versions with IAT
      % Aspects
      if filenumber == 199; phi0_Sign =  -71.1*pi/180; end  % sc15a07
      if filenumber == 200; phi0_Sign =  -16.7*pi/180; end  % sc15a08
      if filenumber == 201; phi0_Sign =   34.5*pi/180; end  % sc15a09
      if filenumber == 202; phi0_Sign =   65.4*pi/180; end  % sc15a10
      if filenumber == 203; phi0_Sign =   98.3*pi/180; end  % sc15a11
      if filenumber == 204; phi0_Sign =  123.4*pi/180; end  % sc15a12
      if filenumber == 205; phi0_Sign =  165.9*pi/180; end  % sc15a13
      if filenumber == 206; phi0_Sign = -148.0*pi/180; end  % sc15a14

      % % SCATR Tybee cases for ISAR AutoTrack - 244-second Versions with GPS
      % % Aspects
      % if filenumber == 199; phi0_Sign =  -72.1*pi/180; end  % sc15a07
      % if filenumber == 200; phi0_Sign =  -14.2*pi/180; end  % sc15a08
      % if filenumber == 201; phi0_Sign =   34.0*pi/180; end  % sc15a09
      % if filenumber == 202; phi0_Sign =   67.9*pi/180; end  % sc15a10
      % if filenumber == 203; phi0_Sign =   99.5*pi/180; end  % sc15a11
      % if filenumber == 204; phi0_Sign =  131.2*pi/180; end  % sc15a12
      % if filenumber == 205; phi0_Sign =  168.8*pi/180; end  % sc15a13
      % if filenumber == 206; phi0_Sign = -143.7*pi/180; end  % sc15a14

      % SCATR Tybee cases for ISAR AutoTrack - 60-second Versions (actually
      % 244 second version repeated here - we would need to identify which
      % 60 seconds to determine the correct mean azimuth angles to use)
      if filenumber == 191; phi0_Sign =  -72.1*pi/180; end
      if filenumber == 192; phi0_Sign =  -14.2*pi/180; end
      if filenumber == 193; phi0_Sign =   34.0*pi/180; end
      if filenumber == 194; phi0_Sign =   67.9*pi/180; end
      if filenumber == 195; phi0_Sign =   99.5*pi/180; end
      if filenumber == 196; phi0_Sign =  131.2*pi/180; end
      if filenumber == 197; phi0_Sign =  168.8*pi/180; end
      if filenumber == 198; phi0_Sign = -143.7*pi/180; end

      % if phi0_Sign < 0
      %    phi0_Sign = phi0_Sign+pi/2;
      % else
      %    phi0_Sign = phi0_Sign-pi/2;
      % end
      
      theta0_User  = pi*0.4/180;
      
   end
   
   %----------------------------------------------------------------------------
   
   % Reconcile the designation of signed versus unsigned aspect angles
   
   % If the value of phi0_Sign has been set then use it to derive the appropriate
   % unsigned value of phi0_User for the 3-D algorithm. The signed values can be
   % from -pi to +pi but the unsigned values are from 0 to pi/2.
      
   if ~isempty(phi0_Sign)
      
      % If the system range of values is [0 to 360] then the 'negative aspect
      % angles are > 180. Change back to negative by shifting by a cycle.
      if phi0_Sign > pi; phi0_Sign = phi0_Sign-2*pi; end
   
      phi0_User = abs(phi0_Sign);
      phi0_User = min(phi0_User,abs(pi-phi0_Sign));
      phi0_User = min(phi0_User,abs(pi+phi0_Sign));

      fprintf(fidall,'\n phi0_Sign, phi0_User: %10.3f %10.3f',phi0_Sign*180/pi,phi0_User*180/pi);
      
   else
      
      phi0_Sign = phi0_User;
      
   end
      
   %----------------------------------------------------------------------------
   
   yaw_period      = [];
      
   amp             = -1;

   amp_y           = -1;
      
   mean_phidot     = -1;
   
   if filenumber <= size(ifiles,1)
      
      ifile           = dotlim(ifiles(filenumber,:));

      workd           = [dotlim(workdirin(filenumber,:)) filesep];

      infile          = [workd ifile];

      workdout        = [dotlim(workdirout(filenumber,:)) filesep];

      outfile         = [workdout ifile];
   
   end
      
   phip            = [];
   phidotp         = [];
   phidotdotp      = [];
      
   thetap          = [];
   omegap          = [];
   omegadotp       = [];
   
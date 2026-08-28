%
% Compute the encounter frequencies for two cases of the USCG Tybee
% observed with the SCATR radar
%
% We have estimates of these values from the 3-D ISAR code (NewGetacc) and
% this calculation just tries to fit this information to an oceanographic
% model with a constant period swell at an angle to the ship's course for
% two cases where the Tybee was on reciprocal courses
%
% Case 09 has a radial velocity of 3.6 m/s (away from the radar)
% Case 14 has a radial velocity of -5.0 m/s (towards the radar)
%
%-----------------------------------------------------------------------------------------------
%-----------------------------------------------------------------------------------------------

% Oceanographic deep water wave theory [1.56 = g/(2*pi) with g = 9.8 m/s^2]

T            = 3.75;                               % Guess of wave period (seconds)
    
L            = 1.56*T^2;                           % Implied wavelength (m)

V_wave       = L/T;                                % Implied phase speed (m/s)

%-----------------------------------------------------------------------------------------------
%-----------------------------------------------------------------------------------------------

% Aspect angle and radial velocities are from SCATR spreadsheets

Asp_Tybee09  = 36;                                 % Aspect of ship w.r.t. the radar (degrees)

Asp_Tybee14  = -146;                               % Aspect of ship w.r.t. the radar (degrees)

Vr_Tybee09   = 3.6;                                % Radial velocity for Tybee09

Vr_Tybee14   = 5.0;                                % Radial velocity for Tybee14

%-----------------------------------------------------------------------------------------------
%-----------------------------------------------------------------------------------------------

% Derived parameters - convert from radial velocity measured at the radar
% to absolute velocity

Vabs_Tybee09 = Vr_Tybee09/abs(cosd(Asp_Tybee09));  % Absolute velocity for Tybee09

Vabs_Tybee14 = Vr_Tybee14/abs(cosd(Asp_Tybee14));  % Absolute velocity for Tybee14

%-----------------------------------------------------------------------------------------------
%-----------------------------------------------------------------------------------------------

% Set up arrays for search over aspect w.r.t. the swell
Angle_Wave   = zeros(1,361);
vrelw09      = zeros(1,361);
vrelw14      = zeros(1,361);
encfreq_09   = zeros(1,361);
encfreq_14   = zeros(1,361);
encperiod_09 = zeros(1,361);
encperiod_14 = zeros(1,361);

for k = 1:361

   Angle_Wave(k) = (k-1)*1;                    % Swell direction
   
   %
   %   The encounter frequency consists of two terms:
   %
   %   1. 1/T is the rate of encounter of crests for a stationary object
   %
   %   2. vrel/L is the rate that the ship crosses the wave crests due to its own motion
   %
   
   vrelw09(k)      = Vabs_Tybee09*cosd(Angle_Wave(k)-Asp_Tybee09);
   encfreq_09(k)   = (1/T)-(vrelw09(k)/L);
   encperiod_09(k) = 1/abs(encfreq_09(k));
   
   vrelw14(k)      = Vabs_Tybee14*cosd(Angle_Wave(k)-Asp_Tybee14);
   encfreq_14(k)   = (1/T)-(vrelw14(k)/L);
   encperiod_14(k) = 1/abs(encfreq_14(k));

   % Just output the encounter period for each search value of swell direction
   fprintf(1,'Wave angle, Relative velocity, Encounter periods: %10.2f %10.2f %10.2f %10.2f %10.2f\n', ...
             Angle_Wave(k),vrelw09(k),vrelw14(k),encperiod_09(k),encperiod_14(k))

   % Should be 2.72 and 6.96 seconds according to NewGetacc

end

figure(1);clf
plot(Angle_Wave,vrelw09)
hold on
plot(Angle_Wave,vrelw14,'r')
xlabel('Wave Angle (deg)')
ylabel('Encounter Velocity (m/s)')
legend('location','north')
legend('Tybee 09','Tybee 14')
grid on
hold off

figure(2);clf
plot(Angle_Wave,encfreq_09)
hold on
plot(Angle_Wave,encfreq_14,'r')
xlabel('Wave Angle (deg)')
ylabel('Encounter Frequency (Hz)')
legend('location','north')
legend('Tybee 09','Tybee 14')
grid on
hold off

figure(3);clf
plot(Angle_Wave,encperiod_09)
hold on
plot(Angle_Wave,encperiod_14,'r')
xlabel('Wave Angle (deg)')
ylabel('Encounter Period (s)')
legend('location','north')
legend('Tybee 09','Tybee 14')
ylim([0 20])
grid on
hold off

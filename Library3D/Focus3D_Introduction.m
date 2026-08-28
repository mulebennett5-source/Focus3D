%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%                       January 2013 - September 2022
%
%  NewGetacc reads the .tgt file and other information from the RDRTec ISAR
%  Processor and uses the information to construct a model of the ship's motion.
%
%  The target file (.tgt) consists of text lines containing:
%
%     1    2     3     4     5     6 
%    snr accel dwdth  time range  freq
% 
%    snr    = Signal-to-Noise Ratio (dB)
%
%    accel  = Acceleration (Hz/second)
%
%    dwdth  = Doppler width (Hz)
%
%    time   = Time of observation (seconds)
%
%    range  = Range (meters)
%   
%    freq   = Doppler (Hz)
%
%  The model first estimates the azimuth rotation angle, and then estimates
%  the tilt and tilt rate versus time relative to the radar.
%
%  The program then uses this model to present the data in different forms
%  including a scaled image plane (range/cross-range) and 3-D map of the target
%  locations.
%
%  Variable Input Description: The function reads in the desired input values provided by 
%  the user and compares them to the NewGetacc default variables. If a variable specified
%  by the user conflicts with a default value, the default value will be overridden and
%  the variable will be updated with the user's request.
%
%  Input Options: 
%
%           plotcoefs                  do_xymovie
%           scatterMovie               dtFrame
%           maxData                    maxFrame
%           timeOffset                 maxtgt
%           inputdir                   outputdir
%           firstfile                  lastfile
%           MultipathFix               plotXYZ
%           wavePeriod0                phi0_User
%           phi0ErrorDeg               phiMin
%           theta0_User                thinship
%           bsq0                       hsq0
%           plotThresh                 outNumber
%           autoRegister               UsePGAtgts
%           Do3D
%
%  To set a variable, enter the variable and the corresponding
%  value you wish to set as inputs to the varin function. Entered 
%  variables do not need to be in any specific order, but the value
%  must follow the name of the variable being set and they must be
%  separated by a comma.
%
%  Example: This command sets the maxData variable to 1500,
%  firstfile to 1, and lastfile to 10.
%
%  NewGetacc('maxData', 1500, 'firstfile', 1, 'lastfile', 10)
%
%  Filenumber < 0:    Internal simulated test case with user-specified override of parameters
%
%  Filenumber = 0:    Internal simulated test case with program-specified parameters
%
%  Filenumber = 1:    Same as Filenumber 0 but with target information read from the ISAR Processor
%
%  Filenumber = 2:    Same as Filenumber 1 but with 36 degree incidence angle
%
%  Filenumber = 3-10: Simulated test cases with some parameters known
%
%  Filenumber > 10:   Data cases
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%---------------------------------------------------------------------------------------------------
%---------------------------------------------------------------------------------------------------

set(0,'DefaultAxesTitleFontWeight','bold')

set(0,'DefaultAxesFontWeight','bold')

set(0,'defaultLineLineWidth',2)

% Define figure type for saving figures
figType   = 'fig';

% Turn off warnings for nearly singular and singular matrices
warning('off','MATLAB:nearlySingularMatrix');
warning('off','MATLAB:singularMatrix');

%---------------------------------------------------------------------------------------------------
%---------------------------------------------------------------------------------------------------

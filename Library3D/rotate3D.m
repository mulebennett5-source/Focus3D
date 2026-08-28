function [RM,RMinv] = rotate3D(phi,theta)

%
% Elementary rotation matrix relating XYZ in two XYZ coordinate systems
RM      = zeros(3,3);

% phi and theta for the two cross-range coordinates: cos --> sin, sin --> -cos
%
% This generates three orthogonal coordinates:
% 1. Range
% 2. Cross-range in the elevation direction by adjusting theta
% 3. Cross-range in the azimuth direction by adjusting phi

RM(1,1) =  cos(theta)*cos(phi);
RM(1,2) = -cos(theta)*sin(phi);
RM(1,3) = -sin(theta);

RM(2,1) =  sin(theta)*cos(phi);
RM(2,2) = -sin(theta)*sin(phi);
RM(2,3) =  cos(theta);

RM(3,1) =  cos(theta)*sin(phi);
RM(3,2) =  cos(theta)*cos(phi);
RM(3,3) = -sin(theta);

% Form the inverse in case we want to edit the cross-range excursions
% and then re-form the array
RMinv   = RM^-1;

function saveOutput(outfilename,prof,fScore,time,time_s)

%
% Save the profile scores and frame types in an ascii file
%   inputs:
%       - outfilename : output file name
%       - prof        : 2d array holding the frame types for each frame
%                       3 x nframe
%       - fScore      : profile, plan, and 3d scores for each frame
%                       3 x nframe
%       - time        : time of the frames for each score and frame type
%       - time_s      : times for each frame image in RMD file
%
%   for prof and fScore, column 1 = profile
%                        column 2 = plan
%                        column 3 = 3D
%

prof     = prof';
fScore   = fScore';
time     = time';
time_s   = time_s';

% NEW: give all scores for all frames
nf_rmd   = numel(time_s);

% Interpolate scores to rmd frames
fScores  = interp1(time,fScore,time_s,'pchip','extrap');

A        = repmat(time,size(time_s,1),1);
B        = repmat(time_s,1,size(time,1));
timediff = abs(repmat(time,size(time_s,1),1) - repmat(time_s,1,size(time,1)));
[~,I]    = min(timediff);
[ix,iy]  = find(prof>0);

frames   = (1:nf_rmd)';
scores   = fScores;
types    = zeros(nf_rmd,1); types(I(ix)) = iy;
times    = time_s;
best     = [frames scores types times];

dlmwrite(outfilename,best);         % Text-file for MCA input

save([outfilename '.mat'],'best');  % Normal Matlab file

end

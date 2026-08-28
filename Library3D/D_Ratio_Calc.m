function [D_ratio,bh_adjust] = D_Ratio_Calc(D_out,D_data,corMax)

% Correction for the D-ratio bases on the observed ratio (D_data) and
% the value estimated from the current angles (D_out)

minLim    = median(D_out)/corMax;
maxLim    = corMax*median(D_out);
D_outLim  = max(D_out,minLim);
D_outLim  = min(D_outLim,maxLim);
D_outLim  = max(0,D_outLim);
D_data    = max(0,D_data);

ratio     = sqrt(c1smooth(D_data,2)./c1smooth(D_outLim,2));

if median(ratio) == 0
   
   D_ratio(:) = 1;
   bh_adjust  = 1;
   
else
   
   ratio      = min(ratio,1.5*median(ratio));

   % Time-dependent corrector for the angle derivatives
   D_ratio    = c1smooth_taper(ratio,4,6,1);

   % Corrector for bsq and hsq
   bh_adjust  = median(D_ratio)^2;

end

   
   % Evaulate the fundamental statistics using the angles and bsq/hsq

   tanpt              = tan(phi).*phidot+tan(theta).*omega;
   
   denom              = 1+bsqU*tan(phi).^2+hsqU*(tan(theta)./cos(phi)).^2;

   %----------------------------------------------------------------------------
   
   % Data versions of the covariance functions with time-varying angles
    
   CovRF_data         = denom.*CovRF_raw;
   
   CovFF_data         = denom.*CovFF_raw;
   
   CovRA_data         = denom.*CovRA_raw;
   
   CovFA_data         = denom.*CovFA_raw;
   
   CovAA_data         = denom.*CovAA_raw;
   
   D_data             = CovFF_data-CovRF_data.^2;
   
   %----------------------------------------------------------------------------
   
   % Output versions of CovRF and CovFF
    
   bterm1             = bsqU*(tan(phi).*phidot-tan(theta).*omega.*tan(phi).^2);

   hterm1             = hsqU*tan(theta).*omega./cos(phi).^2;

   CovRF_bh0          = -tanpt;
   
   CovRF_out          = -tanpt+bterm1+hterm1;
   
   bterm2             = bsqU*(phidot-tan(theta).*tan(phi).*omega).^2;

   hterm2             = hsqU*(omega./cos(phi)).^2;

   CovFF_out          = tanpt.^2+bterm2+hterm2;
   
   %----------------------------------------------------------------------------
   
   % Output versions of CovRA and CovFA
    
   % CovRA_out with all terms

   rotsq              = -phidot.^2-omega.^2;
   tantan             = 2*tan(theta).*tan(phi).*omega.*phidot;
   tandot             = -tan(theta).*omegadot-tan(phi).*phidotdot;

   CovRA_bh0          = rotsq+tantan+tandot;
   
   ABy                = -(tan(phi).^2).*(omega.^2+phidot.^2)        ...
                        -2*tan(theta).*tan(phi).*omega.*phidot      ...
                        -tan(theta).*(tan(phi).^2).*omegadot        ...
                        +tan(phi).*phidotdot;

   ABz                = -(tan(theta).*omega./cos(phi)).^2           ...
                        +tan(theta).*omegadot./cos(phi).^2;
   
   CovRA_out          = CovRA_bh0+bsqU*ABy+hsqU*ABz;

   % CovFA_out with all terms

   Ax                 = -cos(theta).*cos(phi).*(omega.^2+phidot.^2) ...
                        +2*sin(theta).*sin(phi).*omega.*phidot      ...
                        -sin(theta).*cos(phi).*omegadot             ...
                        -cos(theta).*sin(phi).*phidotdot;

   Bx                 = -sin(theta).*cos(phi).*omega                ...
                        -cos(theta).*sin(phi).*phidot;

   Ay                 = cos(theta).*sin(phi).*(omega.*2+phidot.^2)+ ...
                        2*sin(theta).*cos(phi).*omega.*phidot     + ...
                        sin(theta).*sin(phi).*omegadot            - ...
                        cos(theta).*cos(phi).*phidotdot;

   By                 = sin(theta).*sin(phi).*omega               - ...
                        cos(theta).*cos(phi).*phidot;
   
   Az                 = sin(theta).*omega.^2-cos(theta).*omegadot;
   
   Bz                 = -cos(theta).*omega;
   
   %-----------------------------------------------------------------------
   
   CovFA_bh0          = (Ax.*Bx)./(cos(theta).*cos(phi)).^2;
                      
   % Check on analytical work - gets the same as CovFA_bh0
   CovFA_bh0_Check    = tanpt.*                                     ...
                        (omega.^2+phidot.^2                         ...
                         -2*tan(theta).*tan(phi).*omega.*phidot     ...
                         +tan(theta).*omegadot+tan(phi).*phidotdot);
                      
   CovFA_bh0_Check    = -tanpt.*(rotsq+tantan+tandot);
                      
   CovFA_bh0_Check    = -tanpt.*CovRA_bh0;
                      
   CovFA_bh0_Check    = CovRF_bh0.*CovRA_bh0;
                      
   %-----------------------------------------------------------------------

   CovFA_out          = CovFA_bh0+(bsqU*Ay.*By+hsqU*Az.*Bz)         ...
                                ./(cos(theta).*cos(phi)).^2;

   % Maybe use the original data version of CovFA in the regression formula for
   % ar, af because the 'out' version is noisier
   CovFA_use          = CovFA_data;
   
   % Final answer for ar, af using m/s and local definitions
   
   Determ_out         = CovFF_out-CovRF_out.^2;
   ar_out             = (CovFF_out.*CovRA_out-CovRF_out.*CovFA_use)./Determ_out;
   af_out             = (CovFA_use-CovRF_out.*CovRA_out)./Determ_out;

   RF_Cor_out         = (CovRF_out.^2)./CovFF_out;
   
   for k = 1:nFrame
      if RF_Cor_out(k) > 0.9
         ar_out(k) = CovRA_out(k);
         af_out(k) = CovFA_out(k);
      end
   end

   
   % ----------- Autoregistration diagnostic ------------------------------
     
   if autoRegister > 0
      
      close all
      
      if filenumber     == -10
         ardir = ['AR_Theta_minus10'  filesep];
      elseif filenumber == 16
         ardir = ['AR_LST_16'         filesep];
      elseif filenumber == 17
         ardir = ['AR_Sanko_17'       filesep];
      elseif filenumber == 2
         ardir = ['AR_Theta_plus2'    filesep];         
      elseif filenumber == -2
         ardir = ['AR_Theta_minus2'   filesep];         
      elseif filenumber == 0
         ardir = ['AR_Perfect_zero'   filesep];         
      elseif filenumber == 1
         ardir = ['AR_Perfect_plus1'  filesep];         
      elseif filenumber == -1
         ardir = ['AR_Perfect_minus1' filesep];         
      elseif filenumber == 3
         ardir = ['AR_Perfect_plus3'  filesep];         
      elseif filenumber == -3
         ardir = ['AR_Perfect_minus3' filesep];         
      elseif filenumber == 49
         ardir = ['AR_Telephonics_49' filesep];         
      elseif filenumber == 50
         ardir = ['AR_Telephonics_50' filesep];         
      elseif filenumber == 51
         ardir = ['AR_Telephonics_51' filesep];         
      else
         ardir = ['.' filesep];
      end
      
      % Log file for AutoRegistration
      fid_ar                      = fopen([ardir 'autoReg.txt'],'wt');
      
      % Run the range-Doppler tracker to generate the 'trackable' targets
      % This information is passed to autoReg2 as the first cut of target
      % selection and it is used in xyzErrTrackable for simulated cases
      % with known perfect answers.
      doRDT                       = autoRegister > 2;
      [triadkr]                   = rdTrack_AR(time,NA,condM,condLim,rsR, ...
                                               fsR,asR,dr,df,xyznoise,    ...
                                               lambda2,fid_ar,ardir,2*doRDT);

      Nmax                        = max(NA);
      
      rd                          = 180/pi;
      
      if autoRegister > 2

         xyzmovie(ifile,ardir,xyz,NA,'_xy_before',1,2,nr,dr,nFrame,condM,condLim,time);
         xyzmovie(ifile,ardir,xyz,NA,'_xz_before',1,3,nr,dr,nFrame,condM,condLim,time);

      end
      
      if autoRegister > 3  % Extra pre-calculation diagnostics
         
         autoRegTests;
         
      end
      
      %--------------------------------------------------------------------
      %
      % Stage 1 - Calculate the registration information before processing
      
      % Repeat of call done before the autoRegistration algorithm
      [xyz,condM,xyznoise,xyzerr] = computeXYZ(NA,nFrame,filenumber,lambda2,rsR,fsR,asR, ...
                                               xyztrueR,theta,omega,omegadot,phi,phidot, ...
                                               phidotdot,rrrsd);

      condLim                     = max(75,2.5*min(condM));

      %--------------------------------------------------------------------
      %
      % Diagnostic information on velocities for radar and drydock
      % coordinates - not used in the main algorithm
      
      if autoRegister > 1
      
         [xbar,ybar,zbar, ...
          xoff,yoff,zoff]            = computeXY2(xyz,time,condM,condLim,NA,1);

         [triadka,~,~,~,~]           = xyzVelocity(xyz,time,NA,condM,condLim,triadkr,dr,rsR,   ...
                                                   fsR,asR,wavePeriod_u,xyznoise,fid_ar,ardir, ...
                                                   lambda2,phi,theta,0,2);

         if filenumber < 1
            xyzErrA0 = xyzErrTrackable(xyz,xyztrueR,xyzerr,triadkr,triadka, ...
                                       nFrame,time,condM,condLim,condMP);
         end

         [uvw_all]                   = xyzVelocityAll(xyz,time,NA,triadka);

         fprintf(fid_ar,'\nRMS Velocities for All Targets:      %9.4f %9.4f %9.4f %9.4f\n', ...
                                   sqrt(mean(uvw_all(1,:).^2)),sqrt(mean(uvw_all(2,:).^2)), ...
                                   sqrt(mean(uvw_all(3,:).^2)),sqrt(mean(uvw_all(:).^2)));
                   
      end
      
      % Save for comparison with new values
      phi0   = phi;   phidot0 = phidot; phidotdot0 = phidotdot;
      theta0 = theta; omega0  = omega;  omegadot0  = omegadot;
      
      %--------------------------------------------------------------------
      %                        
      % First call to autoReg2 - with the doPlots flag set
      
      [phi_ar,phidot_ar,phidotdot_ar, ...
       theta_ar,omega_ar,omegadot_ar, ...
       du_ar,dudx_ar,dudxdot_ar,      ...
       ex,ey,ez,nx,ny,nz]         = autoReg2(xyz,time,NA,condM,condLim,wavePeriod_u, ...
                                             triadkr,rsR,xyznoise,dr,fid_ar,ardir,1);
                                          
      dudx0                       = dudx_ar;
                                          
      nlook                       = 2;
      
      if autoRegister > 1
         
         % Plots for omega and phidot before autoReg
         figure(4071);
         plot(time,phidot*rd,'b')
         hold on;
         plot(time,phidot_ar*rd,'m');
         plot(time,(phidot_ar+ey/nlook)*rd,':m')
         plot(time,(phidot_ar-ey/nlook)*rd,':m')
         legend('location','north')
         if ~isempty(phip)
            plot(time,phidotp*rd,'r')
            plot(time,(phidot-phidotp)*rd,'g')
            legend('Estimated','autoReg','ErrTop','ErrBot','Truth','Diff')
         else
            legend('Estimated','autoReg','ErrTop','ErrBot')
         end
         xlabel('Time (s)')
         ylabel('Phidot (deg/s)')
         title ('Phidot Before autoReg')
         axis tight; grid on; hold off
         saveas(gcf,[ardir 'PhidotBeforeAutoReg'],'fig')

         figure(4072);
         plot(time,omega*rd,'b')
         hold on;
         plot(time,omega_ar*rd,'m');
         plot(time,(omega_ar+ez/nlook)*rd,':m')
         plot(time,(omega_ar-ez/nlook)*rd,':m')
         legend('location','north')
         if ~isempty(phip)
            plot(time,omegap*rd,'r')
            plot(time,(omega-omegap)*rd,'g')
            legend('Estimated','autoReg','ErrTop','ErrBot','Truth','Diff')
         else
            legend('Estimated','autoReg','ErrTop','ErrBot')
         end
         title ('Omega Before autoReg')
         xlabel('Time (s)')
         ylabel('Omega (deg/s)')
         axis tight; grid on; hold off
         saveas(gcf,[ardir 'OmegaBeforeAutoReg'],'fig')
      
      end
      
      dudx_ar0                    = dudx_ar;
      phidot_ar0                  = phidot_ar;
      omega_ar0                   = omega_ar;
      
      E_dudx0                     = rd*sqrt(mean(dudx0.^2));
      E_phidot0                   = rd*sqrt(mean(phidot0.^2));
      E_omega0                    = rd*sqrt(mean(omega0.^2));
       
      E_dudx_ar0                  = rd*sqrt(mean(dudx_ar0.^2));
      E_phidot_ar0                = rd*sqrt(mean(phidot_ar0.^2));
      E_omega_ar0                 = rd*sqrt(mean(omega_ar0.^2));
      
      fprintf(fid_ar,'\nInitial RMS of dudx, phidot, omega (deg/s):          %9.4f %9.4f %9.4f\n', ...
                      E_dudx0,E_phidot0,E_omega0);
      fprintf(fid_ar,'\nInitial RMS of dudx_ar, phidot_ar, omega_ar (deg/s): %9.4f %9.4f %9.4f\n', ...
                      E_dudx_ar0,E_phidot_ar0,E_omega_ar0);
           
      % Weights for the variances of phidot and omega
      E_uratio                    = E_dudx_ar0/E_dudx0;
      E_pratio                    = E_phidot_ar0/E_phidot0;
      E_oratio                    = E_omega_ar0 /E_omega0;
      
      WTU                         = 1/(1+E_uratio); % Weight for dudx_ar^2
      WTP                         = 1/(1+E_pratio); % Weight for phidot_ar^2
      WTO                         = 1/(1+E_oratio); % Weight for omega_ar^2
      WTC                         = 1;              % Weight for covariance solution
      
      % Adjust for the number of valid triad estimates
      WTU                         = WTU*min(1,mean(nx)/25);
      WTP                         = WTP*min(1,mean(ny)/25);
      WTO                         = WTO*min(1,mean(nz)/25);
      
      %--------------------------------------------------------------------

      iters_ar                    = 50;               % Number of AR iterations
      relax_ar                    = 0.2;              % Relaxation weight
      
      % Arrays for monitoring iteration progress
      abcd_ar                     = zeros(4,iters_ar);
      uprimeAll                   = zeros(6,nFrame,iters_ar);
      pprimeAll                   = zeros(6,nFrame,iters_ar);
      oprimeAll                   = zeros(6,nFrame,iters_ar);
      Esq                         = zeros(4,iters_ar+1);
      
      Esq(1,1)                    = WTP*mean(phidot_ar.^2)*rd^2;
      Esq(2,1)                    = WTO*mean(omega_ar.^2)*rd^2;
      Esq(3,1)                    = 0;
      Esq(4,1)                    = 0;
      
      fprintf(fid_ar,'\nVariance weights - dudx_ar, phidot_ar, omega_ar, original:     %9.4f %9.4f %9.4f %9.4f\n', ...
                        WTU,WTP,WTO,WTC);
                      
      if ~isempty(phip)
         
         fprintf(fid_ar,'\nCorrelation phidot_ar, omega_ar:     %9.4f \n', ...
                           correlation(phidot_ar,omega_ar));
         fprintf(fid_ar,'\nCorrelation phidot_ar, phidot-error: %9.4f \n', ...
                           correlation(phidot_ar,(phidot-phidotp)));
         fprintf(fid_ar,  'Correlation omega_ar, omega-error:   %9.4f \n', ...
                           correlation(omega_ar,(omega-omegap)));
         fprintf(fid_ar,'\nCorrelation phidot_ar, omega-error:  %9.4f \n', ...
                           correlation(phidot_ar,(omega-omegap)));
         fprintf(fid_ar,  'Correlation omega_ar, phidot-error:  %9.4f \n', ...
                           correlation(omega_ar,(phidot-phidotp)));
         fprintf(fid_ar,'\nRMS phidot error (deg/s):            %9.4f \n',rd*sqrt(mean((phidot-phidotp).^2)));
         fprintf(fid_ar,  'RMS omega error (deg/s):             %9.4f \n',rd*sqrt(mean((omega-omegap).^2)));
      
      end
      
      %--------------------------------------------------------------------
      %--------------------------------------------------------------------
      
      % Iteration start
      for iter = 1:iters_ar
      
         %-----------------------------------------------------------------
         %
         % Stage 2 - Calculate the partial derivatives of the output versus
         %           the input parameters

         % a:           Fraction of phidot_ar added to phidot
         % b:           Fraction of omega_ar added to phidot
         % c:           Fraction of phidot_ar added to omega
         % d:           Fraction of omega_ar added to omega

         % pprime(1,:): Partial derivative of phidot_ar wrt a
         % pprime(2,:): Partial derivative of phidot_ar wrt b
         % pprime(3,:): Partial derivative of phidot_ar wrt c
         % pprime(4,:): Partial derivative of phidot_ar wrt d

         % oprime(1,:): Partial derivative of omega_ar wrt a
         % oprime(2,:): Partial derivative of omega_ar wrt b
         % oprime(3,:): Partial derivative of omega_ar wrt c
         % oprime(4,:): Partial derivative of omega_ar wrt d

         uprime              = zeros(6,nFrame);
         pprime              = zeros(6,nFrame);
         oprime              = zeros(6,nFrame);

         % dd is a smidgen used to compute the partial derivatives. The only
         % requirement for dd is that it is small but not so small to cause
         % round-off errors to dominate. Note that it is divided out below.
         % Tests show that 1e-6, 1e-7 and 1e-8 all yield the same results
         % for some simulated cases since these numbers do not affect the
         % selection of points for the calculations in autoReg2. Larger
         % numbers make the derivatives depend on the thresholds for point
         % selection and thus create a large source of variance in the
         % derivatives. IOW, with a sufficiently small value of dd autoReg2
         % gets exactly the same points for its calculation for the zero
         % case and for the calculation of the partial derivatives below.
         dd                  = 1e-7;

         % 4 Partial derivatives wrt abcd (versus time)
         for kk = 1:4               % Add the smidgen to each of the 4 parameters

            if kk == 1; a = dd; b = 0;  c = 0;  d = 0;  end
            if kk == 2; a = 0;  b = dd; c = 0;  d = 0;  end
            if kk == 3; a = 0;  b = 0;  c = dd; d = 0;  end
            if kk == 4; a = 0;  b = 0;  c = 0;  d = dd; end

            phix         = phi      +a*phi_ar      +b*theta_ar   ;
            phidotx      = phidot   +a*phidot_ar   +b*omega_ar   ;
            phidotdotx   = phidotdot+a*phidotdot_ar+b*omegadot_ar;
            thetax       = theta    +c*phi_ar      +d*theta_ar   ;
            omegax       = omega    +c*phidot_ar   +d*omega_ar   ;
            omegadotx    = omegadot +c*phidotdot_ar+d*omegadot_ar;

            XYZ          = zeros(4,Nmax,nFrame);

            rrr          = zeros(3,1);

            for k = 1:nFrame

               % Create 3 X 3 rotation matrix and its inverse
               [M,Minv]      = makeRotM(thetax(k),omegax(k),omegadotx(k),phix(k),phidotx(k),phidotdotx(k),0);

               % Apply matrix inverse to get estimates of x-y-z
               for m = 1:NA(k)

                  rrr(1)       = rsR(m,k);
                  rrr(2)       = fsR(m,k)*lambda2;
                  rrr(3)       = asR(m,k)*lambda2;

                  XYZ(1:3,m,k) = Minv*rrr(:);

                  XYZ(4,m,k)   = rsR(m,k)/cos(phix(k))/cos(thetax(k));  % Thin ship approximation

               end

            end

            % Estimate the apparent rotation rates in the drydock coordinates
            [phi_ark,phidot_ark,phidotdot_ark, ...
             theta_ark,omega_ark,omegadot_ark, ...
             du_ark,dudx_ark,dudxdot_ark,      ...
             ~,~,~,~,~,~]                      = autoReg2(XYZ,time,NA,condM,condLim,wavePeriod_u, ...
                                                          triadkr,rsR,xyznoise,dr,fid_ar,ardir,0);

            uprime(kk,:) = (dudx_ark-dudx_ar)/dd;
            pprime(kk,:) = (phidot_ark-phidot_ar)/dd;
            oprime(kk,:) = (omega_ark-omega_ar)/dd;

         end  % Loop over partial derivatives wrt [a, b, c, d]

         uprimeAll(:,:,iter) = uprime;
         pprimeAll(:,:,iter) = pprime;
         oprimeAll(:,:,iter) = oprime;

         %--------------------------------------------------------------------
         %
         % Stage 3 - Calculate the least squares model for [a, b, c, d]

         % The total sum of squares is composed of 3 terms:
         %
         % 1. [N1,RHS1] Squares of phidot_ar - the appparent aspect angle
         %              rate in the drydock coordinates. This is weighted by
         %              a term dependent on the ratio of the variances of
         %              phidot and phidot_ar and its purpose is to reduce
         %              the drydock rotation rate by adjusting the angle
         %              rates in the radar coordinates.
         %
         % 2. [N2,RHS2] Squares of omega_ar - the appparent tilt angle
         %              rate in the drydock coordinates. This is weighted by
         %              a term dependent on the ratio of the variances of
         %              omaga and omega_ar and its purpose is to reduce
         %              the drydock rotation rate by adjusting the angle
         %              rates in the radar coordinates.
         %
         % 3. [N3,RHS3] Squares of the change in phidot and omega in the
         %              normal radar coordinate system. This term is
         %              weighted by the system parameter WTC and its
         %              purpose is to ensure that the solution stays close
         %              to the original solution before auto-registration.
         %

         dphidot             = phidot-phidot0;
         domega              = omega-omega0;

         N1                  = zeros(4,4);
         RHS1                = zeros(1,4);

         for m = 1:4
            N1(m,m)   = sum(uprime(m,:).^2);
            RHS1(1,m) = -sum(dudx_ar.*uprime(m,:));
            for mm = m+1:4
               N1(m,mm) = sum(uprime(m,:).*uprime(mm,:));
               N1(mm,m) = N1(m,mm);
            end
         end

         N2                  = zeros(4,4);
         RHS2                = zeros(1,4);

         for m = 1:4
            N2(m,m)   = sum(pprime(m,:).^2);
            RHS2(1,m) = -sum(phidot_ar.*pprime(m,:));
            for mm = m+1:4
               N2(m,mm) = sum(pprime(m,:).*pprime(mm,:));
               N2(mm,m) = N2(m,mm);
            end
         end

         N3                  = zeros(4,4);
         RHS3                = zeros(1,4);

         for m = 1:4
            N3(m,m)   = sum(oprime(m,:).^2);
            RHS3(1,m) = -sum(omega_ar.*oprime(m,:));
            for mm = m+1:4
               N3(m,mm) = sum(oprime(m,:).*oprime(mm,:));
               N3(mm,m) = N3(m,mm);
            end
         end

         N4                  = zeros(4,4);

         N4(1,1)             = sum(phidot_ar.^2);
         N4(2,2)             = sum(omega_ar.^2);
         N4(3,3)             = sum(phidot_ar.^2);
         N4(4,4)             = sum(omega_ar.^2);
         PO                  = sum(phidot_ar.*omega_ar);
         N4(1,2)             = PO;
         N4(2,1)             = PO;
         N4(3,4)             = PO;
         N4(4,3)             = PO;

         RHS4                = zeros(1,4);
         RHS4(1)             = -sum(phidot_ar.*dphidot);
         RHS4(2)             = -sum(omega_ar .*dphidot);
         RHS4(3)             = -sum(phidot_ar.*domega);
         RHS4(4)             = -sum(omega_ar .*domega);

         LHS_All             = (WTU*N1  +WTP*N2  +WTO*N3  +WTC*N4)\ ...
                               (WTU*RHS1+WTP*RHS2+WTO*RHS3+WTC*RHS4)';

         % Apply relaxation rate
         abcd                = relax_ar*LHS_All;

         abcd_ar(:,iter)     = abcd;

         a = abcd(1); b = abcd(2); c = abcd(3); d = abcd(4);

         %--------------------------------------------------------------------
         %
         % Stage 4 - Apply the abcd model to get modified rotation rates and
         %           recompute the XYZ results, then output the 'after' plots

         phi                 = phi      +a*phi_ar      +b*theta_ar   ;
         phidot              = phidot   +a*phidot_ar   +b*omega_ar   ;
         phidotdot           = phidotdot+a*phidotdot_ar+b*omegadot_ar;
         theta               = theta    +c*phi_ar      +d*theta_ar   ;
         omega               = omega    +c*phidot_ar   +d*omega_ar   ;
         omegadot            = omegadot +c*phidotdot_ar+d*omegadot_ar;

         [xyz,condM,xyznoise,xyzerr]  = computeXYZ(NA,nFrame,filenumber,lambda2,rsR,fsR,asR, ...
                                                   xyztrueR,theta,omega,omegadot,phi,phidot, ...
                                                   phidotdot,rrrsd);

         condLim                      = max(75,2.5*min(condM));

         if mod(iter,10) == 0

            fprintf(1,' Completed iteration number     %4i  of %4i\n',iter,iters_ar);

            if filenumber <= 0 && autoRegister > 1
               xyzErrA1 = xyzErrTrackable(xyz,xyztrueR,xyzerr,triadkr,triadka, ...
                                          nFrame,time,condM,condLim,condMP);
            end

         end

         % Estimate the new apparent rotation rates in the drydock coordinates

         if autoRegister > 1 && iter == iters_ar
            doPlots = 2;
         else
            doPlots = 1;
         end

         [phi_ar,phidot_ar,phidotdot_ar, ...
          theta_ar,omega_ar,omegadot_ar, ...
          du_ar,dudx_ar,dudxdot_ar,      ...
          ex,ey,ez,nx,ny,nz] = autoReg2(xyz,time,NA,condM,condLim,wavePeriod_u, ...
                                        triadkr,rsR,xyznoise,dr,fid_ar,ardir,doPlots);
                                     
         if autoRegister > 1 && iter == iters_ar

            [triadka,~,~,~,phicor] = xyzVelocity(xyz,time,NA,condM,condLim,triadkr,dr,rsR,   ...
                                                 fsR,asR,wavePeriod_u,xyznoise,fid_ar,ardir, ...
                                                 lambda2,phi,theta,0,2);
                                 
            [uvw_all]              = xyzVelocityAll(xyz,time,NA,triadka);

            fprintf(fid_ar,'\nRMS Velocities for All Targets:      %9.4f %9.4f %9.4f %9.4f\n', ...
                                      sqrt(mean(uvw_all(1,:).^2)),sqrt(mean(uvw_all(2,:).^2)), ...
                                      sqrt(mean(uvw_all(3,:).^2)),sqrt(mean(uvw_all(:).^2)));
                                   
         end                                    
                                             
         %--------------------------------------------------------------------
         %
         % Stage 5 - Diagnostic output

         if     autoRegister > 1 && iter == 1
            
            % Plot the partial derivatives for the first time

            figure(4073);clf
            plot(time,pprime(1,:)*rd,'b')
            hold on
            plot(time,pprime(2,:)*rd,'r')
            plot(time,pprime(3,:)*rd,'g')
            plot(time,pprime(4,:)*rd,'m')
            plot(time,phidot_ar*rd,'k')
            legend('a','b','c','d','phidot\_ar')
            title ('Initial PhidotPrime')
            xlabel('Time (s)')
            ylabel('Derivative (deg/s)')
            axis tight; grid on; hold off
            saveas(gcf,[ardir 'InitialPhidotPrime'],'fig')

            figure(4074);clf
            plot(time,oprime(1,:)*rd,'b')
            hold on
            plot(time,oprime(2,:)*rd,'r')
            plot(time,oprime(3,:)*rd,'g')
            plot(time,oprime(4,:)*rd,'m')
            plot(time,omega_ar*rd,'k')
            legend('a','b','c','d','omega\_ar')
            title ('Initial OmegaPrime')
            xlabel('Time (s)')
            ylabel('Derivative (deg/s)')
            axis tight; grid on; hold off
            saveas(gcf,[ardir 'InitialOmegaPrime'],'fig')

            figure(4075);clf
            plot(time,phidot_ar*rd,'b')
            hold on
            plot(time,omega_ar*rd,'r')
            plot(time,phidot_ar0*rd,'--b')
            plot(time,omega_ar0*rd,'--r')
            title('Initial Estimate of autoReg')
            legend('Phidot\_ar','Omega\_ar','Phidot\_ar0','Omega\_ar0')
            xlabel('Time (s)')
            ylabel('Derivative (deg/s)')
            axis tight; grid on; hold off
            saveas(gcf,[ardir 'InitialAutoreg'],'fig')

         elseif autoRegister > 1 && iter == iters_ar
            
            % Plot the partial derivatives for the last time

            figure(4076);clf
            plot(time,pprime(1,:)*rd,'b')
            hold on
            plot(time,pprime(2,:)*rd,'r')
            plot(time,pprime(3,:)*rd,'g')
            plot(time,pprime(4,:)*rd,'m')
            plot(time,phidot_ar*rd,'k')
            legend('a','b','c','d','phidot\_ar')
            title ('Final PhidotPrime')
            xlabel('Time (s)')
            ylabel('Derivative (deg/s)')
            axis tight; grid on; hold off
            saveas(gcf,[ardir 'FinalPhidotPrime'],'fig')

            figure(4077);clf
            plot(time,oprime(1,:)*rd,'b')
            hold on
            plot(time,oprime(2,:)*rd,'r')
            plot(time,oprime(3,:)*rd,'g')
            plot(time,oprime(4,:)*rd,'m')
            plot(time,omega_ar*rd,'k')
            legend('a','b','c','d','omega\_ar')
            title ('Final OmegaPrime')
            xlabel('Time (s)')
            ylabel('Derivative (deg/s)')
            axis tight; grid on; hold off
            saveas(gcf,[ardir 'FinalOmegaPrime'],'fig')

            figure(4078);clf
            plot(time,phidot_ar*rd,'b')
            hold on
            plot(time,omega_ar*rd,'r')
            plot(time,phidot_ar0*rd,'--b')
            plot(time,omega_ar0*rd,'--r')
            title('Final Estimate of autoReg')
            legend('Phidot\_ar','Omega\_ar','Phidot\_ar0','Omega\_ar0')
            xlabel('Time (s)')
            ylabel('Derivative (deg/s)')
            axis tight; grid on; hold off
            saveas(gcf,[ardir 'FinalAutoreg'],'fig')

         end

         E_dudx_ar         = rd*sqrt(mean(dudx_ar.^2));
         E_phidot_ar       = rd*sqrt(mean(phidot_ar.^2));
         E_omega_ar        = rd*sqrt(mean(omega_ar.^2));

         Esq(1,iter+1)     = WTP*mean(phidot_ar.^2)*rd^2;
         Esq(2,iter+1)     = WTO*mean(omega_ar.^2)*rd^2;
         Esq(3,iter+1)     = WTC*mean((phidot-phidot0).^2)*rd^2;
         Esq(4,iter+1)     = WTC*mean((omega-omega0).^2)*rd^2;

         fprintf(fid_ar,'\nRMS for dudx_ar, phidot_ar and omega_ar vs initial:  %8.4f %8.4f  %8.4f %8.4f %8.4f %8.4f\n', ...
                           E_dudx_ar0,E_phidot_ar0,E_omega_ar0,E_dudx_ar,E_phidot_ar,E_omega_ar);

         if ~isempty(phip)

            fprintf(fid_ar,'\nCorrelation phidot_ar, omega_ar:     %8.4f \n', ...
                              correlation(phidot_ar,omega_ar));
            fprintf(fid_ar,'\nCorrelation phidot_ar, phidot-error: %8.4f \n', ...
                              correlation(phidot_ar,(phidot-phidotp)));
            fprintf(fid_ar,  'Correlation omega_ar, omega-error:   %8.4f \n', ...
                              correlation(omega_ar,(omega-omegap)));
            fprintf(fid_ar,'\nCorrelation phidot_ar, omega-error:  %8.4f \n', ...
                              correlation(phidot_ar,(omega-omegap)));
            fprintf(fid_ar,  'Correlation omega_ar, phidot-error:  %8.4f \n', ...
                              correlation(omega_ar,(phidot-phidotp)));
            fprintf(fid_ar,'\nRMS phidot error (deg/s):            %8.4f \n',rd*sqrt(mean((phidot-phidotp).^2)));
            fprintf(fid_ar,  'RMS omega error (deg/s):             %8.4f \n',rd*sqrt(mean((omega-omegap).^2)));

         end
              
      end     % Iterations
      
      %--------------------------------------------------------------------
      %--------------------------------------------------------------------
      
      if autoRegister > 1
         
      %           Final Diagnostic Plots
      
         figure(4079);clf
         plot(abcd_ar')
         legend('a','b','c','d')
         xlabel('Iteration')
         ylabel('AR Parameters')
         axis tight; grid on

         figure(4080);clf
         plot(Esq(1,:),'b')
         hold on
         plot(Esq(2,:),'r')
         plot(Esq(3,:),'--b')
         plot(Esq(4,:),'--r')
         plot(sum(Esq,1),'k')
         legend('Esq\_phidot\_ar','Esq\_omega\_ar','Esq\_phidot0','Esq\_omega0','Esq\_Total')
         xlabel('Iteration')
         ylabel('Angle Rate Variance (deg^2/s^2)')
         axis tight; grid on; hold off
         saveas(gcf,[ardir 'Esq'],'fig')

         % Plots for omega and phidot after autoReg
         figure(4081);
         plot(time,phidot*rd,'b')
         hold on;
         plot(time,phidot_ar*rd,'m');
         plot(time,phidot_ar0*rd,'--m');
         legend('location','north')
         if ~isempty(phip)
            plot(time,phidotp*rd,'r')
            plot(time,(phidot-phidotp)*rd,'g')
            legend('Estimated','autoReg','autoReg0','Truth','Diff')
         else
            legend('Estimated','autoReg','autoReg0')
         end
         xlabel('Time (s)')
         ylabel('Phidot (deg/s)')
         title ('Phidot After autoReg')
         axis tight; grid on; hold off
         saveas(gcf,[ardir 'PhidotAfterAutoReg'],'fig')

         figure(4082);
         plot(time,omega*rd,'b')
         hold on;
         plot(time,omega_ar*rd,'m');
         plot(time,omega_ar0*rd,'--m');
         legend('location','north')
         if ~isempty(phip)
            plot(time,omegap*rd,'r')
            plot(time,(omega-omegap)*rd,'g')
            legend('Estimated','autoReg','autoReg0','Truth','Diff')
         else
            legend('Estimated','autoReg','autoReg0')
         end
         title ('Omega After autoReg')
         xlabel('Time (s)')
         ylabel('Omega (deg/s)')
         axis tight; grid on; hold off
         saveas(gcf,[ardir 'OmegaAfterAutoReg'],'fig')

         figure(4083);clf
         pvar  = zeros(4,iters_ar);
         for kk = 1:4
            pvar0      = squeeze(pprimeAll(kk,:,:));
            pvar(kk,:) = squeeze(var(pvar0));
         end
         plot(pvar(1,:),'b')
         hold on
         plot(pvar(2,:),'r')
         plot(pvar(3,:),'g')
         plot(pvar(4,:),'m')
         legend('a','b','c','d')
         title ('PhidotPrime Variance')
         xlabel('Iteration')
         ylabel('Variance')
         axis tight; grid on; hold off
         saveas(gcf,[ardir 'PhidotPrimeVar'],'fig')

         figure(4084);clf
         ovar  = zeros(4,iters_ar);
         for kk = 1:4
            ovar0      = squeeze(oprimeAll(kk,:,:));
            ovar(kk,:) = squeeze(var(ovar0));
         end
         plot(ovar(1,:),'b')
         hold on
         plot(ovar(2,:),'r')
         plot(ovar(3,:),'g')
         plot(ovar(4,:),'m')
         legend('a','b','c','d')
         title ('OmegaPrime Variance')
         xlabel('Iteration')
         ylabel('Variance')
         axis tight; grid on; hold off
         saveas(gcf,[ardir 'OmegaPrimeVar'],'fig')
      
      end
   
      % Plots for omega and phidot change after autoReg
      figure(4085);
      plot(time,phidot*rd,'b')
      hold on;
      plot(time,phidot0*rd,'r');
      plot(time,(phidot-phidot0)*rd,'g');
      legend('location','north')
      legend('New Estimated','Original','Diff')
      xlabel('Time (s)')
      ylabel('Phidot (deg/s)')
      title ('Phidot Change autoReg')
      axis tight; grid on; hold off
      saveas(gcf,[ardir 'PhidotChangeAutoReg'],'fig')

      figure(4086);
      plot(time,omega*rd,'b')
      hold on;
      plot(time,omega0*rd,'r');
      plot(time,(omega-omega0)*rd,'g');
      legend('location','north')
      legend('New Estimated','Original','Diff')
      title ('Omega Change autoReg')
      xlabel('Time (s)')
      ylabel('Omega (deg/s)')
      axis tight; grid on; hold off
      saveas(gcf,[ardir 'OmegaChangeAutoReg'],'fig')

      if autoRegister > 1

         xyzmovie(ifile,ardir,xyz,NA,'_xy_after',1,2,nr,dr,nFrame,condM,condLim,time);
         xyzmovie(ifile,ardir,xyz,NA,'_xz_after',1,3,nr,dr,nFrame,condM,condLim,time);

      end
      
      if ~isempty(phip)
         [~,~,~,~,~,~] = plotPerfectAngles(perf,time,theta,omega,omegadot,phi,phidot,phidotdot, ...
                                           phi0_User,theta0_User,ifile,outfile,figType);
      end
       
      fclose(fid_ar);  % Close AR Output File
   
   end  % if autoRegister > 0
   
   % ----------- Autoregistration diagnostic ------------------------------

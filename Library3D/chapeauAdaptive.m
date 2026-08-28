function [RF_Out,twidth,Period_Use] = chapeauAdaptive(RF_In,Period,time,dtbar,N,Sync,PSync)

% This is a bandpass filter that works in the time domain

RF_ErrorMin = 1e6;

Pfrac       = 0.005;

k_Use       = 0;

for k = -20:20
   
   Period_Use      = Period/(1+k*Pfrac);
   
   [RF_Out,twidth] = chapeau(RF_In,Period_Use,time,dtbar,N,Sync,PSync);
   
   RF_Error        = std(RF_Out-RF_In);
   
   if RF_Error < RF_ErrorMin
      k_Use       = k;
      RF_ErrorMin = RF_Error;
   end
   
   % fprintf(1,'RF_Error, RF_ErrorMin: %10i %10.6f %10.6f\n',k,RF_Error,RF_ErrorMin);

end

Period_Use      = Period/(1+k_Use*Pfrac);

[RF_Out,twidth] = chapeau(RF_In,Period_Use,time,dtbar,N,Sync,PSync);

% fprintf(1,'\n Initial and adaptive periods: \n%10.4f %10.4f\n',Period,Period_Use);
   
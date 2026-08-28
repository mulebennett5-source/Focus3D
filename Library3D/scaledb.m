function rcsdb = scaledb(rcs,topdb)

if topdb == 0
   
   rcsdb  = rcs;

else
   
   rcsmax = max(rcs(:));

   rcs    = rcs/rcsmax;

   rcsdb  = 10*log10(rcs);

   rcsdb(rcsdb<-topdb) = -topdb;

end
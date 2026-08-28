function meand = mean_d(a,d,option)

if option == 0
   meand  = mean(a);
else
   dimean = mean(1./d);
   admean = mean(a./d);
   meand  = admean/dimean;
end

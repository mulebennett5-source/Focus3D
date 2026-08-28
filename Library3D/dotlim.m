function dotlim = dotlim(ifile)
for k = 1:length(ifile)
   if ifile(k) == '.'; break; end
end
dotlim = ifile(1:k-1);

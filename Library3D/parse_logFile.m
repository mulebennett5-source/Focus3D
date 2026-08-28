function [rngBins,dopBins,rngRes,dopRes,efghz,reduce,dbinc,prf,naskip, ...
          nspf,nspt,color] = parse_logFile(logFile)

logTxt       = fileread(logFile);

[~, outParm] = regexp(logTxt,'Naskip\s*=\s*(?<NAXIS2>\S*)' ,'tokens','names','once');
naskip       = str2num(outParm.NAXIS2);

[~, outParm] = regexp(logTxt,'Nspf\s*=\s*(?<NAXIS2>\S*)'   ,'tokens','names','once');
nspf         = str2num(outParm.NAXIS2);

[~, outParm] = regexp(logTxt,'Nspt\s*=\s*(?<NAXIS2>\S*)'   ,'tokens','names','once');
if ~isempty(outParm) 
   nspt     = round( str2num(outParm.NAXIS2) );
   if nspt == 0; nspt = nspf; end
else
   nspt     = nspf;
end

[~, outParm] = regexp(logTxt,'Nfa\s*=\s*(?<NAXIS2>\S*)'   ,'tokens','names','once');
dopBins      = str2num(outParm.NAXIS2);

[~, outParm] = regexp(logTxt,'Prf\s*=\s*(?<NAXIS2>\S*)'   ,'tokens','names','once');
prf          = str2num(outParm.NAXIS2);

[~, outParm] = regexp(logTxt,'Efghz\s*=\s*(?<NAXIS2>\S*)' ,'tokens','names','once');
efghz        = str2num(outParm.NAXIS2);

[~, outParm] = regexp(logTxt,'Dbinc\s*=\s*(?<NAXIS2>\S*)' ,'tokens','names','once');
dbinc        = str2num(outParm.NAXIS2);

[~, outParm] = regexp(logTxt,'Reduce\s*=\s*(?<NAXIS2>\S*)','tokens','names','once');
if ~isempty(outParm) 
   reduce   = round( str2num(outParm.NAXIS2) );
else
   reduce   = 0;
end

[~, outParm] = regexp(logTxt,'Nfr\s*=\s*(?<NAXIS3>\S*)'   ,'tokens','names','once');
rngBins      = str2num(outParm.NAXIS3);

[~, outParm] = regexp(logTxt,'Fine Doppler sampling\s*\(Hz)\s*(?<CDELT2>\S*)','tokens','names','once');
dopRes       = str2num(outParm.CDELT2);

[~, outParm] = regexp(logTxt,'Final range sampling\s*\(m)\s*(?<CDELT3>\S*)','tokens','names','once');
rngRes       = str2num(outParm.CDELT3);

[~, outParm] = regexp(logTxt,'Color\s*=\s*(?<NAXIS3>\S*)'   ,'tokens','names','once');
color        = str2num(outParm.NAXIS3);

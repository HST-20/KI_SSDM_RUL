function T=ph1_paired_failures(outDir)
% Post-hoc, descriptive (after the confirmatory analysis; refits nothing).
% Paired comparison of KI-SSDM test MAE with f observed training failures
% against the same fleets with all 24 training units failed (censoring study,
% planned duty). Per fleet x = log(MAE_f/MAE_24); geometric-mean ratio with a
% t interval, and the mean difference in hours with a t interval. The same
% for the two single-clock comparators.
if nargin<1,outDir=fileparts(mfilename('fullpath'));end
M=readtable('C:\Users\harit\Desktop\FD_ALT_DATA\Vibration Data\runs\v19_confirm_C\StudyC_metrics.csv','TextType','char');
M=M(strcmp(M.policy,'planned'),:);
rows={};
for law={'fatigue_matched','mech_wear_preload'}
 for meth={'PI_DSSDM','Physics_SSM','Physics_FreeExponent'}
  A=M(strcmp(M.law,law{1}) & strcmp(M.method,meth{1}),:);
  ref=sortrows(A(A.observedTrainFailures==24,:),'replicate');
  for f=[12 6 3 0]
   B=sortrows(A(A.observedTrainFailures==f,:),'replicate');
   assert(isequal(B.replicate,ref.replicate),'ph1:pairing','Unpaired fleets');
   a=cap(B.MAE_h);b=cap(ref.MAE_h);x=log(a./b);d=a-b;
   [mx,lx,hx]=tci(x);[md,ld,hd]=tci(d);
   rows(end+1,:)={law{1},meth{1},f,numel(x),mean(a),mean(b),exp(mx),exp(lx),exp(hx),md,ld,hd,sum(a<b),sum(a>b)}; %#ok<AGROW>
  end
 end
end
T=cell2table(rows,'VariableNames',{'law','method','failures','fleets','MAE_f','MAE_24','ratio','ratio_low','ratio_high', ...
 'difference_h','difference_low','difference_high','fleetsBetter','fleetsWorse'});
writetable(T,fullfile(outDir,'ph1_paired_failures.csv'));
disp(T);
end

function y=cap(y),y(~isfinite(y))=1600;end

function [m,lo,hi]=tci(x)
n=numel(x);m=mean(x);lo=NaN;hi=NaN;if n<2,return;end
v=n-1;s=std(x)/sqrt(n);t=sqrt(v*(1/betaincinv(.05,v/2,.5)-1));lo=m-t*s;hi=m+t*s;
end

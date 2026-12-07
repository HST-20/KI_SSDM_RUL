function S=ph4_refits_summary(outDir)
% Post-hoc, descriptive summary of the refits R1-R3 (POSTHOC_PLAN.md) against
% the frozen confirmatory results. Paired geometric-mean ratios of test MAE
% (planned duty) with t intervals; one value per fleet.
if nargin<1,outDir=fileparts(mfilename('fullpath'));end
runs='C:\Users\harit\Desktop\FD_ALT_DATA\Vibration Data\runs';rd=@(d,f)readtable(fullfile(runs,d,f),'TextType','char');
A=rd('v19_confirm_A','StudyA_metrics.csv');Ac=rd('v19_confirm_A','StudyA_competing.csv');Ap=rd('v19_confirm_A','StudyA_parameters.csv');As=rd('v19_confirm_A','StudyA_selection.csv');
rows={};
for v={'posthoc_B1_competing_robust','R1';'posthoc_B2_usage_clocks','R2'}'
 if ~isfile(fullfile(runs,v{1},'StudyA_metrics.csv')),fprintf('%s not collected yet\n',v{1});continue;end
 B=rd(v{1},'StudyA_metrics.csv');Bc=rd(v{1},'StudyA_competing.csv');Bp=rd(v{1},'StudyA_parameters.csv');Bs=rd(v{1},'StudyA_selection.csv');
 for law={'mech_wear_preload','mech_thermal_transient'}
  k=pick(A,law{1},'PI_DSSDM');f=pick(A,law{1},'Physics_FreeExponent');b=pick(B,law{1},'PI_DSSDM');
  [~,ia,ib]=intersect(k.replicate,b.replicate);[~,fa]=ismember(k.replicate(ia),f.replicate);
  x=cap(b.MAE_h(ib));y=cap(k.MAE_h(ia));z=cap(f.MAE_h(fa));
  [r1,l1,h1]=gm(x./y);[r2,l2,h2]=gm(x./z);[r0,l0,h0]=gm(y./z);
  cp=Bp(strcmp(Bp.law,law{1}) & strcmp(Bp.fit,'competing'),:);ap=Ap(strcmp(Ap.law,law{1}) & strcmp(Ap.fit,'competing'),:);
  ub=1;if strcmp(v{2},'R2'),ub=1;end
  sel=Bs(strcmp(Bs.law,law{1}) & strcmp(Bs.policy,'planned') & Bs.selected==1,:);selA=As(strcmp(As.law,law{1}) & strcmp(As.policy,'planned') & As.selected==1,:);
  cc=Bc(strcmp(Bc.law,law{1}),:);ca=Ac(strcmp(Ac.law,law{1}),:);
  exB=sum(strcmp(sel.family,'competing') & ismember(sel.replicate,cc.replicate(cc.expectedWearFailures<12)));
  exA=sum(strcmp(selA.family,'competing') & ismember(selA.replicate,ca.replicate(ca.expectedWearFailures<12)));
  rows(end+1,:)={v{2},law{1},numel(x),mean(y),mean(x),mean(z),r1,l1,h1,r2,l2,h2,r0,l0,h0, ...
   sum(cp.converged==1),height(cp),sum(ap.converged==1),sum(cp.fatigueFrailtySD>=.999*ub),sum(ap.fatigueFrailtySD>=.999*.6), ...
   sum(strcmp(sel.family,'competing')),sum(strcmp(selA.family,'competing')),exB,exA}; %#ok<AGROW>
 end
end
if ~isempty(rows)
 S.A=cell2table(rows,'VariableNames',{'variant','law','fleets','MAE_frozenKI','MAE_variant','MAE_FreeExp','ratio_vs_frozenKI','lo1','hi1', ...
  'ratio_vs_FreeExp','lo2','hi2','frozenKI_vs_FreeExp','lo0','hi0','competingConverged','competingFits','frozenConverged','fatigueSDatBound','frozenAtBound06', ...
  'competingSelected','frozenCompetingSelected','exchanged','frozenExchanged'});
 disp(S.A);writetable(S.A,fullfile(outDir,'ph4_R1R2.csv'));
end
% R1 vs R2 directly
if all(cellfun(@(d)isfile(fullfile(runs,d,'StudyA_metrics.csv')),{'posthoc_B1_competing_robust','posthoc_B2_usage_clocks'}))
 B1=rd('posthoc_B1_competing_robust','StudyA_metrics.csv');B2=rd('posthoc_B2_usage_clocks','StudyA_metrics.csv');r={};
 for law={'mech_wear_preload','mech_thermal_transient'}
  a=pick(B1,law{1},'PI_DSSDM');b=pick(B2,law{1},'PI_DSSDM');[~,ia,ib]=intersect(a.replicate,b.replicate);
  [g,l,h]=gm(cap(b.MAE_h(ib))./cap(a.MAE_h(ia)));r(end+1,:)={law{1},numel(ia),mean(cap(a.MAE_h(ia))),mean(cap(b.MAE_h(ib))),g,l,h}; %#ok<AGROW>
 end
 S.R2vsR1=cell2table(r,'VariableNames',{'law','fleets','MAE_R1','MAE_R2','ratio_R2_over_R1','lo','hi'});disp(S.R2vsR1);writetable(S.R2vsR1,fullfile(outDir,'ph4_R2vsR1.csv'));
end
% R3
C=rd('v19_confirm_C','StudyC_metrics.csv');C=C(strcmp(C.policy,'planned') & strcmp(C.method,'PI_DSSDM') & strcmp(C.law,'fatigue_matched'),:);r={};
for d={'posthoc_B3e_check','posthoc_B3a_noise2','posthoc_B3b_noise4','posthoc_B3c_corr08','posthoc_B3d_onset05'}
 if ~isfile(fullfile(runs,d{1},'StudyC_metrics.csv')),fprintf('%s not collected yet\n',d{1});continue;end
 M=rd(d{1},'StudyC_metrics.csv');M=M(strcmp(M.policy,'planned') & strcmp(M.method,'PI_DSSDM'),:);
 for f=[24 3]
  m=sortrows(M(M.observedTrainFailures==f,:),'replicate');c=C(C.observedTrainFailures==f & ismember(C.replicate,m.replicate),:);c=sortrows(c,'replicate');
  assert(isequal(m.replicate,c.replicate));[g,l,h]=gm(cap(m.MAE_h)./cap(c.MAE_h));
  m24=sortrows(M(M.observedTrainFailures==24,:),'replicate');[g3,l3,h3]=deal(NaN);
  if f==3,[g3,l3,h3]=gm(cap(m.MAE_h)./cap(m24.MAE_h));end
  r(end+1,:)={d{1},f,height(m),mean(cap(c.MAE_h)),mean(cap(m.MAE_h)),g,l,h,g3,l3,h3,mean(m.rawCoverage),mean(m.coverage),max(abs(m.MAE_h-c.MAE_h))}; %#ok<AGROW>
 end
end
if ~isempty(r)
 S.R3=cell2table(r,'VariableNames',{'condition','failures','fleets','MAE_unmodified','MAE_condition','ratio_vs_unmodified','lo','hi','ratio_3_vs_24','lo3','hi3','rawCoverage','calibratedCoverage','maxAbsDiffToFrozen'});
 disp(S.R3);writetable(S.R3,fullfile(outDir,'ph4_R3.csv'));
end
end

function T=pick(A,law,method)
T=sortrows(A(strcmp(A.law,law) & strcmp(A.method,method) & strcmp(A.policy,'planned'),:),'replicate');
end

function y=cap(y),y(~isfinite(y))=1600;end

function [g,lo,hi]=gm(r)
x=log(r(:));n=numel(x);g=exp(mean(x));lo=NaN;hi=NaN;if n<2,return;end
v=n-1;s=std(x)/sqrt(n);t=sqrt(v*(1/betaincinv(.05,v/2,.5)-1));lo=exp(mean(x)-t*s);hi=exp(mean(x)+t*s);
end

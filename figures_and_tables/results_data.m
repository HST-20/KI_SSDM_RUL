function D=results_data(P)
%RESULTS_DATA Frozen results used by the figures and tables of the paper.
% Reads the confirmatory outputs only. Large files are reduced once and kept in
% the cache folder. Every estimate that the frozen analysis also reports is
% recomputed here from the fleet values and must agree to 1e-9.
if ~exist(P.cache,'dir'),mkdir(P.cache);end
rd=@(f)readtable(f,'TextType','string','Delimiter',',');an=@(n)rd(fullfile(P.ana,n));
D.A=rd(fullfile(P.runA,'StudyA_metrics.csv'));D.S=rd(fullfile(P.runA,'StudyA_selection.csv'));D.W=rd(fullfile(P.runA,'StudyA_competing.csv'));D.par=rd(fullfile(P.runA,'StudyA_parameters.csv'));D.life=rd(fullfile(P.runA,'StudyA_lifetimes.csv'));
D.HA=an('FamilyA_hypotheses.csv');D.HC=an('FamilyC_hypotheses.csv');D.sec=an('StudyA_secondary_secondary.csv');D.sel=an('StudyA_secondary_selection.csv');D.mnt=an('StudyA_secondary_maintenance.csv');
D.curves=an('StudyC_curves.csv');D.con=an('StudyC_contrasts.csv');D.selC=an('StudyC_selection.csv');D.sens=an('StudyC_sensitivity.csv');D.cat=an('StudyC_catalogue.csv');
D.C=studyC(P);[D.F,D.width]=predictions(P);D.H=hypotheses(P,D);
end

function C=studyC(P)
% Fleet values of every training set of Study C (main run and sensitivities).
f=fullfile(P.cache,'StudyC_fleet_metrics.csv');
if ~isfile(f)
 C=table();
 for run=["v19_confirm_C","v19_confirm_C_exact","v19_confirm_C_fast2","v19_confirm_C_slow2"]
  q=dir(fullfile(P.runs,run,'cells','*','cell_result.mat'));
  for i=1:numel(q)
   S=load(fullfile(q(i).folder,q(i).name),'E');k=regexp(q(i).folder,'(\w+)_rep(\d+)_fail(\d+)$','tokens','once');n=height(S.E.metrics);
   C=[C;table(repmat(run,n,1),repmat(string(k{1}),n,1),repmat(str2double(k{2}),n,1),repmat(str2double(k{3}),n,1),'VariableNames',{'run','law','replicate','failures'}) S.E.metrics(:,{'method','policy','MAE_h','coverage','rawCoverage','meanWidth_h','unavailableRows'})]; %#ok<AGROW>
  end
 end
 writetable(C,f);
end
C=readtable(f,'TextType','string','Delimiter',',');assert(height(C)==250*10,'Study C: %d rows',height(C));
end

function [F,W]=predictions(P)
% Forecasts of the first S1 and the first S7 fleet, and the band width of every
% method relative to the mean true RUL (median over fleets, planned duty).
f=fullfile(P.cache,'forecast_extract.mat');
if ~isfile(f)
 S=load(fullfile(P.runA,'Results.mat'),'R');T=S.R.predictions;v={'law','replicate','unit','method','policy','origin_h','trueRUL_h','predictedRUL_h','lower_h','upper_h','available'};T=T(:,v);
 for c={'law','unit','method','policy'},T.(c{1})=string(T.(c{1}));end
 F=T(T.replicate==1 & ismember(T.law,["fatigue_matched","mech_wear_preload"]),:);rows=cell(0,4);T=T(T.policy=="planned" & isfinite(T.trueRUL_h),:);
 for s=1:8,for m=1:numel(P.mkey)
  Q=T(T.law==P.skey{s} & T.method==P.mkey{m},:);g=findgroups(Q.replicate);r=splitapply(@(lo,hi,t)mean(hi-lo)/mean(t),Q.lower_h,Q.upper_h,Q.trueRUL_h,g);rows(end+1,:)={s,string(P.mkey{m}),median(r),numel(r)}; %#ok<AGROW>
 end,end
 W=cell2table(rows,'VariableNames',{'s','method','relwidth','fleets'});save(f,'F','W');
end
S=load(f);F=S.F;W=S.W;
end

function H=hypotheses(P,D)
% The nine rows of the eight hypotheses as error ratios, for both duty policies.
L=containers.Map(P.slab,P.skey);rows=cell(0,18);a=D.HA;c=D.HC;
for i=1:height(a)
 s=split(a.scenarios(i),'+')';
 [x,g,ki,co]=values_(D.A,s,L,a.comparator(i),"planned",[]);[m,lo,hi]=bal(x,g);[xp,gp]=values_(D.A,s,L,a.comparator(i),"probabilistic",[]);[mp,lp,hp]=bal(xp,gp);
 assert(max(abs([m lo hi mp]-[a.meanR(i) a.lower95(i) a.upper95(i) a.meanR_probabilistic(i)]))<1e-9,'%s differs from the frozen analysis',a.hypothesis(i));
 rows(end+1,:)={a.hypothesis(i),strjoin(s,'+'),a.comparator(i),a.claim(i),numel(x),bal(ki,g),bal(co,g),exp(-m),exp(-hi),exp(-lo),a.p(i),a.status(i),exp(-mp),exp(-hp),exp(-lp),a.signedRank_p(i),exp(-a.meanR_eligibleOnly(i)),a.meanGain_h(i)}; %#ok<AGROW>
end
M=D.C(D.C.run=="v19_confirm_C",:);
for i=1:height(c)
 [x,g,ki,co]=values_(M(M.failures==c.failures(i),:),"S1",L,c.comparator(i),"planned");[m,lo,hi]=bal(x,g);[xp,gp]=values_(M(M.failures==c.failures(i),:),"S1",L,c.comparator(i),"probabilistic");[mp,lp,hp]=bal(xp,gp);
 assert(max(abs([m lo hi mp]-[c.meanR(i) c.lower95(i) c.upper95(i) c.meanR_probabilistic(i)]))<1e-9,'%s differs from the frozen analysis',c.hypothesis(i));
 rows(end+1,:)={c.hypothesis(i),sprintf("S1, %d failures",c.failures(i)),c.comparator(i),"sup",numel(x),mean(ki),mean(co),exp(-m),exp(-hi),exp(-lo),c.p(i),c.status(i),exp(-mp),exp(-hp),exp(-lp),c.signedRank_p(i),exp(-c.meanR_convergedOnly(i)),c.meanGain_h(i)}; %#ok<AGROW>
end
H=cell2table(rows,'VariableNames',{'id','scenarios','comparator','claim','fleets','MAE_KI','MAE_comparator','ratio','ratio_lo','ratio_hi','p','status','ratio_prob','ratio_lo_prob','ratio_hi_prob','signedRank_p','ratio_converged','gain_h'});
assert(max(abs(H.MAE_comparator-H.MAE_KI-H.gain_h))<1e-9);
end

function [x,g,ki,co]=values_(T,scen,L,comparator,policy,~)
x=[];g=[];ki=[];co=[];
for s=scen
 z=T.law==L(char(s)) & T.policy==policy;A=sortrows(T(z & T.method=="PI_DSSDM",:),'replicate');B=sortrows(T(z & T.method==comparator,:),'replicate');assert(isequal(A.replicate,B.replicate) && ~isempty(A));
 ki=[ki;A.MAE_h];co=[co;B.MAE_h];x=[x;log(B.MAE_h./A.MAE_h)];g=[g;repmat(double(extractAfter(s,1)),height(A),1)]; %#ok<AGROW>
end
end

function [m,lo,hi]=bal(x,g) % mean of scenario means, Welch-Satterthwaite 95% limits
[n,mu,v]=grpstats(x,g,{'numel','mean','var'});k=numel(n);m=mean(mu);w=v./n;se=sqrt(sum(w))/k;f=sum(w)^2/sum(w.^2./(n-1));lo=m-tinv(.975,f)*se;hi=m+tinv(.975,f)*se;
end

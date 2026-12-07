function O=v19_secondary_A(action,varargin)
% Secondary outcomes of Study A of the KI-SSDM v19 plan. Everything here is
% descriptive; the hypotheses A1-A6 are tested in v19_analysis_A.
%   O=v19_secondary_A('secondary',runDir)          outcomes per scenario, method and duty policy
%   O=v19_secondary_A('selection',runDir)          selected KI-SSDM member, wear clock, run time
%   O=v19_secondary_A('maintenance',runDir[,opt])  long-run cost rates of replacement rules
%   O=v19_secondary_A('report',runDir,outDir)      all tables as CSV files
%   O=v19_secondary_A('verify',runDir)             maintenance code against KI_SSDM_v19('decision')
%   v19_secondary_A('selftest')
% runDir: a finished v19_benchmark run (Results.mat and the folder fleets).
switch action
 case 'secondary',O=secondary(varargin{1});
 case 'selection',O=selection(varargin{1});
 case 'maintenance',O=maintenance(varargin{:});
 case 'report',O=report(varargin{:});
 case 'verify',O=verify(varargin{1});
 case 'selftest',O=selftest();
 otherwise,error('v19S:action','Unknown action %s',action);
end
end

function L=laws()
L={'S1','fatigue_matched';'S2','fatigue_discrepancy';'S3','fatigue_emission_mismatch';'S4','fatigue_combined_mismatch'; ...
 'S5','fatigue_weak_gap';'S6','fatigue_load_exponent';'S7','mech_wear_preload';'S8','mech_thermal_transient'};
end

function R=report(runDir,outDir)
if ~exist(outDir,'dir'),mkdir(outDir);end
R=struct('secondary',secondary(runDir),'selection',selection(runDir),'maintenance',maintenance(runDir));
for f=fieldnames(R)',writetable(R.(f{1}),fullfile(outDir,['StudyA_secondary_' f{1} '.csv']));end
end

function O=secondary(runDir)
% MAE, gain, coverage, width, interval score and late-life bias. One value per
% fleet, then the mean over fleets with an unadjusted 95% t interval. Late
% life: origins in the last quarter of the unit's life; limit for the mean bias
% 1.5% of the mean TEST life of the scenario.
S=load(fullfile(runDir,'Results.mat'),'R');T=S.R.metrics;P=S.R.predictions;F=S.R.lifetimes;L=laws();rows={};
late=P(P.lifeFraction>=.75 & P.available & isfinite(P.predictedRUL_h),:);late.err=late.predictedRUL_h-late.trueRUL_h;
for s=1:size(L,1)
 A=T(strcmp(T.law,L{s,2}),:);if isempty(A),continue;end
 lim=.015*mean(F.life_h(strcmp(F.law,L{s,2}) & strcmp(F.split,'test')));B=late(strcmp(late.law,L{s,2}),:);
 for pol=unique(A.policy)'
  K=sortrows(A(strcmp(A.policy,pol{1}) & strcmp(A.method,'PI_DSSDM'),:),'replicate');k=cap(K.MAE_h);
  for m=unique(A.method,'stable')'
   M=sortrows(A(strcmp(A.policy,pol{1}) & strcmp(A.method,m{1}),:),'replicate');assert(isequal(M.replicate,K.replicate),'v19S:pairing','Unpaired fleets');
   x=cap(M.MAE_h);[a,al,ah]=tci(x);[g,gl,gh]=tci(x-k);[r,rl,rh]=tci(log(x./k));
   C=B(strcmp(B.policy,pol{1}) & strcmp(B.method,m{1}),:);b=NaN;bl=NaN;bh=NaN;nb=0;
   if ~isempty(C),v=splitapply(@mean,C.err,findgroups(C.replicate));[b,bl,bh]=tci(v);nb=numel(v);end
   rows(end+1,:)={L{s,1},pol{1},m{1},height(M),a,al,ah,g,gl,gh,r,rl,rh,mean(M.coverage,'omitnan'),mean(M.unitSimultaneousCoverage,'omitnan'), ...
    mean(M.unitMaxBandSimultaneousCoverage,'omitnan'),mean(M.rawCoverage,'omitnan'),median(M.meanWidth_h),median(M.intervalScore_h),sum(~isfinite(M.meanWidth_h)), ...
    b,bl,bh,nb,lim,abs(b)<=lim,sum(M.unavailableRows+M.censoredMedianRows)}; %#ok<AGROW>
  end
 end
end
O=cell2table(rows,'VariableNames',{'scenario','policy','method','fleets','MAE_h','MAE_low','MAE_high','gainOfKI_h','gain_low','gain_high', ...
 'meanR','R_low','R_high','coverage','simultaneousCoverage','unitMaxBandSimultaneousCoverage','coverageBeforeCalibration','medianWidth_h','medianIntervalScore_h','fleetsWithInfiniteWidth', ...
 'lateBias_h','lateBias_low','lateBias_high','fleetsWithLateOrigins','lateBiasLimit_h','lateBiasWithinLimit','missingForecasts'});
end

function O=selection(runDir)
% Member chosen by the knowledge pool, use of the wear clock and run time.
E=fleets(runDir);rows={};L=laws();
for s=1:size(L,1)
 z=find(strcmp({E.law},L{s,2}));if isempty(z),continue;end
 for pol=unique(E(z(1)).selection.policy)'
  n=zeros(1,3);conv=0;wear=0;sec=zeros(1,numel(z));
  for j=1:numel(z)
   Q=E(z(j)).selection;f=Q.family{strcmp(Q.policy,pol{1}) & Q.selected};n=n+strcmp(f,{'physics','physics_free','competing'});
   conv=conv+all(E(z(j)).parameters.converged);wear=wear+E(z(j)).competing.available;sec(j)=E(z(j)).elapsedSeconds;
  end
  rows(end+1,:)={L{s,1},pol{1},numel(z),n(1),n(2),n(3),wear,conv,mean(sec)/60,max(sec)/60}; %#ok<AGROW>
 end
end
O=cell2table(rows,'VariableNames',{'scenario','policy','fleets','selectedPhysics','selectedFreeExponent','selectedCompetingClocks', ...
 'wearClockFitted','allCandidatesConverged','meanMinutesPerFleet','maxMinutesPerFleet'});
end

function E=fleets(runDir)
% Finished cells of the run, without the fitted models.
d=dir(fullfile(runDir,'fleets','*','fleet_result.mat'));assert(~isempty(d),'v19S:fleets','No finished fleet in %s',runDir);E=[];
for j=1:numel(d)
 S=load(fullfile(d(j).folder,d(j).name),'E');S=rmfield(S.E,{'models','lateMetrics','metrics'});p=regexp(S.evidence,'^STUDYA:(\w+):rep(\d+)$','tokens','once');
 S.law=p{1};S.replicate=str2double(p{2});S.folder=d(j).folder;E=[E S]; %#ok<AGROW>
end
assert(numel(unique({E.sourceSHA256}))==1 || ~contains(runDir,'confirm'),'v19S:mixed','Fleets of a confirmatory run come from different code versions');
end

function c=settings()
% Frozen v18.5 values of the maintenance analysis (KI_SSDM_v19, v18_configuration).
q=KI_SSDM_v19('config:bench_pilot');
c=struct('alpha',q.decisionAlphaGrid,'ageQuantiles',q.decisionAgeQuantiles,'ratios',q.decisionFailureCostRatios,'boot',q.decisionBootstrap, ...
 'fl',q.relativeFloorHours,'cap',log(q.forecastHorizonHours+q.relativeFloorHours),'level',q.intervalAlpha,'scaleFloor',q.bandScaleFloor);
end

function O=maintenance(runDir,opt)
% Renewal-reward cost rate per 1000 h: a planned replacement costs 1, an
% in-service failure 1 + ratio. Rules:
%   cost_tuned            sequential one-sided conformal bound (level from a grid) with an age cap;
%                         level and cap minimise the cost rate on the VALIDATION units
%   conformal_lower       the same bound at the fixed level 90%, no age cap
%   age_replacement       age optimal on the TRAIN and VALIDATION lives; no telemetry
%   corrective_only       replacement at failure (simulated units only)
% The conformal scores come from the CALIBRATION units, so that tuning and
% calibration share no data (v18.5 tuned on the calibration units). Pooled
% groups weight scenarios equally. Uncertainty: bootstrap of fleets within a
% scenario and of units within a fleet, the same draws for every rule.
if nargin<2,opt=struct();end
if ~isfield(opt,'tuneOn'),opt.tuneOn='validation';end            % 'calibration' reproduces v18.5
if ~isfield(opt,'ageFrom'),opt.ageFrom={'train','validation'};end
if ~isfield(opt,'boot'),opt.boot=[];end
c=settings();if ~isempty(opt.boot),c.boot=opt.boot;end
E=fleets(runDir);L=laws();methods=E(1).methodNames;pol=unique(E(1).predictions.policy)';rows={};
G=[L(:,1) num2cell(L(:,1));{'S1-S6',L(1:6,1)';'S7-S8',L(7:8,1)';'S1-S8',L(:,1)'}];
for i=1:8,G{i,2}=L(i,1);end
law=cellfun(@(q)L{strcmp(L(:,2),q),1},{E.law},'UniformOutput',false);
for p=pol
 [names,rules,LEN,FAIL,A]=outcomes(E,methods,p{1},c,opt); % units x rules x ratios, fleet by fleet
 for g=1:size(G,1)
  if ~all(ismember(G{g,2},law)),continue;end
  sets=cellfun(@(s)find(strcmp(law,s)),G{g,2},'UniformOutput',false);
  old=rng;rng(424243,'twister');W=cell(c.boot,1);for b=1:c.boot,W{b}=draw(sets,LEN);end;rng(old);
  for r=1:numel(c.ratios)
   [v,f,len]=rate(sets,LEN,FAIL,r,c.ratios(r));B=zeros(c.boot,numel(v));for b=1:c.boot,B(b,:)=rate(sets,LEN,FAIL,r,c.ratios(r),W{b});end
   ref=find(strcmp(names,'PI_DSSDM') & strcmp(rules,'cost_tuned'));
   for k=1:numel(v)
    d=B(:,k)-B(:,ref);x=A(:,k,r,:);x=x([sets{:}],:,:,:);
    rows(end+1,:)={G{g,1},p{1},c.ratios(r),names{k},rules{k},numel([sets{:}]),f(k),len(k),v(k),pct(B(:,k),.025),pct(B(:,k),.975), ...
     v(k)-v(ref),pct(d,.025),pct(d,.975),median(x(:,1,1,1),'omitnan'),mean(isfinite(x(:,1,1,2)))}; %#ok<AGROW>
   end
  end
 end
end
O=cell2table(rows,'VariableNames',{'scenarios','policy','failureCostRatio','method','rule','fleets','failureFraction','meanCycle_h','costRatePer1000h', ...
 'costRate_low','costRate_high','differenceToKI','difference_low','difference_high','medianTunedLevel','shareWithAgeCap'});
end

function [names,rules,LEN,FAIL,A]=outcomes(E,methods,policy,c,opt)
% Cycle length and failure flag of every TEST unit under every rule. LEN{e} is
% units x rules x cost ratios. A(e,k,r,:) = tuned level and age cap of fleet e.
nm=numel(methods);names=[methods methods {'Age_replacement','Corrective_only'}];rules=[repmat({'cost_tuned'},1,nm) repmat({'conformal_lower'},1,nm) {'age_replacement','corrective_only'}];
nr=numel(c.ratios);LEN=cell(1,numel(E));FAIL=LEN;A=nan(numel(E),numel(names),nr,2);
for e=1:numel(E)
 F=E(e).lifetimes;lt=F(strcmp(F.split,'test'),:);lv=F(strcmp(F.split,opt.tuneOn),:);la=F.life_h(ismember(F.split,opt.ageFrom));n=height(lt);
 LEN{e}=repmat(lt.life_h,1,numel(names),nr);FAIL{e}=true(n,numel(names),nr);
 cal=E(e).calibrationPredictions;test=E(e).predictions;loo=strcmp(opt.tuneOn,'calibration');
 if loo,tune=cal;else,tune=valforecasts(E(e).folder);end
 for m=1:nm
  z=@(P)P(strcmp(P.method,methods{m}) & strcmp(P.policy,policy) & P.available,{'unit','originIndex','origin_h','trueRUL_h','predictedRUL_h'});
  Q=E(e).calibrationScales;Q=Q(strcmp(Q.method,methods{m}) & strcmp(Q.policy,policy),:);
  K=paths(z(cal),z(tune),z(test),Q,lv,lt,loo,c);
  for r=1:nr
   [LEN{e}(:,m,r),FAIL{e}(:,m,r),A(e,m,r,1),A(e,m,r,2)]=tune_rule(K,c.ratios(r),c);
   a=find(abs(c.alpha-c.level)<1e-12);LEN{e}(:,nm+m,r)=K.testLen(:,a);FAIL{e}(:,nm+m,r)=K.testFail(:,a);
  end
 end
 for r=1:nr,tau=optimal_age(la,c.ratios(r));k=2*nm+1;LEN{e}(:,k,r)=min(lt.life_h,tau);FAIL{e}(:,k,r)=lt.life_h<=tau;A(e,k,r,2)=tau;end
end
end

function T=valforecasts(folder)
d=dir(fullfile(folder,'candidates','forecasts','FINAL_VAL_unit*.mat'));assert(~isempty(d),'v19S:validation','No validation forecasts in %s',folder);T=table();
for j=1:numel(d),S=load(fullfile(d(j).folder,d(j).name),'predictions');T=[T;S.predictions(:,{'unit','method','policy','originIndex','origin_h','trueRUL_h','predictedRUL_h','available'})];end %#ok<AGROW>
end

function s=bandscale(x,Q,c)
s=ones(size(x));for j=1:height(Q),s(x>=Q.lowerPredictedRUL_h(j) & x<Q.upperPredictedRUL_h(j))=Q.scale(j);end
s=max(c.scaleFloor,s);
end

function K=paths(C,V,T,Q,lv,lt,loo,c)
% Outcome of the sequential bound at every level, for tuning units V and TEST
% units T. Scores come from the calibration units C at the same origin.
% loo: V = C, each unit's own score is left out of its quantile (v18.5).
na=numel(c.alpha);m=@(P)min(c.cap,log(P.predictedRUL_h+c.fl));sC=bandscale(C.predictedRUL_h,Q,c);sV=bandscale(V.predictedRUL_h,Q,c);sT=bandscale(T.predictedRUL_h,Q,c);
score=(m(C)-log(C.trueRUL_h+c.fl))./sC;good=isfinite(C.trueRUL_h) & ~isnan(score);mV=m(V);mT=m(T);
[~,iv]=ismember(V.unit,lv.unit);[~,it]=ismember(T.unit,lt.unit);assert(all(iv) && all(it),'v19S:units','Forecast of an unknown unit');
K=struct('life',lv.life_h,'testLife',lt.life_h,'len',zeros(height(lv),na),'fail',false(height(lv),na),'testLen',zeros(height(lt),na),'testFail',false(height(lt),na));
for a=1:na
 bV=nan(height(V),1);bT=nan(height(T),1);
 for o=unique([C.originIndex;V.originIndex;T.originIndex])'
  ic=find(C.originIndex==o);s=score(ic);gd=good(ic);z=T.originIndex==o;bT(z)=bound(mT(z),sT(z),cq(s(gd),c.alpha(a)),c.fl);
  if loo,for r=1:numel(ic),w=gd;w(r)=false;bV(ic(r))=bound(mV(ic(r)),sV(ic(r)),cq(s(w),c.alpha(a)),c.fl);end
  else,z=V.originIndex==o;bV(z)=bound(mV(z),sV(z),cq(s(gd),c.alpha(a)),c.fl);end
 end
 bV(isnan(V.predictedRUL_h))=NaN;bT(isnan(T.predictedRUL_h))=NaN;
 [K.len(:,a),K.fail(:,a)]=sequence(iv,V.origin_h,bV,lv.life_h);[K.testLen(:,a),K.testFail(:,a)]=sequence(it,T.origin_h,bT,lt.life_h);
end
end

function q=cq(s,alpha)
% Split-conformal quantile; NaN without scores, Inf when the level needs more units.
q=NaN;n=numel(s);if n==0,return;end
k=ceil((n+1)*(1-alpha));if k>n,q=Inf;else,s=sort(s);q=s(k);end
end

function b=bound(m,s,q,fl)
if isfinite(q),b=max(0,exp(m-q*s)-fl);else,b=zeros(size(m));end
end

function [len,fail]=sequence(unit,origin,b,life)
% At each origin the planned replacement time is origin + bound. It is
% committed only if it falls before the next scheduled origin; otherwise the
% decision waits for that origin. A unit that fails first is an in-service failure.
len=life(:);fail=true(numel(len),1);
for i=1:numel(len)
 r=find(unit==i);[t,o]=sort(origin(r));x=b(r(o));
 for j=1:numel(t)
  if isnan(x(j)),continue;end
  next=Inf;if j<numel(t),next=t(j+1);end
  if t(j)+x(j)<next,if t(j)+x(j)<life(i),len(i)=max(t(j)+x(j),t(j));fail(i)=false;end,break;end
 end
end
end

function tau=optimal_age(T,ratio)
T=sort(T(isfinite(T)));tau=Inf;if isempty(T),return;end
best=(1+ratio)/mean(T);for a=unique(T)',x=a-1e-9;v=(1+ratio*mean(T<=x))/mean(min(T,x));if v<best-1e-15,best=v;tau=x;end,end
end

function [len,fail,alpha,tau]=tune_rule(K,ratio,c)
% (level, age cap) with the smallest cost rate on the tuning units. The class
% contains pure age replacement (level NaN) and the plain bound (cap Inf); the
% default level without a cap is evaluated first and wins ties.
taus=[Inf optimal_age(K.life,ratio)];z=sort(K.life);taus=unique([taus z(max(1,ceil(c.ageQuantiles(:)'*numel(z))))'-1e-9],'stable');
[~,first]=min(abs(c.alpha-c.level));best=Inf;tau=Inf;pick=first;
for a=[first setdiff(1:numel(c.alpha),first) 0]
 if a==0,l0=K.life;f0=true(size(l0));else,l0=K.len(:,a);f0=K.fail(:,a);end
 for t=taus,l=min(l0,t);f=f0 & ~(t<l0);if sum(l)<=0,continue;end
  v=sum(1+ratio*f)/sum(l);if v<best-1e-12,best=v;pick=a;tau=t;end
 end
end
if pick==0,len=K.testLife;fail=true(size(len));alpha=NaN;else,len=K.testLen(:,pick);fail=K.testFail(:,pick);alpha=c.alpha(pick);end
cut=tau<len;len(cut)=tau;fail(cut)=false;
end

function W=draw(sets,LEN)
% One bootstrap draw: fleets within each scenario, units within each fleet.
W=cell(1,numel(sets));
for s=1:numel(sets),f=sets{s}(randi(numel(sets{s}),1,numel(sets{s})));W{s}=arrayfun(@(e){e,randi(size(LEN{e},1),size(LEN{e},1),1)},f,'UniformOutput',false);end
end

function [v,f,len]=rate(sets,LEN,FAIL,r,ratio,W)
% Cost rate per 1000 h: scenario means of cost and cycle length, scenarios
% weighted equally. Within one scenario this is sum(cost)/sum(length).
nk=size(LEN{1},2);cost=zeros(1,nk);len=cost;f=cost;
for s=1:numel(sets)
 l=zeros(1,nk);b=l;n=0;
 if nargin<6,for e=sets{s},l=l+sum(LEN{e}(:,:,r),1);b=b+sum(FAIL{e}(:,:,r),1);n=n+size(LEN{e},1);end
 else,for w=1:numel(W{s}),e=W{s}{w}{1};i=W{s}{w}{2};l=l+sum(LEN{e}(i,:,r),1);b=b+sum(FAIL{e}(i,:,r),1);n=n+numel(i);end,end
 len=len+l/n;f=f+b/n;cost=cost+(n+ratio*b)/n;
end
v=1000*cost./len;len=len/numel(sets);f=f/numel(sets);
end

function y=cap(y),y(~isfinite(y))=1600;end

function q=pct(x,p),x=sort(x(isfinite(x)));q=NaN;if ~isempty(x),q=x(max(1,min(numel(x),ceil(p*numel(x)))));end,end

function [m,lo,hi]=tci(x)
n=numel(x);m=mean(x);lo=NaN;hi=NaN;if n<2,return;end
v=n-1;s=std(x)/sqrt(n);t=sqrt(v*(1/betaincinv(.05,v/2,.5)-1));lo=m-t*s;hi=m+t*s;
end

function O=verify(runDir)
% With tuning and age replacement on the CALIBRATION units the code must
% reproduce the v18.5 routine (KI_SSDM_v19, mode 'decision'), which needs the
% fleets in its own format. One scenario at a time: v18.5 pools all fleets.
E=fleets(runDir);O=table();
for law=unique({E.law})
 z=find(strcmp({E.law},law{1}));x=cell(1,numel(z));P=table();
 for j=1:numel(z)
  F=E(z(j)).lifetimes;F.experiment=repmat(j,height(F),1);t=E(z(j)).predictions;k=E(z(j)).calibrationPredictions;t.experiment(:)=j;k.experiment(:)=j;P=[P;t]; %#ok<AGROW>
  x{j}=struct('unitLifetimes',F,'predictions',t,'calibrationPredictions',k,'calibrationScales',E(z(j)).calibrationScales);
 end
 tmp=tempname;mkdir(tmp);R=struct('config',KI_SSDM_v19('config:bench_pilot'),'predictions',P,'experiments',{x},'outputDir',tmp);save(fullfile(tmp,'R.mat'),'R','-v7.3');
 [~,D]=evalc('KI_SSDM_v19(''decision'',struct(''dataFile'',fullfile(tmp,''R.mat''),''decisionBootstrap'',2,''outputDir'',tmp))');D=D.table;rmdir(tmp,'s');
 M=maintenance(runDir,struct('tuneOn','calibration','ageFrom',{{'calibration'}},'boot',2));L=laws();M=M(strcmp(M.scenarios,L{strcmp(L(:,2),law{1}),1}),:);
 D.method=strrep(strrep(D.method,'Age_replacement_CAL_optimal','Age_replacement'),'Run_to_failure','Corrective_only');
 D.rule(strcmp(D.method,'Age_replacement'))={'age_replacement'};D.rule(strcmp(D.method,'Corrective_only'))={'corrective_only'};
 J=innerjoin(M,D,'Keys',{'policy','failureCostRatio','method','rule'},'LeftVariables',{'policy','failureCostRatio','method','rule','costRatePer1000h','failureFraction'},'RightVariables',{'costRatePer1000h','failureFraction'});
 O=[O;table(law,height(M),height(J),max(abs(J.costRatePer1000h_M-J.costRatePer1000h_D)),max(abs(J.failureFraction_M-J.failureFraction_D)), ...
  'VariableNames',{'law','rows','comparedRows','largestRateDifference','largestFailureFractionDifference'})]; %#ok<AGROW>
end
end

function O=selftest()
% Known answers of the rule primitives.
assert(isinf(cq((1:9)',.05)) && cq((1:9)',.5)==5 && isnan(cq([],.1)));
[l,f]=sequence([1;1;2;2],[80;160;80;160],[200;30;50;10],[300;120]);assert(isequal(l,[190;120]) && isequal(f,[false;true])); % unit 2: 80+50 = 130 h > life 120 h
[l,f]=sequence([1;1],[80;160],[NaN;500],400);assert(l==400 && f); % a late bound beyond the life is an in-service failure
T=[100;100;100;1000];a=optimal_age(T,8);assert(abs(a-(100-1e-9))<1e-6);assert(isinf(optimal_age([500;500.0000001],0)));
c=struct('alpha',[.1 .3],'level',.1,'ageQuantiles',.5);K=struct('life',[100;200],'testLife',[150;250],'len',[90 60;180 120],'fail',[false false;false false],'testLen',[140 70;250 130],'testFail',[false false;true false]);
[l,f,al,ta]=tune_rule(K,8,c);assert(isequal(l,[140;250]) && isequal(f,[false;true]) && al==.1 && isinf(ta));
LEN={ones(2,1,1)*100,ones(2,1,1)*300};FAIL={[true;false],[false;false]};v=rate({1,2},LEN,FAIL,1,4);assert(abs(v-1000*((2+4)/2+1)/(100+300))<1e-9);
[v1,~]=rate({[1 2]},LEN,FAIL,1,4);assert(abs(v1-1000*(4+4)/800)<1e-9);
[m,lo,hi]=tci([.1;.2;.3;.4;.5]);assert(abs(m-.3)<1e-12 && abs(hi-lo-2*2.776445*std([.1 .2 .3 .4 .5])/sqrt(5))<1e-5);
fprintf('v19_secondary_A self-test passed.\n');O=true;
end

function O=ph3_decision_extras(outDir)
% Post-hoc, descriptive analyses of the decision layer on the saved
% benchmark forecasts (after the confirmatory analysis; no model is refitted).
%  1. Calibration units at risk per origin and how often the conformal rank
%     k = ceil((n+1)(1-alpha)) exceeds n (alpha = 0.02, 0.05, 0.10).
%  2. Paired bootstrap differences of cost rates (same draws for all rules):
%     KI-SSDM 90% lower bound against age replacement and the comparators.
%  3. Cost-tuned rule with the full level grid and with the levels whose rank
%     exists at every origin.
%  4. One-sided bound calibrated on right-censored calibration units, with the
%     observed time min(T,C) in place of the failure time (conservative).
% The rule primitives are copied unchanged from the frozen secondary analysis.
if nargin<1,outDir=fileparts(mfilename('fullpath'));end
addpath('C:\Users\harit\Desktop\FD_ALT_DATA\Vibration Data\freeze_v19\code');
runDir='C:\Users\harit\Desktop\FD_ALT_DATA\Vibration Data\runs\v19_confirm_A';
c=settings();E=fleets(runDir);L=laws();policy='planned';
law=cellfun(@(q)L{strcmp(L(:,2),q),1},{E.law},'UniformOutput',false);
methods={'PI_DSSDM','Physics_FreeExponent','Gamma_RE_Duty'};nm=numel(methods);
feasible=c.alpha(c.alpha>=.10-1e-12);
levels=[12 6 3];D=25;
% rules: 1-3 lower bound (methods), 4 KI tuned full grid, 5 KI tuned feasible grid, 6 age replacement
names=[strcat(methods,'_lower') {'PI_DSSDM_tuned_full','PI_DSSDM_tuned_feasible','Age_replacement'}];nr=numel(c.ratios);
LEN=cell(1,numel(E));FAIL=LEN;tunedAlpha=nan(numel(E),2,nr);
CL=cell(numel(levels),D);for a=1:numel(levels),for d=1:D,CL{a,d}=struct('len',{cell(1,numel(E))},'fail',{cell(1,numel(E))});end,end
cnt={};cov={};
for e=1:numel(E)
 F=E(e).lifetimes;lt=F(strcmp(F.split,'test'),:);lv=F(strcmp(F.split,'validation'),:);lc=F(strcmp(F.split,'calibration'),:);
 la=F.life_h(ismember(F.split,{'train','validation'}));n=height(lt);
 LEN{e}=repmat(lt.life_h,1,numel(names),nr);FAIL{e}=true(n,numel(names),nr);
 cal=E(e).calibrationPredictions;test=E(e).predictions;V0=valforecasts(E(e).folder);
 for m=1:nm
  z=@(P)P(strcmp(P.method,methods{m}) & strcmp(P.policy,policy) & P.available,{'unit','originIndex','origin_h','trueRUL_h','predictedRUL_h'});
  Q=E(e).calibrationScales;Q=Q(strcmp(Q.method,methods{m}) & strcmp(Q.policy,policy),:);
  C=z(cal);T=z(test);
  % 1. units at risk per origin
  sc=(min(c.cap,log(C.predictedRUL_h+c.fl))-log(C.trueRUL_h+c.fl));gd=isfinite(C.trueRUL_h) & ~isnan(sc);
  for o=unique(C.originIndex)'
   k=gd & C.originIndex==o;nn=sum(k);
   cnt(end+1,:)={law{e},E(e).replicate,methods{m},o,nn,ceil((nn+1)*.98)>nn,ceil((nn+1)*.95)>nn,ceil((nn+1)*.90)>nn}; %#ok<AGROW>
  end
  % 2. lower bound at the primary level, uncensored calibration
  for r=1:nr
   [LEN{e}(:,m,r),FAIL{e}(:,m,r),cv]=lower_rule(C,T,Q,lt,c,c.level,[]);
  end
  cov(end+1,:)={law{e},E(e).replicate,methods{m},24,0,cv}; %#ok<AGROW>
  % 3. tuned rules (KI-SSDM only)
  if m==1
   for g=1:2
    cg=c;if g==2,cg.alpha=feasible;end
    K=paths(C,z(V0),T,Q,lv,lt,false,cg);
    for r=1:nr,[LEN{e}(:,nm+g,r),FAIL{e}(:,nm+g,r),tunedAlpha(e,g,r)]=tune_rule(K,c.ratios(r),cg);end
   end
   % 4. censored calibration units
   for a=1:numel(levels)
    for d=1:D
     rng(1e6*a+1e3*d+e,'twister');cens=censor(lc.life_h,levels(a));
     [l1,f1,cv]=lower_rule(C,T,Q,lt,c,c.level,struct('unit',{lc.unit},'C',cens));
     CL{a,d}.len{e}=l1;CL{a,d}.fail{e}=f1;
     if d==1,cov(end+1,:)={law{e},E(e).replicate,methods{m},levels(a),d,cv};end %#ok<AGROW>
    end
   end
  end
 end
 for r=1:nr,tau=optimal_age(la,c.ratios(r));k=numel(names);LEN{e}(:,k,r)=min(lt.life_h,tau);FAIL{e}(:,k,r)=lt.life_h<=tau;end
 fprintf('fleet %d/%d done\n',e,numel(E));
end
O.counts=cell2table(cnt,'VariableNames',{'scenario','replicate','method','originIndex','unitsAtRisk','rankMissing02','rankMissing05','rankMissing10'});
O.coverage=cov;
% group results
G={'S1-S6',L(1:6,1)';'S7',{'S7'};'S8',{'S8'}};rows={};drows={};crows={};
for g=1:size(G,1)
 sets=cellfun(@(s)find(strcmp(law,s)),G{g,2},'UniformOutput',false);
 old=rng;rng(424243,'twister');W=cell(c.boot,1);for b=1:c.boot,W{b}=draw(sets,LEN);end;rng(old);
 for r=1:nr
  [v,f]=rate(sets,LEN,FAIL,r,c.ratios(r));B=zeros(c.boot,numel(v));for b=1:c.boot,B(b,:)=rate(sets,LEN,FAIL,r,c.ratios(r),W{b});end
  for k=1:numel(v),rows(end+1,:)={G{g,1},c.ratios(r),names{k},f(k),v(k),pct(B(:,k),.025),pct(B(:,k),.975)};end %#ok<AGROW>
  ki=1;for k=[2 3 4 5 6],dd=B(:,ki)-B(:,k);drows(end+1,:)={G{g,1},c.ratios(r),names{ki},names{k},v(ki)-v(k),pct(dd,.025),pct(dd,.975),mean(dd<0)};end %#ok<AGROW>
  for a=1:numel(levels)
   vv=zeros(D,1);ff=vv;
   for d=1:D
    LL=cellfun(@(x)x,LEN,'UniformOutput',false);FF=FAIL;
    for e=[sets{:}],LL{e}=CL{a,d}.len{e};FF{e}=CL{a,d}.fail{e};end
    LL=cellfun(@(x)repmat(x,1,1,nr),LL,'UniformOutput',false);FF=cellfun(@(x)repmat(x,1,1,nr),FF,'UniformOutput',false);
    [v1,f1]=rate(sets,LL,FF,r,c.ratios(r));vv(d)=v1(1);ff(d)=f1(1);
   end
   crows(end+1,:)={G{g,1},c.ratios(r),levels(a),mean(ff),mean(vv),min(vv),max(vv)}; %#ok<AGROW>
  end
 end
end
O.costs=cell2table(rows,'VariableNames',{'group','ratio','rule','failureFraction','costRate','low','high'});
O.differences=cell2table(drows,'VariableNames',{'group','ratio','rule','against','difference','low','high','shareBootstrapBelowZero'});
O.censored=cell2table(crows,'VariableNames',{'group','ratio','calibrationFailures','failureFraction','meanCostRate','minCostRate','maxCostRate'});
O.tunedAlpha=tunedAlpha;
writetable(O.counts,fullfile(outDir,'ph3_counts.csv'));writetable(O.costs,fullfile(outDir,'ph3_costs.csv'));
writetable(O.differences,fullfile(outDir,'ph3_differences.csv'));writetable(O.censored,fullfile(outDir,'ph3_censored.csv'));
save(fullfile(outDir,'ph3_results.mat'),'O');
summary(O,law,c);
end

function summary(O,law,c)
T=O.counts;
fprintf('\nUnits at risk per origin (all methods, planned): median [min max]\n');
for o=1:4,x=T.unitsAtRisk(T.originIndex==o);fprintf(' origin %d: %g [%g %g]; rank missing at .02 %.3f, .05 %.3f, .10 %.3f\n',o,median(x),min(x),max(x), ...
 mean(T.rankMissing02(T.originIndex==o)),mean(T.rankMissing05(T.originIndex==o)),mean(T.rankMissing10(T.originIndex==o)));end
for g=1:2,x=O.tunedAlpha(:,g,2);fprintf('Tuned level at ratio 8 (grid %d): ',g);u=unique(x(isfinite(x)))';for a=u,fprintf('%.2f:%d ',a,sum(x==a));end;fprintf('NaN(age only):%d\n',sum(isnan(x)));end
disp(O.costs(O.costs.ratio==8,:));disp(O.differences);disp(O.censored);
cv=O.coverage;fprintf('\nOne-sided coverage on TEST rows by origin (KI-SSDM):\n');
for lev=[24 12 6 3]
 z=strcmp(cv(:,3),'PI_DSSDM') & cell2mat(cv(:,4))==lev;X=cell2mat(cv(z,6));
 fprintf(' calibration failures %2d: coverage %s; zero bounds %s\n',lev,mat2str(mean(X(:,1:4),1,'omitnan'),3),mat2str(mean(X(:,5:8),1,'omitnan'),3));
end
end

function [len,fail,cv]=lower_rule(C,T,Q,lt,c,alpha,cens)
% Sequential one-sided bound at level 1-alpha for the TEST units. cens: censoring
% time of every calibration unit (empty: no censoring). A censored calibration
% unit is at risk at an origin only if it is still observed; its outcome is the
% observed residual time min(T,C)-origin, which never exceeds its RUL.
m=@(P)min(c.cap,log(P.predictedRUL_h+c.fl));sC=bandscale(C.predictedRUL_h,Q,c);sT=bandscale(T.predictedRUL_h,Q,c);
y=C.trueRUL_h;use=true(height(C),1);
if ~isempty(cens),[~,ix]=ismember(C.unit,cens.unit);obs=cens.C(ix)-C.origin_h;use=obs>0;y=min(y,obs);end
score=(m(C)-log(y+c.fl))./sC;good=isfinite(y) & ~isnan(score) & use;mT=m(T);bT=nan(height(T),1);zb=nan(1,4);cvo=nan(1,4);
for o=unique(T.originIndex)'
 q=cq(score(C.originIndex==o & good),alpha);z=T.originIndex==o;bT(z)=bound(mT(z),sT(z),q,c.fl);
 if o<=4,zb(o)=~isfinite(q);end
end
bT(isnan(T.predictedRUL_h))=NaN;[~,it]=ismember(T.unit,lt.unit);
for o=1:4,z=T.originIndex==o & isfinite(bT) & isfinite(T.trueRUL_h);if any(z),cvo(o)=mean(T.trueRUL_h(z)>=bT(z));end,end
[len,fail]=sequence(it,T.origin_h,bT,lt.life_h);cv=[cvo zb];
end

function C=censor(T,target)
% Censoring law of the censoring study applied to calibration units:
% C = min(tau*A, R, 600 h), A ~ U(0.3,1), R ~ Weibull(shape 1.5, scale 2000 h);
% tau places the number of observed failures at the target.
n=numel(T);A=.3+.7*rand(n,1);R=2000*(-log(rand(n,1))).^(1/1.5);cap=min(R,600);
can=T<=cap;tau=sort(T(can)./A(can));
if numel(tau)<=target,t=Inf;else,t=.5*(tau(target)+tau(target+1));if target==0,t=.5*tau(1);end,end
C=min(t*A,cap);
end

% ---- copied unchanged from the frozen secondary analysis ----
function L=laws()
L={'S1','fatigue_matched';'S2','fatigue_discrepancy';'S3','fatigue_emission_mismatch';'S4','fatigue_combined_mismatch'; ...
 'S5','fatigue_weak_gap';'S6','fatigue_load_exponent';'S7','mech_wear_preload';'S8','mech_thermal_transient'};
end

function E=fleets(runDir)
d=dir(fullfile(runDir,'fleets','*','fleet_result.mat'));E=[];
for j=1:numel(d)
 S=load(fullfile(d(j).folder,d(j).name),'E');S=rmfield(S.E,{'models','lateMetrics','metrics'});p=regexp(S.evidence,'^STUDYA:(\w+):rep(\d+)$','tokens','once');
 S.law=p{1};S.replicate=str2double(p{2});S.folder=d(j).folder;E=[E S]; %#ok<AGROW>
end
end

function c=settings()
q=KI_SSDM_v19('config:bench_pilot');
c=struct('alpha',q.decisionAlphaGrid,'ageQuantiles',q.decisionAgeQuantiles,'ratios',q.decisionFailureCostRatios,'boot',q.decisionBootstrap, ...
 'fl',q.relativeFloorHours,'cap',log(q.forecastHorizonHours+q.relativeFloorHours),'level',q.intervalAlpha,'scaleFloor',q.bandScaleFloor);
end

function T=valforecasts(folder)
d=dir(fullfile(folder,'candidates','forecasts','FINAL_VAL_unit*.mat'));T=table();
for j=1:numel(d),S=load(fullfile(d(j).folder,d(j).name),'predictions');T=[T;S.predictions(:,{'unit','method','policy','originIndex','origin_h','trueRUL_h','predictedRUL_h','available'})];end %#ok<AGROW>
end

function s=bandscale(x,Q,c)
s=ones(size(x));for j=1:height(Q),s(x>=Q.lowerPredictedRUL_h(j) & x<Q.upperPredictedRUL_h(j))=Q.scale(j);end
s=max(c.scaleFloor,s);
end

function K=paths(C,V,T,Q,lv,lt,loo,c)
na=numel(c.alpha);m=@(P)min(c.cap,log(P.predictedRUL_h+c.fl));sC=bandscale(C.predictedRUL_h,Q,c);sV=bandscale(V.predictedRUL_h,Q,c);sT=bandscale(T.predictedRUL_h,Q,c);
score=(m(C)-log(C.trueRUL_h+c.fl))./sC;good=isfinite(C.trueRUL_h) & ~isnan(score);mV=m(V);mT=m(T);
[~,iv]=ismember(V.unit,lv.unit);[~,it]=ismember(T.unit,lt.unit);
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
q=NaN;n=numel(s);if n==0,return;end
k=ceil((n+1)*(1-alpha));if k>n,q=Inf;else,s=sort(s);q=s(k);end
end

function b=bound(m,s,q,fl)
if isfinite(q),b=max(0,exp(m-q*s)-fl);else,b=zeros(size(m));end
end

function [len,fail]=sequence(unit,origin,b,life)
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
W=cell(1,numel(sets));
for s=1:numel(sets),f=sets{s}(randi(numel(sets{s}),1,numel(sets{s})));W{s}=arrayfun(@(e){e,randi(size(LEN{e},1),size(LEN{e},1),1)},f,'UniformOutput',false);end
end

function [v,f,len]=rate(sets,LEN,FAIL,r,ratio,W)
nk=size(LEN{sets{1}(1)},2);cost=zeros(1,nk);len=cost;f=cost;
for s=1:numel(sets)
 l=zeros(1,nk);b=l;n=0;
 if nargin<6,for e=sets{s},l=l+sum(LEN{e}(:,:,r),1);b=b+sum(FAIL{e}(:,:,r),1);n=n+size(LEN{e},1);end
 else,for w=1:numel(W{s}),e=W{s}{w}{1};i=W{s}{w}{2};l=l+sum(LEN{e}(i,:,r),1);b=b+sum(FAIL{e}(i,:,r),1);n=n+numel(i);end,end
 len=len+l/n;f=f+b/n;cost=cost+(n+ratio*b)/n;
end
v=1000*cost./len;len=len/numel(sets);f=f/numel(sets);
end

function q=pct(x,p),x=sort(x(isfinite(x)));q=NaN;if ~isempty(x),q=x(max(1,min(numel(x),ceil(p*numel(x)))));end,end

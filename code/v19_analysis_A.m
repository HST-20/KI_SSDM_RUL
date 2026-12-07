function O=v19_analysis_A(action,varargin)
% Family A of the KI-SSDM v19 plan (Study A, synthetic benchmark).
%   O=v19_analysis_A('hypotheses',T)         fixed-sequence tests A1-A6 on a metrics table
%   O=v19_analysis_A('power',Tpilot,Tv185)   fleet counts from the variance pilot (plan, "Pilot rule")
%   O=v19_analysis_A('gate',Tpilot,Tv185)    chance that A1 and A6 pass, by fleet counts and weighting
%   T=v19_analysis_A('load',file)            Results.mat of v19_benchmark, or Benchmark_metrics.csv of v18.5
%   v19_analysis_A('selftest')
% Outcome: per-fleet log ratio R = log(MAE comparator / MAE KI-SSDM), TEST
% units, planned duty; positive favours KI-SSDM. A non-finite fleet MAE counts
% as 1600 h (the forecast horizon), for every method. Hypotheses that pool
% several scenarios (A1, A5) use the mean of the scenario means, so that the
% estimand does not depend on the fleet counts set for other hypotheses; the
% limits use the Welch-Satterthwaite degrees of freedom. With one scenario this
% is the one-sample t test. Two-sided 95% limits; hypothesis k is tested only if
% every earlier one was supported. Fleet-weighted results are a sensitivity
% analysis.
switch action
 case 'load',O=loadTable(varargin{1});
 case 'hypotheses',O=hypotheses(varargin{1});
 case 'power',O=samplesize(varargin{1},varargin{2});
 case 'gate',O=gate(varargin{1},varargin{2});
 case 'selftest',O=selftest();
 otherwise,error('v19A:action','Unknown action %s',action);
end
end

function T=loadTable(file)
if endsWith(file,'.csv')
 T=readtable(file,'TextType','char','Delimiter',',');
 p=regexp(T.evidence,'^SYNTHETIC:(\w+):rep(\d+)$','tokens','once');
 T.law=cellfun(@(q)q{1},p,'UniformOutput',false);T.replicate=cellfun(@(q)str2double(q{2}),p);
else
 S=load(file,'R');T=S.R.metrics;P=S.R.parameters;
 % Plan, "Sensitivity analyses": a fleet is excluded if ANY KI-SSDM candidate fit
 % (physics, estimated exponent, competing clocks) has not converged.
 [g,L,r]=findgroups(P.law,P.replicate);ok=splitapply(@all,logical(P.converged),g);
 [found,j]=ismember(strcat(T.law,'#',string(T.replicate)),strcat(L,'#',string(r)));assert(all(found),'v19A:parameters','Fleet without fitted parameters');
 z=strcmp(T.method,'PI_DSSDM');T.estimationEligible(z)=ok(j(z));
end
end

function L=laws()
L=struct('S1','fatigue_matched','S2','fatigue_discrepancy','S3','fatigue_emission_mismatch','S4','fatigue_combined_mismatch', ...
 'S5','fatigue_weak_gap','S6','fatigue_load_exponent','S7','mech_wear_preload','S8','mech_thermal_transient');
end

function [x,d,K]=ratio(T,scenarios,comparator,policy)
% Per-fleet log ratio x and MAE difference d (h), sorted by scenario and fleet.
if nargin<4,policy='planned';end
L=laws();x=[];d=[];K=table();
for s=scenarios
 z=strcmp(T.law,L.(s{1})) & strcmp(T.policy,policy);A=T(z & strcmp(T.method,'PI_DSSDM'),:);B=T(z & strcmp(T.method,comparator),:);
 A=sortrows(A,'replicate');B=sortrows(B,'replicate');assert(isequal(A.replicate,B.replicate) && numel(unique(A.replicate))==height(A),'v19A:pairing','%s: unpaired fleets',s{1});
 a=cap(A.MAE_h);b=cap(B.MAE_h);x=[x;log(b./a)];d=[d;b-a];e=true(height(A),1);if ismember('estimationEligible',A.Properties.VariableNames),e=logical(A.estimationEligible);end %#ok<AGROW>
 K=[K;table(repmat(s,height(A),1),A.replicate,a,b,e,'VariableNames',{'scenario','replicate','MAE_KI','MAE_comparator','eligible'})]; %#ok<AGROW>
end
end

function y=cap(y),y(~isfinite(y))=1600;end

function S=spec()
% id, scenarios, comparators, claim ('sup' or 'noninf'), in test order.
S={'A1',{'S1','S2','S3','S4','S5','S6'},{'Physics_SSM','Physics_FreeExponent'},'noninf';
   'A2',{'S7'},{'Physics_FreeExponent'},'sup';
   'A3',{'S8'},{'Physics_FreeExponent'},'sup';
   'A4',{'S6'},{'Physics_SSM'},'sup';
   'A5',{'S7','S8'},{'Gamma_RE_Duty'},'sup';
   'A6',{'S6'},{'Physics_FreeExponent'},'noninf'};
end

function O=hypotheses(T)
S=spec();rows=cell(0,17);gate=true;margin=log(1.05);
for h=1:size(S,1)
 ok=true;out=cell(0,17);
 for c=S{h,3}
  if ~any(strcmp(T.method,c{1})),out(end+1,:)={S{h,1},strjoin(S{h,2},'+'),c{1},S{h,4},0,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,false,''};ok=false;continue;end %#ok<AGROW>
  [x,d,K]=ratio(T,S{h,2},c{1});g=K.scenario;[m,lo,hi,p]=balanced(x,g);pw=signrankp(x);[xp,~,Kp]=ratio(T,S{h,2},c{1},'probabilistic');
  if strcmp(S{h,4},'sup'),pass=m>0 && p<.05;pv=p;else,pass=lo>-margin;[~,~,~,pv]=balanced(x+margin,g);if m+margin<=0,pv=1;end,end
  ok=ok && pass;e=K.eligible;[lf,~,~]=tci(x);
  out(end+1,:)={S{h,1},strjoin(S{h,2},'+'),c{1},S{h,4},numel(x),m,lo,hi,pv,balanced(d,g),pw,balanced(xp,Kp.scenario),balanced(x(e),g(e)),mean(x),lf,pass,''}; %#ok<AGROW>
 end
 if ~gate,status='not tested';elseif ok,status='supported';else,status='not demonstrated';end
 out(:,17)={status};rows=[rows;out];gate=gate && ok; %#ok<AGROW>
end
O=cell2table(rows,'VariableNames',{'hypothesis','scenarios','comparator','claim','fleets','meanR','lower95','upper95','p','meanGain_h', ...
 'signedRank_p','meanR_probabilistic','meanR_eligibleOnly','meanR_fleetWeighted','lower95_fleetWeighted','criterionMet','status'});
end

function O=samplesize(P,V)
% Plan, "Pilot rule": sigma = pilot SD of R, not below the v18.5 value; Delta =
% 75% of the v18.5 effect for A2-A4 and 75% of the pilot effect for A5 and A6
% (A6: distance to the non-inferiority margin); n = ((z.975+z.90) sigma/Delta)^2
% + 2, at least 10; above 60 the hypothesis runs with 60 and moves last.
S=spec();rows=cell(0,11);q=sqrt(2)*(erfinv(.95)+erfinv(.8));
for h=2:6
 c=S{h,3}{1};xp=ratio(P,S{h,2},c);sp=std(xp);mv=NaN;sv=0;hasV=any(strcmp(V.method,c));
 if hasV,xv=ratio(V,S{h,2},c);mv=mean(xv);sv=std(xv);end
 if h<=4,D=.75*mv;from='v18.5';elseif h==5,D=.75*mean(xp);from='pilot';else,D=.75*(mean(xp)+log(1.05));from='pilot, distance to margin';end
 sigma=max(sp,sv);n=Inf;if D>0,n=ceil((q*sigma/D)^2+2);end
 use=min(60,max(10,n));note='';if n>60,note='exceeds 60: run 60 and move to the end of the family';end
 rows(end+1,:)={S{h,1},strjoin(S{h,2},'+'),c,numel(xp),mean(xp),sp,mv,sv,D,n,[num2str(use) ' (' from ') ' note]}; %#ok<AGROW>
end
O=cell2table(rows,'VariableNames',{'hypothesis','scenarios','comparator','pilotFleets','pilotMeanR','pilotSD','v185MeanR','v185SD','assumedDelta','nFormula','nUsed'});
end

function O=gate(P,V)
% Chance that A1 (both comparators) and A6 meet their criteria, by resampling
% fleet values of R: S6 from the pilot and v18.5 together, S1-S5 from the 25
% v18.5 fleets (their five distributions are alike, and five fleets each are
% too few to resample separately). 20000 simulated studies per row.
old=rng(7,'twister');cleanup=onCleanup(@()rng(old)); %#ok<NASGU>
cmp={'Physics_SSM','Physics_FreeExponent'};q=cell(1,2);w=cell(1,2);
for k=1:2,q{k}=ratio(V,{'S1','S2','S3','S4','S5'},cmp{k});w{k}=[ratio(P,{'S6'},cmp{k});ratio(V,{'S6'},cmp{k})];end
rows=zeros(0,5);B=20000;margin=log(1.05);
for n=[5 10],for n6=[10 13 60]
 ok=false(B,3);g=[repelem(1:5,n) 6*ones(1,n6)]';
 for b=1:B
  i=randi(numel(q{1}),5*n,1);j=randi(numel(w{1}),n6,1);f=true;u=true; % one fleet index for both comparators
  for k=1:2,x=[q{k}(i);w{k}(j)];f=f && tci(x)>-margin;[~,lo]=balanced(x,g);u=u && lo>-margin;end
  ok(b,:)=[f u tci(w{2}(j))>-margin];
 end
 rows(end+1,:)=[n n6 mean(ok)]; %#ok<AGROW>
end,end
O=array2table(rows,'VariableNames',{'fleetsS1toS5each','fleetsS6','passA1_fleetWeighted','passA1_scenarioBalanced','passA6'});
end

function [m,lo,hi,p]=balanced(x,g)
% Mean of the scenario means with Welch-Satterthwaite limits; g = scenario of
% each fleet. One scenario: the one-sample t interval.
[~,~,j]=unique(g);k=max(j);if isempty(x),k=0;end
mu=zeros(k,1);v=zeros(k,1);n=zeros(k,1);for i=1:k,y=x(j==i);n(i)=numel(y);mu(i)=mean(y);v(i)=var(y)/n(i);end
m=mean(mu);lo=NaN;hi=NaN;p=NaN;if k==0 || any(n<2),return;end
se=sqrt(sum(v))/k;if se==0,lo=m;hi=m;p=double(m==0);return;end
f=sum(v)^2/sum(v.^2./(n-1));t=sqrt(f*(1/betaincinv(.05,f/2,.5)-1));lo=m-t*se;hi=m+t*se;p=betainc(f/(f+(m/se)^2),f/2,.5);
end

function [lo,hi,p]=tci(x)
n=numel(x);lo=NaN;hi=NaN;p=NaN;if n<2,return;end
v=n-1;s=std(x)/sqrt(n);t=sqrt(v*(1/betaincinv(.05,v/2,.5)-1));lo=mean(x)-t*s;hi=mean(x)+t*s;
if s>0,r=mean(x)/s;p=betainc(v/(v+r^2),v/2,.5);else,p=double(mean(x)==0);end
end

function p=signrankp(x)
% Exact two-sided Wilcoxon signed-rank p-value (midranks doubled to integers).
x=x(abs(x)>1e-12);n=numel(x);p=1;if n==0,return;end
[~,o]=sort(abs(x));r=zeros(n,1);a=abs(x(o));i=1;
while i<=n,j=i;while j<n && a(j+1)-a(i)<1e-12,j=j+1;end,r(o(i:j))=i+j;i=j+1;end
f=1;for k=1:n,g=zeros(1,numel(f)+r(k));g(1:numel(f))=f/2;g(r(k)+1:end)=g(r(k)+1:end)+f/2;f=g;end
w=sum(r(x>0));tot=sum(r);m=min(w,tot-w);p=min(1,2*sum(f(1:m+1)));
end

function O=selftest()
% Known answers: t interval and signed-rank against textbook values, the
% fixed sequence, the margin rule and the sample-size formula.
x=[.1;.2;.3;.4;.5];[lo,hi,p]=tci(x);assert(abs(lo-(.3-2.776445*std(x)/sqrt(5)))<1e-5 && abs(hi-(.3+2.776445*std(x)/sqrt(5)))<1e-5 && abs(p-.013)<2e-3);
assert(abs(signrankp(x)-2/32)<1e-12 && abs(signrankp([1;-1])-1)<1e-12);
[m1,l1,h1,p1]=balanced(x,ones(5,1));assert(max(abs([m1 l1 h1 p1]-[mean(x) lo hi p]))<1e-10); % one scenario: the t test
y=[1;2;3;4;10;14];g=[1;1;1;1;2;2];[m2,l2,h2]=balanced(y,g);v2=[var(y(1:4))/4 var(y(5:6))/2];f2=sum(v2)^2/(v2(1)^2/3+v2(2)^2);
assert(abs(m2-(2.5+12)/2)<1e-12 && abs(l2+h2-2*m2)<1e-10 && abs(betainc(f2/(f2+((h2-m2)/(sqrt(sum(v2))/2))^2),f2/2,.5)-.05)<1e-8,'v19A:test','Scenario-balanced mean');
L=laws();f=fieldnames(L);T=table();rng(1);
m={'PI_DSSDM','Physics_SSM','Physics_FreeExponent','Gamma_RE_Duty'};gain=[0 0 0 0;0 .01 .01 .2;0 .01 .01 .2;0 .01 .01 .2;0 .01 .01 .2;0 .01 .01 .2;0 .3 .01 .3;0 .4 .4 .4;0 .3 .0 .3];
for s=1:8,for r=1:12,base=20*exp(.1*randn);for k=1:4,for pol={'planned','probabilistic'}
 T=[T;table({L.(f{s})},r,m(k),pol,base*exp(gain(s+1,k)+.01*randn*(k>1)),true,'VariableNames',{'law','replicate','method','policy','MAE_h','estimationEligible'})];end,end,end,end %#ok<AGROW>
O=hypotheses(T);g=@(h)O.status(strcmp(O.hypothesis,h));
assert(all(strcmp(g('A1'),'supported')) && strcmp(g('A2'),'supported') && strcmp(g('A3'),'not demonstrated') && strcmp(g('A4'),'not tested') && strcmp(g('A6'),'not tested') && ...
 abs(O.meanR(strcmp(O.hypothesis,'A2'))-.4)<.02,'v19A:test','Fixed sequence');
T2=T;T2.MAE_h(strcmp(T2.method,'PI_DSSDM') & strcmp(T2.law,L.S7) & T2.replicate==1)=Inf;O2=hypotheses(T2);assert(isfinite(O2.meanR(strcmp(O2.hypothesis,'A2'))));
P=samplesize(T,T);k=strcmp(P.hypothesis,'A2');assert(abs(P.nFormula(k)-ceil((3.2415*P.v185SD(k)/P.assumedDelta(k))^2+2))<=1 && startsWith(P.nUsed{k},'10'));
fprintf('v19_analysis_A self-test passed.\n');
end

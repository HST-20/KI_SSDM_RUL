function O=v19_analysis_C(action,varargin)
% Family C of the KI-SSDM v19 plan (Study C, censored and few-failure training).
%   S=v19_analysis_C('load',runDir)              read all finished cells of a run
%   S=v19_analysis_C('load',runDir,true)         the same, but allow several code versions (pilot only)
%   O=v19_analysis_C('hypotheses',S)             C1 and C2 in fixed sequence
%   O=v19_analysis_C('curves',S)                 MAE, coverage and width against the observed failures
%   O=v19_analysis_C('contrasts',S)              KI-SSDM against every other method, per cell (descriptive)
%   O=v19_analysis_C('selection',S)              which model KI-SSDM used, and convergence
%   O=v19_analysis_C('catalogue',S)              fitted fatigue rate against the catalogue error
%   O=v19_analysis_C('sensitivity',S,{X1,..},{'name1',..})  C statistics under other catalogues, on the same fleets
%   v19_analysis_C('report',runDir,outDir,mixed) write all tables of one run as CSV
%   v19_analysis_C('selftest')
% Outcome: per-fleet log ratio R = log(MAE comparator / MAE KI-SSDM), TEST
% units, planned duty; positive favours KI-SSDM. A non-finite fleet MAE counts
% as 1600 h (the forecast horizon), for every method. One-sample t tests with
% two-sided 95% limits; C2 is tested only if C1 was supported. Everything else is
% descriptive and its intervals are unadjusted.
switch action
 case 'load',O=loadRun(varargin{:});
 case 'hypotheses',O=hypotheses(varargin{1});
 case 'curves',O=curves(varargin{1});
 case 'contrasts',O=contrasts(varargin{1});
 case 'selection',O=selection(varargin{1});
 case 'catalogue',O=catalogue(varargin{1});
 case 'sensitivity',O=sensitivity(varargin{:});
 case 'report',O=report(varargin{:});
 case 'selftest',O=selftest();
 otherwise,error('v19C:action','Unknown action %s',action);
end
end

function S=loadRun(runDir,mixed)
if nargin<2,mixed=false;end
q=dir(fullfile(runDir,'cells','*','cell_result.mat'));assert(~isempty(q),'v19C:load','No finished cell in %s',runDir);
d=dir(fullfile(runDir,'cells'));open=sum([d.isdir] & ~startsWith({d.name},'.'))-numel(q);assert(open==0,'v19C:load','%d cells are not finished',open);
S=struct('metrics',table(),'selection',table(),'parameters',table(),'rating',table());sha=cell(numel(q),1);seed=zeros(numel(q),1);
for i=1:numel(q)
 L=load(fullfile(q(i).folder,q(i).name),'E');E=L.E;k=regexp(q(i).folder,'(\w+)_rep(\d+)_fail(\d+)$','tokens','once');sha{i}=E.sourceSHA256;seed(i)=E.seed;
 a=@(T)[T table(repmat(k(1),height(T),1),repmat(str2double(k{2}),height(T),1),repmat(str2double(k{3}),height(T),1),'VariableNames',{'law','replicate','failures'})];
 for f=fieldnames(S)',S.(f{1})=[S.(f{1});a(E.(f{1}))];end
end
assert(isscalar(unique(seed)),'v19C:load','Cells with different seeds');
assert(mixed || isscalar(unique(sha)),'v19C:load','Cells computed with %d code versions',numel(unique(sha)));
S.sourceSHA256=unique(sha);
end

function [x,K]=ratio(S,law,failures,comparator,policy)
% Per-fleet log ratio, sorted by fleet; K holds the two MAEs and whether every
% KI-SSDM candidate fit of the fleet converged.
if nargin<5,policy='planned';end
T=S.metrics;z=strcmp(T.law,law) & T.failures==failures & strcmp(T.policy,policy);
A=sortrows(T(z & strcmp(T.method,'PI_DSSDM'),:),'replicate');B=sortrows(T(z & strcmp(T.method,comparator),:),'replicate');
assert(isequal(A.replicate,B.replicate) && numel(unique(A.replicate))==height(A),'v19C:pairing','%s, %d failures: unpaired fleets',law,failures);
a=cap(A.MAE_h);b=cap(B.MAE_h);x=log(b./a);P=S.parameters;P=P(strcmp(P.law,law) & P.failures==failures,:);
e=arrayfun(@(r)all(P.converged(P.replicate==r)),A.replicate);K=table(A.replicate,a,b,e,'VariableNames',{'replicate','MAE_KI','MAE_comparator','converged'});
end

function y=cap(y),y(~isfinite(y))=1600;end

function O=hypotheses(S)
spec={'C1',3;'C2',0};rows=cell(0,15);gate=true;
for h=1:2
 [x,K]=ratio(S,'fatigue_matched',spec{h,2},'Rating_Only');[lo,hi,p]=tci(x);ok=mean(x)>0 && p<.05;
 if ~gate,status='not tested';elseif ok,status='supported';else,status='not demonstrated';end
 xp=ratio(S,'fatigue_matched',spec{h,2},'Rating_Only','probabilistic');e=K.converged;
 rows(end+1,:)={spec{h,1},spec{h,2},'Rating_Only',numel(x),mean(x),lo,hi,p,mean(K.MAE_comparator-K.MAE_KI),signrankp(x),mean(xp),mean(x(e)),sum(e),ok,status}; %#ok<AGROW>
 gate=gate && ok;
end
O=cell2table(rows,'VariableNames',{'hypothesis','failures','comparator','fleets','meanR','lower95','upper95','p','meanGain_h','signedRank_p', ...
 'meanR_probabilistic','meanR_convergedOnly','convergedFleets','criterionMet','status'});
end

function O=curves(S)
% Mean over fleets with a t interval, per law, method, duty policy and failure
% count, plus the ratio of geometric-mean MAE to the cell with most failures.
T=S.metrics;T.MAE_h=cap(T.MAE_h);top=max(T.failures);rows=cell(0,16);
for l=unique(T.law)',for p=unique(T.policy)',for m=unique(T.method,'stable')',for k=sort(unique(T.failures),'descend')'
 z=strcmp(T.law,l{1}) & strcmp(T.policy,p{1}) & strcmp(T.method,m{1});A=sortrows(T(z & T.failures==k,:),'replicate');B=sortrows(T(z & T.failures==top,:),'replicate');
 if all(A.evaluatedRows==0),continue;end % a method that cannot be fitted (Weibull below 3 failures)
 assert(isequal(A.replicate,B.replicate),'v19C:pairing','Unpaired censoring levels');
 [lo,hi]=tci(A.MAE_h);d=log(A.MAE_h./B.MAE_h);[dl,dh]=tci(d);[cl,ch]=tci(A.coverage);
 rows(end+1,:)={l{1},p{1},m{1},k,height(A),mean(A.MAE_h),lo,hi,exp(mean(d)),exp(dl),exp(dh),mean(A.coverage),cl,ch,mean(A.rawCoverage),mean(A.meanWidth_h)}; %#ok<AGROW>
end,end,end,end
O=cell2table(rows,'VariableNames',{'law','policy','method','failures','fleets','MAE_h','MAE_lower95','MAE_upper95','ratioToMostFailures','ratio_lower95','ratio_upper95', ...
 'coverage','coverage_lower95','coverage_upper95','coverageBeforeCalibration','bandWidth_h'});
end

function O=contrasts(S)
T=S.metrics;rows=cell(0,10);
for l=unique(T.law)',for k=sort(unique(T.failures),'descend')',for m=setdiff(unique(T.method,'stable'),'PI_DSSDM','stable')'
 z=strcmp(T.law,l{1}) & T.failures==k & strcmp(T.method,m{1}) & strcmp(T.policy,'planned');if all(T.evaluatedRows(z)==0),continue;end
 [x,K]=ratio(S,l{1},k,m{1});[lo,hi]=tci(x);
 rows(end+1,:)={l{1},k,m{1},numel(x),mean(x),lo,hi,sum(x>0),mean(K.MAE_comparator-K.MAE_KI),sum(K.converged)}; %#ok<AGROW>
end,end,end
O=cell2table(rows,'VariableNames',{'law','failures','comparator','fleets','meanR','lower95','upper95','fleetsWhereKIisBetter','meanGain_h','convergedFleets'});
end

function O=selection(S)
T=S.selection;T=T(logical(T.selected) & strcmp(T.policy,'planned'),:);P=S.parameters;rows=cell(0,9);
for l=unique(T.law)',for k=sort(unique(T.failures),'descend')'
 z=strcmp(T.law,l{1}) & T.failures==k;n=numel(unique(T.replicate(z)));assert(sum(z)==n,'v19C:selection','One selected model per fleet expected');
 w=strcmp(P.law,l{1}) & P.failures==k;c=@(f)sum(P.converged(w & strcmp(P.fit,f)));
 rows(end+1,:)={l{1},k,n,sum(strcmp(T.family(z),'physics')),sum(strcmp(T.family(z),'physics_free')),sum(strcmp(T.family(z),'competing')),c('physics'),c('physics_free'),c('competing')}; %#ok<AGROW>
end,end
O=cell2table(rows,'VariableNames',{'law','failures','fleets','usedPhysics','usedFreeExponent','usedCompetingClocks','convergedPhysics','convergedFreeExponent','convergedCompeting'});
end

function O=catalogue(S)
% Does the fitted fatigue rate (fixed-exponent physics) follow the catalogue?
P=S.parameters;P=P(strcmp(P.fit,'physics'),:);R=S.rating;rows=cell(0,7);
for l=unique(P.law)',for k=sort(unique(P.failures),'descend')'
 a=sortrows(P(strcmp(P.law,l{1}) & P.failures==k,:),'replicate');b=sortrows(R(strcmp(R.law,l{1}) & R.failures==k,:),'replicate');assert(isequal(a.replicate,b.replicate));
 e=b.catalogueLogError;r=NaN;if std(e)>0,q=corrcoef(a.logRateError,e);r=q(1,2);end
 rows(end+1,:)={l{1},k,height(a),sqrt(mean(e.^2)),sqrt(mean(a.logRateError.^2)),mean(a.logRateError),r}; %#ok<AGROW>
end,end
O=cell2table(rows,'VariableNames',{'law','failures','fleets','catalogueLogError_rms','fittedLogRateError_rms','fittedLogRateError_mean','correlation'});
end

function O=sensitivity(S,X,names)
% C1 and C2 statistics with other catalogues. The runs share fleets, so the main
% run is cut to the fleets of each sensitivity run. Descriptive.
rows=cell(0,10);
for i=0:numel(X)
 if i==0,Y=S;label='main catalogue (random error)';else,Y=X{i};label=names{i};end
 for k=[3 0]
  [x,K]=ratio(Y,'fatigue_matched',k,'Rating_Only');
  if i==0,keep=ismember(K.replicate,unique(X{1}.metrics.replicate));x=x(keep);K=K(keep,:);end
  [lo,hi]=tci(x);e=unique(Y.rating(strcmp(Y.rating.law,'fatigue_matched'),{'replicate','catalogueLogError'}));
  rows(end+1,:)={label,k,numel(x),mean(e.catalogueLogError(ismember(e.replicate,K.replicate))),mean(K.MAE_KI),mean(K.MAE_comparator),mean(x),lo,hi,sum(x>0)}; %#ok<AGROW>
 end
end
O=cell2table(rows,'VariableNames',{'catalogue','failures','fleets','meanCatalogueLogError','MAE_KI_h','MAE_RatingOnly_h','meanR','lower95','upper95','fleetsWhereKIisBetter'});
end

function O=report(runDir,outDir,mixed)
if nargin<3,mixed=false;end
if ~exist(outDir,'dir'),mkdir(outDir);end
S=loadRun(runDir,mixed);O=struct();
for f={'hypotheses',@hypotheses;'curves',@curves;'contrasts',@contrasts;'selection',@selection;'catalogue',@catalogue}',O.(f{1})=f{2}(S);writetable(O.(f{1}),fullfile(outDir,['StudyC_' f{1} '.csv']));end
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
% Known answers on a small constructed study.
rng(3);S=struct('metrics',table(),'parameters',table(),'selection',table(),'rating',table());gain=struct('k3',1.5,'k0',.4);
for r=1:12,for k=[24 3 0],for pol={'planned','probabilistic'},for m={'PI_DSSDM','Rating_Only','Weibull_Lifetime'}
 ki=20;if k==0,ki=80;end
 y=ki;if strcmp(m{1},'Rating_Only'),g=gain.k3;if k==0,g=gain.k0;end,y=ki*exp(g+.1*randn);elseif strcmp(m{1},'Weibull_Lifetime'),y=60;end
 n=60;if strcmp(m{1},'Weibull_Lifetime') && k==0,n=0;y=NaN;end
 S.metrics=[S.metrics;table({'fatigue_matched'},r,k,pol,m,y,n,.9,.8,100,'VariableNames',{'law','replicate','failures','policy','method','MAE_h','evaluatedRows','coverage','rawCoverage','meanWidth_h'})]; %#ok<AGROW>
end,end
for f={'physics','physics_free','competing'},S.parameters=[S.parameters;table({'fatigue_matched'},r,k,f,.1*r,~(r==1 && strcmp(f{1},'competing')),'VariableNames',{'law','replicate','failures','fit','logRateError','converged'})]; %#ok<AGROW>
 S.selection=[S.selection;table({'fatigue_matched'},r,k,{'planned'},f,strcmp(f{1},'physics'),'VariableNames',{'law','replicate','failures','policy','family','selected'})];end %#ok<AGROW>
S.rating=[S.rating;table({'fatigue_matched'},r,k,.2*r,'VariableNames',{'law','replicate','failures','catalogueLogError'})]; %#ok<AGROW>
end,end
H=hypotheses(S);assert(all(strcmp(H.status,'supported')) && abs(H.meanR(1)-1.5)<.1 && abs(H.meanR(2)-.4)<.1 && all(H.convergedFleets==11),'v19C:test','Hypotheses');
x=[.1;.2;.3;.4;.5];[lo,~,p]=tci(x);assert(abs(lo-(.3-2.776445*std(x)/sqrt(5)))<1e-5 && abs(p-.013)<2e-3 && abs(signrankp(x)-2/32)<1e-12);
S2=S;z=strcmp(S2.metrics.method,'PI_DSSDM') & S2.metrics.failures==3;S2.metrics.MAE_h(z)=5000;S2.metrics.MAE_h(z & S2.metrics.replicate==2)=NaN;H2=hypotheses(S2);
assert(strcmp(H2.status{1},'not demonstrated') && strcmp(H2.status{2},'not tested') && H2.fleets(1)==12 && H2.criterionMet(2),'v19C:test','Fixed sequence');
C=curves(S);q=strcmp(C.method,'PI_DSSDM') & strcmp(C.policy,'planned');assert(isequal(C.failures(q),[24;3;0]) && max(abs(C.ratioToMostFailures(q)-[1;1;4]))<1e-9 && ~any(strcmp(C.method,'Weibull_Lifetime') & C.failures==0),'v19C:test','Curves');
D=contrasts(S);assert(height(D)==5 && all(D.fleetsWhereKIisBetter(strcmp(D.comparator,'Rating_Only') & D.failures==3)==12),'v19C:test','Contrasts');
L=selection(S);assert(all(L.usedPhysics==12) && all(L.convergedCompeting==11),'v19C:test','Selection');
G=catalogue(S);assert(max(abs(G.correlation-1))<1e-9,'v19C:test','Catalogue');
X=S;for f=fieldnames(X)',X.(f{1})=X.(f{1})(X.(f{1}).replicate<=5,:);end
N=sensitivity(S,{X},{'same'});assert(isequal(N.fleets,5*ones(4,1)) && max(abs(N.meanR(1:2)-N.meanR(3:4)))<1e-12,'v19C:test','Sensitivity');
O=true;fprintf('v19_analysis_C self-test passed.\n');
end

function ok=verify_hypotheses()
%VERIFY_HYPOTHESES Recompute the eight hypotheses from the individual forecasts.
% Independent of the analysis code of the study: it reads only the forecast
% tables (outputs/benchmark, outputs/censoring), computes the test MAE of every
% fleet and tests the hypotheses as defined in the paper (Section 5.5). The
% result is compared with the tables of the confirmatory analysis
% (outputs/analysis). Run time: below one minute.
here=fileparts(mfilename('fullpath'));o=fullfile(fileparts(here),'outputs');unpack_forecasts(o);
A=fleets(fullfile(o,'benchmark','forecasts_benchmark.csv'),false);C=fleets(fullfile(o,'censoring','forecasts_censoring.csv'),true);
fat="S"+(1:6);
Q={'A1',fat,"Physics SSM",'NI';'A1',fat,"Physics FreeExponent",'NI';'A2',"S7","Physics FreeExponent",'Sup.';'A3',"S8","Physics FreeExponent",'Sup.'; ...
   'A4',"S6","Physics SSM",'Sup.';'A5',["S7" "S8"],"Gamma RE-duty",'Sup.';'A6',"S6","Physics FreeExponent",'NI'};
E=readtable(fullfile(o,'analysis','FamilyA_hypotheses.csv'),'TextType','string','Delimiter',',');ok=true;
fprintf('%-4s%-12s%-22s%6s%8s%20s%11s  %-10s%s\n','','Scenarios','Comparator','Fleets','Ratio','95% CI','p','Supported','Agrees with the analysis');
for i=1:size(Q,1)
 [x,g]=ratios(A,Q{i,2},Q{i,3});[m,lo,hi,p]=test(x,g,Q{i,4});ok=line_(Q(i,:),x,m,lo,hi,p,[E.meanR(i) E.lower95(i) E.upper95(i) E.p(i)]) && ok;
end
E=readtable(fullfile(o,'analysis','FamilyC_hypotheses.csv'),'TextType','string','Delimiter',',');nf=[3 0];
for i=1:2
 [x,g]=ratios(C(C.failures==nf(i),:),"S1","Rating only");[m,lo,hi,p]=test(x,g,'Sup.');ok=line_({sprintf('C%d',i),"S1","Rating only",'Sup.'},x,m,lo,hi,p,[E.meanR(i) E.lower95(i) E.upper95(i) E.p(i)]) && ok;
end
if ok,fprintf('All hypotheses are reproduced from the individual forecasts.\n');else,error('At least one value differs from the confirmatory analysis.');end
end

function M=fleets(f,cens) % test MAE of every fleet and method under planned duty
T=readtable(f,'TextType','string','Delimiter',',');T=T(T.duty=="planned",:);e=abs(T.median_RUL_h-T.true_RUL_h);e(~T.available | ~isfinite(e))=1600; % rule of the plan for a missing forecast
if ~cens,T.observed_training_failures=24*ones(height(T),1);end
[k,s,r,n,m]=findgroups(T.scenario,T.fleet,T.observed_training_failures,T.method);M=table(s,r,n,m,splitapply(@mean,e,k),'VariableNames',{'scenario','fleet','failures','method','MAE'});
end

function [x,g]=ratios(M,scen,comp) % log error ratio comparator / KI-SSDM per fleet
x=[];g=[];
for s=scen
 a=sortrows(M(M.scenario==s & M.method=="KI-SSDM",:),'fleet');b=sortrows(M(M.scenario==s & M.method==comp,:),'fleet');assert(height(a)>1 && isequal(a.fleet,b.fleet));
 x=[x;log(b.MAE./a.MAE)];g=[g;repmat(double(extractAfter(s,1)),height(a),1)]; %#ok<AGROW>
end
end

function [m,lo,hi,p]=test(x,g,kind) % scenarios weighted equally, Welch-Satterthwaite degrees of freedom
u=unique(g);k=numel(u);mu=zeros(k,1);w=mu;n=mu;for j=1:k,y=x(g==u(j));n(j)=numel(y);mu(j)=mean(y);w(j)=var(y)/n(j);end
m=mean(mu);se=sqrt(sum(w))/k;df=sum(w)^2/sum(w.^2./(n-1));lo=m-tinv(.975,df)*se;hi=m+tinv(.975,df)*se;
if strcmp(kind,'NI'),p=min(1,2*tcdf((m+log(1.05))/se,df,'upper'));else,p=2*tcdf(abs(m)/se,df,'upper');end
end

function ok=line_(q,x,m,lo,hi,p,e)
if strcmp(q{4},'NI'),sup=exp(-lo)<1.05;else,sup=m>0 && p<.05;end
ok=max(abs([m lo hi]-e(1:3)))<1e-6 && abs(p/e(4)-1)<1e-3;s=q{2};if numel(s)>1,s=s(1)+"-"+s(end);end
yn={'no','yes'};fprintf('%-4s%-12s%-22s%6d%8.3f%20s%11.2g  %-10s%s\n',q{1},s,q{3},numel(x),exp(-m),sprintf('[%.3f, %.3f]',exp(-hi),exp(-lo)),p,yn{sup+1},yn{ok+1});
end

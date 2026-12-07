function check_theory(which)
%CHECK_THEORY Numerical checks of the formal results of the paper (descriptive,
% made after the confirmatory analysis; nothing is refitted or tuned).
%   'coherence'  the failed-unit density is minus the time derivative of the
%                censored-unit integral (Proposition 1)
%   'scale'      log-likelihood of a training set along the damage-scale
%                direction, with 0, 3 and 24 observed failures (Propositions 2, 3)
%   'exposure'   how nearly proportional the two exposures are (Proposition 4)
%   'oracle'     accuracy of the forecast that knows the true fleet parameters,
%                for every S1 and S6 fleet of the benchmark
%   'recovery'   fitted against true fleet parameters, S1 law (24 failures, censoring
%                study) and S6 (benchmark)
%   'simulators' the equations printed in the paper against units of the simulators
% Output: cache folder. Everything uses the evaluated code and its saved fits;
% all checks except 'simulators' need the complete run folders.
if nargin<1 || isempty(which),which={'coherence','scale','exposure','oracle','recovery','simulators'};end
which=cellstr(which);P=results_paths();[d,cl]=evaluated_code(P); %#ok<ASGLU>
for k=1:numel(which),t=tic;feval(['do_' which{k}],P);fprintf('%s: %.0f s\n',which{k},toc(t));end
end

function c=configA(P)
persistent C
if isempty(C),S=load(fullfile(P.cache,'config_benchmark.mat'),'c');C=S.c;end % configuration of the confirmatory benchmark
c=C;
end

% ------------------------------------------------------------------ coherence
function do_coherence(P)
% G(t) = int_{S(t)} p_f p_w p(y | eta) d eta with the telemetry y held fixed;
% compare -dG/dt at the failure time with the sum over the two causes.
c=configA(P);E=load(fullfile(P.runA,'fleets','mech_wear_preload_rep04','fleet_result.mat'),'E');E=E.E;X=E.models{1}.policyModels.planned.competing;
units=KI_states_copy({'generate_fleet',c,'mech_wear_preload',c.seed+400000+1009*7});worst=0;n=0;
for i=E.ids.train(1:6)
 U=units(i);U.inspection=nan(size(U.t));T=U.failureTime;[ef,rf]=KI_states_copy({'v184_exposure',U.t,U.u,X.kf,X.pf,X.bf});[ew,rw]=KI_states_copy({'v184_exposure',U.t,U.u,X.kw,X.pw,X.bw});
 nll=@(a,b)nllgrid(X,U,c,ef,ew,a,b);lp=@(e,s)KI_states_copy({'v184_logprior',e,s,c});rF=rf(end-1);rW=rw(end-1);EF=ef(end);EW=ew(end);ref=min(nll(linspace(-1,1,41),linspace(-1,1,41)),[],'all');
 G=@(dt)integral2(@(a,b)exp(reshape(lp(a(:)',X.sf)+lp(b(:)',X.sw)-(npair(nll,a,b)-ref),size(a))),-2,min(2,-log(EF+rF*dt)),-2,min(2,-log(EW+rW*dt)),'RelTol',1e-9,'AbsTol',0);
 h=.02;num=-(G(h)-G(-h))/(2*h);
 a=-log(EF);b=-log(EW);cf=0;cw=0;
 if abs(a)<2,cf=exp(lp(a,X.sf))*rF/EF*integral(@(y)exp(lp(y(:)',X.sw)-(npair(nll,a*ones(size(y)),y)-ref)),-2,min(2,b),'RelTol',1e-10,'AbsTol',0);end
 if abs(b)<2,cw=exp(lp(b,X.sw))*rW/EW*integral(@(x)exp(lp(x(:)',X.sf)-(npair(nll,x,b*ones(size(x)))-ref)),-2,min(2,a),'RelTol',1e-10,'AbsTol',0);end
 e=abs(num/(cf+cw)-1);worst=max(worst,e);n=n+1;fprintf('  unit %s: -dG/dt %.8g, sum over causes %.8g, relative difference %.1e (wear share %.3f)\n',U.id,num,cf+cw,e,cw/(cf+cw));
end
fprintf('  coherence: %d units, largest relative difference %.1e\n',n,worst);
end

function v=nllgrid(X,U,c,ef,ew,a,b),[A,B]=ndgrid(a,b);v=reshape(KI_states_copy({'v184_kalman',X,U,ef*exp(A(:)'),ew*exp(B(:)'),c}),size(A));end
function v=npair(nll,a,b) % negative log-likelihood at paired points
f=functions(nll);w=f.workspace{1};v=KI_states_copy({'v184_kalman',w.X,w.U,w.ef*exp(a(:)'),w.ew*exp(b(:)'),w.c});v=reshape(v,1,[]);
end

% ---------------------------------------------------------------------- scale
function do_scale(P)
% Single-clock fatigue model, S1 law. For a training set the fleet rate is moved
% along log k while the emission is profiled; every other parameter stays at its
% fitted value. Reported: telemetry and event terms without priors, the rate
% prior, and the ridge of the emission coefficients.
c0=configC(P);law='fatigue_matched';rows=cell(0,7);grid=linspace(-1.2,1.2,97);
for rep=1:5
 seed=c0.seed+100000*rep+1009;units=KI_states_copy({'generate_fleet',c0,law,seed});[c,rt]=KI_states_copy({'v19_fleet_rating',c0,law,seed});
 rng(mod(c.seed+rep*19001+4177,2^32-1),'twister');ids=KI_states_copy({'split_units',numel(units),c});full=KI_states_copy({'strip_truth',units(ids.train)});
 for k=[24 3 0]
  train=KI_states_copy({'v19_censor_train',full,k,c,seed+77});S=load(fullfile(P.runs,'v19_confirm_C','cells',sprintf('%s_rep%02d_fail%02d',law,rep,k),'cell_result.mat'),'E');M=S.E.models{2};
  for g=[log(M.k/.002) grid]
   N=M;N.k=.002*exp(g);[~,N,di]=KI_states_copy({'v17_event_profile',N,train,c});ll=-di.rawMarginalNLL;if ~isfinite(ll),ll=-Inf;end
   w=ones(3,7);w(:,1)=1e-6;w(:,7)=c.quadraticEmissionRidgeMultiplier;w(:,3)=0;ridge=-.5*c.emissionRidge*sum(w.*N.C.^2,'all');
   rows(end+1,:)={rep,k,g,ll,ridge,-.5*((g-rt.catalogueLogError)/c.rateLogPriorSD)^2,log(M.k/.002)}; %#ok<AGROW>
  end
  fprintf('  fleet %d, %2d failures: catalogue error %+.3f, fitted log-rate error %+.3f\n',rep,k,rt.catalogueLogError,log(M.k/.002));
 end
end
T=cell2table(rows,'VariableNames',{'fleet','failures','logScale','logLikelihood','ridge','ratePrior','fittedLogScale'});writetable(T,fullfile(P.cache,'theory_scale.csv'));
end

function c=configC(P)
S=load(fullfile(P.runs,'v19_confirm_C','Results.mat'),'R');c=S.R.config;
end

% ------------------------------------------------------------------- exposure
function do_exposure(P)
% Largest relative departure from proportionality of the fatigue exposure
% int L^p v and the wear exposure int L v exp(b theta), over all duty phases and
% the times from 80 h to 600 h, for the fitted coefficients of the wear fleets
% and for the coefficient b that brings the two closest.
t=(0:8:600)';ph=linspace(0,2*pi,73);ph(end)=[];q=t>=80;b=linspace(-.6,.8,141);out=[];
for p=[3 2]
 dev=zeros(size(b));for j=1:numel(b),e=0;for f=ph,u=duty(t,f);A=cum(t,u(:,1).^p.*u(:,2));B=cum(t,u(:,1).*u(:,2).*exp(b(j)*u(:,3)));r=A(q)./B(q);e=max(e,max(r)/min(r)-1);end,dev(j)=e;end
 [m,i]=min(dev);out=[out;p b(i) m interp1(b,dev,0)]; %#ok<AGROW>
end
disp(array2table(out,'VariableNames',{'p','closestBeta','minimumDeparture','departureAtBeta0'}));
E=[];fl=readtable(fullfile(P.cache,'attribution_fleets.csv'),'TextType','string');disp(fl(1:2,:));
for s=7:8,for r=1:[19 38]*[s==7;s==8]
 S=load(fullfile(P.runA,'fleets',sprintf('%s_rep%02d',P.skey{s},r),'fleet_result.mat'),'E');M=S.E.models{1}.policyModels.planned;if ~isfield(M,'competing'),continue;end
 X=M.competing;e=0;for f=ph,u=duty(t,f);A=cum(t,u(:,1).^X.pf.*u(:,2));B=cum(t,u(:,1).*u(:,2).*exp(X.bw*u(:,3)));rr=A(q)./B(q);e=max(e,max(rr)/min(rr)-1);end
 k=fl.scenario==s & fl.fleet==r;E=[E;s r X.pf X.bw X.kf X.kw X.sf X.sw e fl.attributedWearFailures(k) double(X.C(:,8)') double(X.C(:,2)')]; %#ok<AGROW>
end,end
T=array2table(E,'VariableNames',{'scenario','fleet','p','betaW','kf','kw','sf','sw','departure','attributedWear','w1','w2','w3','f1','f2','f3'});writetable(T,fullfile(P.cache,'theory_exposure.csv'));
fprintf('  fitted wear fleets: departure median %.3f, range %.3f to %.3f; p median %.2f; betaW median %.2f\n',median(T.departure),min(T.departure),max(T.departure),median(T.p),median(T.betaW));
end

function u=duty(t,ph),u=[1+.16*sin(t/70+ph)+.08*(t>180),1+.12*cos(t/90+ph),.8*sin(t/130+ph)+.35*(t>200)];end
function e=cum(t,r),e=[0;cumsum(diff(t).*r(1:end-1))];end

% --------------------------------------------------------------------- oracle
function do_oracle(P)
% The posterior median under the TRUE fleet parameters minimises the expected
% absolute error, so its error is the best that any method can reach on these
% scenarios on average. Same test units, origins and planned duty.
c=configA(P);S=load(fullfile(P.runA,'Results.mat'),'R');PR=S.R.predictions;clear S
PR=PR(strcmp(PR.policy,'planned') & ismember(PR.method,{'PI_DSSDM','Physics_FreeExponent','Physics_SSM'}),:);rows=cell(0,8);
Ct=[.05 1 .25*c.truthBsd .10 0 .05 .10;-.03 -.1 c.truthBsd .08 0 .04 0;.02 .65 -.25*c.truthBsd .06 0 0 0];
% emission columns of the model: [1 D B log L log v theta D^2]; the simulator has log L in channels 1 and 3 and log v in channel 2
Ct(2,4:5)=[0 .08];
for s=[1 6]
 law=P.skey{s};nf=max(PR.replicate(strcmp(PR.law,law)));
 for r=1:nf
  E=load(fullfile(P.runA,'fleets',sprintf('%s_rep%02d',law,r),'fleet_result.mat'),'E');E=E.E;M=E.models{2};units=KI_states_copy({'generate_fleet',c,law,c.seed+100000*r+1009*s});
  M.k=c.truthRate;M.p=3;if s==6,M.p=c.truthAlternativeLoadExponent;end
  M.betaT=0;M.unitSD=c.truthUnitSD;M.tau=c.truthBtau;M.useB=true;M.sigmaB=1;M.standardizedB=true;M.C=Ct;M.sensorSD=.045*ones(size(M.sensorSD));
  Q=PR(strcmp(PR.law,law) & PR.replicate==r,:);
  for i=E.ids.test(:)'
   U=units(i);for o=c.originHours(c.originHours<U.failureTime)
    k=find(abs(U.t-o)<1e-9,1);H=KI_states_copy({'causal_prefix',U,k});post=KI_states_copy({'model_posterior',M,H,c});bank=KI_states_copy({'future_bank',H,'planned',[],c,1});[x,info]=KI_states_copy({'model_samples',M,H,post,bank,c});
    med=KI_states_copy({'v17_quantile',x,info,.5});z=strcmp(Q.unit,U.id) & Q.origin_h==o;g=@(m)Q.predictedRUL_h(z & strcmp(Q.method,m));rows(end+1,:)={s,r,U.id,o,U.failureTime-o,med,g('PI_DSSDM'),g('Physics_FreeExponent')}; %#ok<AGROW>
   end
  end
 end
end
T=cell2table(rows,'VariableNames',{'scenario','fleet','unit','origin_h','trueRUL_h','oracle_h','KI_h','free_h'});writetable(T,fullfile(P.cache,'theory_oracle.csv'));
for s=[1 6]
 z=T.scenario==s;[g,fl]=findgroups(T.fleet(z));m=@(v)splitapply(@mean,abs(v(z)-T.trueRUL_h(z)),g);a=m(T.oracle_h);b=m(T.KI_h);f=m(T.free_h);x=log(b./a);se=std(x)/sqrt(numel(x));
 fprintf('  S%d: %d fleets, oracle MAE %.2f, KI-SSDM %.2f, free exponent %.2f; ratio KI/oracle %.3f [%.3f, %.3f]\n',s,numel(fl),mean(a),mean(b),mean(f),exp(mean(x)),exp(mean(x)-tinv(.975,numel(x)-1)*se),exp(mean(x)+tinv(.975,numel(x)-1)*se));
 for o=c.originHours,w=z & T.origin_h==o;fprintf('     origin %3d h: oracle %.1f, KI %.1f\n',o,mean(abs(T.oracle_h(w)-T.trueRUL_h(w))),mean(abs(T.KI_h(w)-T.trueRUL_h(w))));end
end
end

% ------------------------------------------------------------------- recovery
function do_recovery(P)
% Saved single-clock fits: fixed exponent for the 19 S1-law fleets with 24
% observed failures, estimated exponent for the 60 S6 fleets.
B=.09;name={'log(kf/k0)','p','sigma_f','1/thetaB','gamma1','gamma2','gamma3','sigma1','sigma2','sigma3','b1D','b1D2','b2D','b2D2','b3D','b3D2'};truth=[0 3 .18 18 .25*B B -.25*B .045 .045 .045 1 .1 -.1 0 .65 0];X=cell(1,2);
for s=1:2
 if s==1,q=dir(fullfile(P.runs,'v19_confirm_C','cells','fatigue_matched_rep*_fail24','cell_result.mat'));m=2;else,q=dir(fullfile(P.runA,'fleets','fatigue_load_exponent_rep*','fleet_result.mat'));m=3;end
 Y=[];for i=1:numel(q),S=load(fullfile(q(i).folder,q(i).name),'E');M=S.E.models{m};g=M.C(:,3)'*M.sigmaB;if g(2)<0,g=-g;end,Y(end+1,:)=[log(M.k/.002) M.p M.unitSD M.tau g M.sensorSD(:)' M.C(1,2) M.C(1,7) M.C(2,2) M.C(2,7) M.C(3,2) M.C(3,7)]; %#ok<AGROW>
  if ~M.useB,fprintf('  no nuisance retained: %s\n',q(i).folder);end
 end
 X{s}=Y;
end
truth2=truth;truth2(2)=4.5;fprintf('%-12s %8s %16s %8s %16s\n','parameter','S1 true','mean (SD), n=19','S6 true','mean (SD), n=60');
for j=1:numel(name),fprintf('%-12s %8.4g %8.4g (%.2g) %8.4g %8.4g (%.2g)\n',name{j},truth(j),mean(X{1}(:,j)),std(X{1}(:,j)),truth2(j),mean(X{2}(:,j)),std(X{2}(:,j)));end
fprintf('  fleets: %d and %d\n',size(X{1},1),size(X{2},1));R=[[ones(size(X{1},1),1);6*ones(size(X{2},1),1)] [X{1};X{2}]];writetable(array2table(R,'VariableNames',[{'scenario'} matlab.lang.makeValidName(name)]),fullfile(P.cache,'theory_recovery.csv'));
end
% ----------------------------------------------------------------- simulators
function do_simulators(P)
% Duty, damage increments and channel residuals of simulated units, computed from
% the equations as printed in the paper (Section 6.1).
c=configA(P);fprintf('  %-4s %10s %12s %12s %28s\n','','duty','damage','wear','channel residual SD');
for s=1:8
 units=KI_states_copy({'generate_fleet',c,P.skey{s},c.seed+100000+1009*s});e1=0;e2=0;e3=0;R=[];
 for i=1:numel(units)
  U=units(i);t=U.t;L=U.u(:,1);v=U.u(:,2);th=U.u(:,3);n=numel(t);f=fminsearch(@(f)sum((U.u(1:min(n,20),1)-1-.16*sin(t(1:min(n,20))/70+f)-.08*(t(1:min(n,20))>180)).^2),phase0(U));
  h=(1:n-1)';x=t(h); % the last record is taken at failure, with the input of the running 8-h interval
  e1=max([e1;abs(L(h)-1-.16*sin(x/70+f)-.08*(x>180));abs(v(h)-1-.12*cos(x/90+f));abs(th(h)-.8*sin(x/130+f)-.35*(x>200))]);
  if s<=6
   D=U.truth.D;B=U.truth.B/.09;k=.002;p=3;if s==6,p=4.5;end
   for j=1:n-1
    if ismember(s,[2 4 5]),[~,y]=ode45(@(x,y)k*L(j)^p*v(j)*exp(U.truth.eta+.28*sin(3*y)+.10*y*tanh(th(j))),[t(j) t(j+1)],D(j),odeset('RelTol',1e-8));dn=y(end);else,dn=D(j)+k*L(j)^p*v(j)*exp(U.truth.eta)*(t(j+1)-t(j));end
    e2=max(e2,abs(dn-D(j+1)));if s~=1 && s~=3 && s~=6 && j>12,break;end
   end
   z=double(ismember(s,[3 4]));M=[.05+D+.10*D.^2+.10*log(L)+.05*th+.0225*B+.15*z*D.^3,-.03-.10*D+.08*log(v)+.04*th+.09*B,.02+.65*D+.06*log(L)-.0225*B-.08*z*D.^3];R=[R;U.y-M]; %#ok<AGROW>
  else
   W=U.truth.wear;F=U.truth.fatigue;T=U.truth.B;r=(1-W).^1.5;V=exp(-.9*(T-.5))-1;Q=F.^3+.6*W.^2;
   M=[.30+.55*r+.35*V+.50*Q+.10*log(L),-.05+.60*log(v)+.50*V+.30*Q-.20*(1-r),.02+.90*F.^2+.70*W.^1.5+.05*log(L)];R=[R;(U.y-M)./[ones(n,2)*.045 .04*(1+2*max(F,W))]]; %#ok<AGROW>
   gg=.35;if s==8,gg=.60;end
   w=0;for j=1:n-1,a=.0016*L(j)^1.2*v(j)*exp(U.truth.eta)*((1+2.5*W(j)^2)*exp(gg*(T(j)-.4))+(1+2.5*W(j+1)^2)*exp(gg*(T(j+1)-.4)))/2*(t(j+1)-t(j));w=w+a;end,e3=max(e3,abs(w/W(end)-1));
   x=0;Lc=.55*r+.45*L;for j=1:n-1,x=x+.0036*(.5*(Lc(j)+.55*r(j+1)+.45*L(j)))^3.3*v(j)*(t(j+1)-t(j));end,X(i)=log(F(end)/x);%#ok<AGROW>
  end
 end
 fprintf('  S%d   %10.1e %12.1e %12.3f %9.4f %9.4f %9.4f\n',s,e1,e2,e3,std(R,0,1,'omitnan'));if s>6,fprintf('       log(F/printed law) over units: mean %.3f, SD %.3f (frailty SD 0.35)\n',mean(X),std(X));end
end
end
function f=phase0(U),g=linspace(0,2*pi,73);e=arrayfun(@(f)sum((U.u(1:10,1)-1-.16*sin(U.t(1:10)/70+f)).^2+(U.u(1:10,2)-1-.12*cos(U.t(1:10)/90+f)).^2),g);[~,i]=min(e);f=g(i);end
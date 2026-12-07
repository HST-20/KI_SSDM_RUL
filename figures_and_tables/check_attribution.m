function check_attribution()
%CHECK_ATTRIBUTION Does the fitted model name the simulated failure mechanism?
% Descriptive, added after the confirmatory analysis. For every S7 and S8 fleet:
%  - training units: simulated number of wear failures against the number that the
%    fitted wear clock explains;
%  - test units of fleets in which competing clocks were used: the mechanism whose
%    clock is ahead at the last forecast origin against the simulated failure mode;
%  - error of the damage estimate (the larger clock) at the forecast origins.
% The fleets are regenerated from their seeds; the fits are the saved ones.
P=results_paths();[d,cl]=evaluated_code(P); %#ok<ASGLU>
R=load(fullfile(P.runA,'Results.mat'),'R');c=R.R.config;W=R.R.competing;PR=R.R.predictions;S=R.R.selection;clear R
PR=PR(strcmp(PR.method,'PI_DSSDM') & strcmp(PR.policy,'planned') & PR.available,:);fl=cell(0,9);un=cell(0,9);
for s=1:8
 law=P.skey{s};nf=max(W.replicate(strcmp(W.law,law)));
 for r=1:nf
  units=KI_states_copy({'generate_fleet',c,law,c.seed+100000*r+1009*s});q=PR(strcmp(PR.law,law) & PR.replicate==r,:);id=string({units.id});e=nan(height(q),1);
  for i=1:height(q),V=units(id==q.unit{i});e(i)=q.estimatedD(i)-interp1(V.t,V.truth.D,q.origin_h(i));end
  nTrain=NaN;ew=W.expectedWearFailures(strcmp(W.law,law) & W.replicate==r);fam=S.family{strcmp(S.law,law) & S.replicate==r & strcmp(S.policy,'planned') & S.selected};
  if s>=7
   E=load(fullfile(P.runA,'fleets',sprintf('%s_rep%02d',law,r),'fleet_result.mat'),'E');E=E.E;tr=units(E.ids.train);nTrain=sum(arrayfun(@(U)strcmp(U.truth.failureMode,'wear'),tr));
   if strcmp(fam,'competing')
    M=E.models{1}.policyModels.planned;cc=c;cc.policies={'planned'};
    for i=E.ids.test(:)'
     U=units(i);o=c.originHours(c.originHours<U.failureTime);if isempty(o),continue;end
     k=find(U.t<=o(end)+1e-9,1,'last');H=KI_states_copy({'causal_prefix',U,k});p=KI_states_copy({'model_posterior',M,H,cc});w=p.weights(:)/sum(p.weights);
     tf=interp1(U.t,U.truth.fatigue,o(end));tw=interp1(U.t,U.truth.wear,o(end));un(end+1,:)={s,r,U.id,strcmp(U.truth.failureMode,'wear'),p.wearAheadProbability,w'*p.Df(:),w'*p.Dw(:),tf,tw}; %#ok<AGROW>
    end
   end
  end
  fl(end+1,:)={s,r,fam,nTrain,ew,mean(abs(e)),mean(e),height(q),max(abs(e))}; %#ok<AGROW>
 end
 fprintf('scenario %d done\n',s);
end
F=cell2table(fl,'VariableNames',{'scenario','fleet','selected','simulatedWearFailures','attributedWearFailures','damageError','damageBias','forecasts','largest'});
U=cell2table(un,'VariableNames',{'scenario','fleet','unit','failedByWear','pWearAhead','Df','Dw','trueDf','trueDw'});writetable(F,fullfile(P.cache,'attribution_fleets.csv'));writetable(U,fullfile(P.cache,'attribution_units.csv'));summary_(F,U);
end

function summary_(F,U)
for s=1:8,z=F(F.scenario==s,:);fprintf('S%d: mean absolute damage error %.3f (bias %+.3f) over %d forecasts\n',s,mean(z.damageError),mean(z.damageBias),sum(z.forecasts));end
for s=7:8
 z=F(F.scenario==s & strcmp(F.selected,'competing'),:);fprintf('S%d, %d fleets with competing clocks: simulated wear failures mean %.1f of 24 (range %d-%d), attributed mean %.1f (range %.1f-%.1f), correlation %.2f, attributed share within 25%% in %d fleets\n', ...
  s,height(z),mean(z.simulatedWearFailures),min(z.simulatedWearFailures),max(z.simulatedWearFailures),mean(z.attributedWearFailures),min(z.attributedWearFailures),max(z.attributedWearFailures),corr(z.simulatedWearFailures,z.attributedWearFailures),sum(abs(z.simulatedWearFailures-z.attributedWearFailures)<=6));
 q=U(U.scenario==s,:);a=(q.pWearAhead>.5)==q.failedByWear;fprintf('S%d test units at the last origin: %d, simulated wear failures %d (%.2f), leading clock names the true mechanism in %.2f; wear %.2f, fatigue %.2f\n',s,height(q),sum(q.failedByWear),mean(q.failedByWear),mean(a),mean(a(q.failedByWear)),mean(a(~q.failedByWear)));
 lab={'below','at least'};for g=[0 1],k=z.fleet(double(z.attributedWearFailures>=12)==g);qq=q(ismember(q.fleet,k),:);b=(qq.pWearAhead>.5)==qq.failedByWear;fprintf('   fleets with attributed wear failures %s 12: %d fleets, %d units, accuracy %.2f; |Dw error| %.3f, |Df error| %.3f\n',lab{g+1},numel(k),height(qq),mean(b),mean(abs(qq.Dw-qq.trueDw)),mean(abs(qq.Df-qq.trueDf)));end
end
end

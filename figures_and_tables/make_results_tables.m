function make_results_tables()
%MAKE_RESULTS_TABLES LaTeX tables of the confirmatory results (KI-SSDM, MSSP paper).
% Same sources and rules as make_results_figures. Writes one .tex file per table,
% a LaTeX document with all tables and figures, and an HTML preview of the same.
P=results_paths();D=results_data(P);if ~exist(P.tab,'dir'),mkdir(P.tab);end
T={t_design(P,D),t_hypotheses(P,D),t_mae(P,D),t_interval(P,D),t_censoring(P,D),t_catalogue(P,D),t_maintenance(P,D), ...
 s_sensitivity(P,D),s_late(P,D),s_selection(P,D),s_contrasts(P,D),s_cost(P,D)};
delete(fullfile(P.tab,'*.tex'));
for i=1:numel(T),w(fullfile(P.tab,[T{i}.file '.tex']),tex(T{i}));fprintf('%-28s %2d rows\n',T{i}.file,size(T{i}.rows,1));end
F=figures_();w(fullfile(P.out,'Results_tables_figures.tex'),document(T,F));
if all(cellfun(@(n)isfile(fullfile(P.fig,[n '.png'])),F(:,1))),w(fullfile(P.out,'Results_preview.html'),html(T,F));else,fprintf('No preview page: run make_results_figures first.\n');end
end

% ================================================================ main tables
function t=t_design(P,D)
L=D.life;te=L.life_h(L.split=="test");n=@(s)numel(unique(L.replicate(L.law==s)));c=arrayfun(@(s)n(P.skey{s}),1:8);assert(isequal(c,[5 5 5 5 5 60 19 38]));
t=new('tab_design','tab:benchmark_setup','Configuration of the two confirmatory studies. The number of fleets in S6--S8 and in the censoring study follows from a variance pilot on separate development fleets (90\% power per hypothesis, at most 60 fleets).','@{}l X@{}',false);t.tabularx=true;
t.head={'\textbf{Item}','\textbf{Value}'};
t.rows={'Benchmark fleets',sprintf('%d: five each in S1--S5, %d in S6, %d in S7 and %d in S8',sum(c),c(6),c(7),c(8));
 'Units per fleet','24 training, 10 validation, 24 calibration, 16 test';
 'Units in the benchmark',sprintf('%s, of which %s test units',thou(height(L)),thou(numel(te)));
 'Life of the test units',sprintf('mean %.0f h, SD %.0f h, range %.0f--%.0f h',mean(te),std(te),min(te),max(te));
 'Censoring study','19 fleets each under the S1 and the S7 law, each trained with 24, 12, 6, 3 and 0 observed failures (190 training sets)';
 'Catalogue sensitivity','10 S1 fleets, 3 and 0 observed failures, three fixed catalogue errors (60 training sets)';
 'Duty protocols','planned (primary) and probabilistic';
 'Sampling and forecast origins','every 8 h on three channels; origins at 80, 160, 240 and 320 h';
 'Forecast','384 paths $\times$ 4 replicates per origin; posterior-median RUL; 90\% conformal bands';
 'Primary outcome','error ratio: test MAE of KI-SSDM divided by that of the comparator, per fleet';
 'Non-inferiority margin','5\% higher error (error ratio 1.05)'};
end

function t=t_hypotheses(~,D)
H=D.H;t=new('tab_hypotheses','tab:hypotheses',['Confirmatory hypotheses (planned duty). The error ratio is the geometric mean over fleets of MAE(KI-SSDM)/MAE(comparator); below 1 favours KI-SSDM. ' ...
 'Within each family the hypotheses were tested in the order shown at $\alpha=0.05$, each only if all earlier ones were supported. Non-inferiority (NI) requires the upper 95\% limit to lie below 1.05, superiority (Sup.) a ratio below 1 with $p<0.05$. ' ...
 'A1 requires both comparisons. A1 and A5 weight their scenarios equally. Non-inferiority $p$-values are doubled one-sided values. C1 and C2: observed failures among the 24 training units.'],'@{}lllcccccc@{}',true);t.size='\footnotesize';
t.head={'','Scenarios (fleets)','Comparator','Test','\multicolumn{2}{c}{MAE (h)}','Error ratio [95\% CI]','$p$','Supported'};t.head2={'','','','','KI-SSDM','Comparator','','',''};t.cmid='\cmidrule(lr){5-6}';
sc={'S1--S6 (85)','S1--S6 (85)','S7 (19)','S8 (38)','S6 (60)','S7--S8 (57)','S6 (60)','S1, 3 failures (19)','S1, no failures (19)'};
assert(isequal(H.fleets',[85 85 19 38 60 57 60 19 19]));
for i=1:height(H)
 id=char(H.id(i));if i==2,id='';end
 k='Sup.';if H.claim(i)=="noninf",k='NI';end
 st='No';if H.status(i)=="supported",st='Yes';elseif H.status(i)=="not tested",st='Not tested';end
 d=3;if i>=8,d=2;end
 t.rows(end+1,:)={id,sc{i},mname(H.comparator(i)),k,f1(H.MAE_KI(i)),f1(H.MAE_comparator(i)),sprintf('%s [%s, %s]',fx(H.ratio(i),d),fx(H.ratio_lo(i),d),fx(H.ratio_hi(i),d)),pv(H.p(i)),st};
end
t.rules=7;
end

function t=t_mae(P,D)
t=new('tab_mae','tab:scenario_breakdown','Test MAE (h) by scenario and duty protocol, mean over fleets; lowest value in bold. Wiener RE and Weibull Lifetime do not use the duty, so their two rows coincide.','@{}llcccccccc@{}',true);t.size='\footnotesize';
t.head=[{'Scenario (fleets)','Duty'} {'KI-SSDM','Physics','FreeExp.','PF','Gamma','LSTM','Wiener','Weibull'}];
for s=1:8,for p=["planned","probabilistic"]
 v=arrayfun(@(m)getv(D.sec,P.slab{s},p,P.mkey{m},'MAE_h'),1:8);n=getv(D.sec,P.slab{s},p,'PI_DSSDM','fleets');a='';if p=="planned",a=sprintf('%s %s (%d)',P.slab{s},P.sname{s},n);end
 b=[upper(extractBefore(char(p),2)) extractAfter(char(p),1)];t.rows(end+1,:)=[{a,b} boldmin(v,2)];
end,end
end

function t=t_interval(P,D)
t=new('tab_intervals','tab:conformal_results',['Quality of the calibrated 90\% bands (planned duty). Point.: coverage at each origin; Sim.: share of units covered at all their origins by the same band (target 0.85); Width and IS: band width and interval score (h), median over fleets. ' ...
 'S1--S6 averages the six scenario values. Lowest width and IS in bold.'],'@{}lcccccccccccc@{}',true);t.size='\scriptsize';
t.head={'','\multicolumn{4}{c}{S1--S6}','\multicolumn{4}{c}{S7}','\multicolumn{4}{c}{S8}'};t.head2=[{'Method'} repmat({'Point.','Sim.','Width','IS'},1,3)];t.cmid='\cmidrule(lr){2-5}\cmidrule(lr){6-9}\cmidrule(lr){10-13}';
G={P.slab(1:6),P.slab(7),P.slab(8)};V=zeros(8,12);c={'coverage','simultaneousCoverage','medianWidth_h','medianIntervalScore_h'};
for m=1:8,for g=1:3,for k=1:4,V(m,4*(g-1)+k)=mean(cellfun(@(s)getv(D.sec,s,"planned",P.mkey{m},c{k}),G{g}));end,end,end
assert(all(isfinite(V(:))));
for m=1:8
 r={P.mlab{m}};for k=1:12,if mod(k-1,4)<2,x=sprintf('%.2f',V(m,k));else,x=sprintf('%.0f',V(m,k));if round(V(m,k))==min(round(V(:,k))),x=['\textbf{' x '}'];end,end,r{end+1}=x;end %#ok<AGROW>
 t.rows(end+1,:)=r;
end
end

function t=t_censoring(P,D)
t=new('tab_censoring','tab:censoring',['Training with few or no observed failures (planned duty; 19 fleets per law; 24 training units, the others right-censored). MAE: mean over fleets [95\% $t$ interval]. Coverage: pointwise coverage of the KI-SSDM 90\% bands before and after conformal calibration. ' ...
 'Calibration and test units still run to failure in the simulation. Weibull Lifetime needs at least three failures; the rating-only baseline uses neither telemetry nor failures.'],'@{}lccccccc@{}',true);t.size='\footnotesize';
t.head={'','\multicolumn{5}{c}{Test MAE (h)}','\multicolumn{2}{c}{Coverage, KI-SSDM}'};t.head2={'Observed failures','KI-SSDM','Physics SSM','Physics FreeExponent','Weibull Lifetime','Rating only','before','after'};t.cmid='\cmidrule(lr){2-6}\cmidrule(lr){7-8}';
C=D.curves(D.curves.policy=="planned",:);nm={'\textit{S1 law (fatigue only)}','\textit{S7 law (fatigue and wear)}'};l={'fatigue_matched','mech_wear_preload'};
for a=1:2
 t.rows(end+1,:)=[nm(a) repmat({''},1,7)];
 for k=[24 12 6 3 0]
  q=@(m)C(C.law==l{a} & C.failures==k & C.method==m,:);K=q("PI_DSSDM");r={sprintf('%d',k),sprintf('%.1f [%.1f, %.1f]',K.MAE_h,K.MAE_lower95,K.MAE_upper95)};
  for m=["Physics_SSM","Physics_FreeExponent","Weibull_Lifetime","Rating_Only"],z=q(m);if isempty(z),r{end+1}='--';else,r{end+1}=f1(z.MAE_h);end,end %#ok<AGROW>
  t.rows(end+1,:)=[r {sprintf('%.2f',K.coverageBeforeCalibration),sprintf('%.2f',K.coverage)}];
 end
end
t.rules=6;
end

function t=t_catalogue(~,D)
t=new('tab_catalogue','tab:catalogue',['Dependence on the catalogue rating (S1 law, planned duty, the same 10 fleets in every row; descriptive). The main study draws one random catalogue error per fleet (SD 0.46 on the log rate); the other rows fix the error. ' ...
 'Error ratio: geometric mean of MAE(KI-SSDM)/MAE(rating only), unadjusted 95\% interval. Coverage: KI-SSDM 90\% bands before calibration.'],'@{}lccccc@{}',true);t.size='\footnotesize';
t.head={'Catalogue fatigue rate','Observed failures','KI-SSDM MAE (h)','Rating-only MAE (h)','Error ratio [95\% CI]','Coverage'};S=D.sens;nm={'Random error (main study)','Exact','Twice the true rate','Half the true rate'};run=["v19_confirm_C","v19_confirm_C_exact","v19_confirm_C_fast2","v19_confirm_C_slow2"];
for i=1:height(S)
 j=ceil(i/2);assert(S.failures(i)==3*mod(i,2));q=D.C(D.C.run==run(j) & D.C.law=="fatigue_matched" & D.C.failures==S.failures(i) & D.C.policy=="planned" & D.C.method=="PI_DSSDM" & D.C.replicate<=10,:);assert(height(q)==10 && abs(mean(q.MAE_h)-S.MAE_KI_h(i))<1e-9);
 a=nm{j};if mod(i,2)==0,a='';end
 t.rows(end+1,:)={a,sprintf('%d',S.failures(i)),f1(S.MAE_KI_h(i)),f1(S.MAE_RatingOnly_h(i)),sprintf('%.2f [%.2f, %.2f]',exp(-S.meanR(i)),exp(-S.upper95(i)),exp(-S.lower95(i))),sprintf('%.2f',mean(q.rawCoverage))};
end
end

function t=t_maintenance(~,D)
t=new('tab_maintenance','tab:decision_maintenance_costs',['Maintenance policies at a failure-cost ratio of 8 (planned duty). Fail.: in-service failures (\%); Cost: long-run cost rate per 1{,}000~h with its 95\% two-stage bootstrap interval. ' ...
 'The lower bound is the one-sided 90\% conformal bound without tuning; the cost-tuned rule chooses the level and an age cap on the validation units. S1--S6 weights the scenarios equally. Results for all methods and cost ratios are in the Supplementary Material.'],'@{}lcccccc@{}',true);t.size='\scriptsize';
t.head={'','\multicolumn{2}{c}{S1--S6}','\multicolumn{2}{c}{S7}','\multicolumn{2}{c}{S8}'};t.head2=[{'Policy'} repmat({'Fail.','Cost [95\% CI]'},1,3)];t.cmid='\cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(lr){6-7}';
R={'Corrective_only','corrective_only','Replacement at failure only';'Age_replacement','age_replacement','Age replacement';
 'PI_DSSDM','conformal_lower','KI-SSDM, lower bound';'PI_DSSDM','cost_tuned','KI-SSDM, cost-tuned';'Physics_FreeExponent','conformal_lower','Physics FreeExponent, lower bound';'Physics_FreeExponent','cost_tuned','Physics FreeExponent, cost-tuned'; ...
 'Gamma_RE_Duty','conformal_lower','Gamma RE-duty, lower bound';'Gamma_RE_Duty','cost_tuned','Gamma RE-duty, cost-tuned'};
for i=1:size(R,1)
 r=R(i,3);for g=["S1-S6","S7","S8"],q=D.mnt(D.mnt.policy=="planned" & D.mnt.failureCostRatio==8 & D.mnt.scenarios==g & D.mnt.method==R{i,1} & D.mnt.rule==R{i,2},:);assert(height(q)==1);
  r=[r {f1(100*q.failureFraction),sprintf('%.2f [%.2f, %.2f]',q.costRatePer1000h,q.costRate_low,q.costRate_high)}];end %#ok<AGROW>
 t.rows(end+1,:)=r;
end
t.rules=[2 4 6];
end

% ================================================================ supplement
function t=s_sensitivity(~,D)
H=D.H;t=new('tabS_sensitivity','tab:S_sensitivity',['Sensitivity analyses of the confirmatory hypotheses. All values are error ratios KI-SSDM/comparator. Converged only: fleets in which every KI-SSDM candidate fit converged. ' ...
 'Fleet-weighted: every fleet counts equally instead of every scenario. Wilcoxon $p$: exact two-sided signed-rank test of a zero log ratio, which is not the non-inferiority test of A1 and A6. W/L/T: fleets in which KI-SSDM was more accurate, less accurate and identical.'],'@{}llccccccc@{}',true);t.size='\scriptsize';
t.head={'','Comparator','Planned [95\% CI]','Probabilistic [95\% CI]','Converged only','Fleet-weighted','Gain (h)','Wilcoxon $p$','W/L/T'};
w=[exp(-D.HA.meanR_fleetWeighted);nan;nan];
for i=1:height(H)
 id=char(H.id(i));if i==2,id='';end
 x=wlt(D,i);r=@(a,b,c)sprintf('%.3f [%.3f, %.3f]',a,b,c);fw='--';if i<=7,fw=sprintf('%.3f',w(i));end
 t.rows(end+1,:)={id,mname(H.comparator(i)),r(H.ratio(i),H.ratio_lo(i),H.ratio_hi(i)),r(H.ratio_prob(i),H.ratio_lo_prob(i),H.ratio_hi_prob(i)),sprintf('%.3f',H.ratio_converged(i)),fw,sg(H.gain_h(i),2),pv(H.signedRank_p(i)),x};
end
t.rules=7;
end

function s=wlt(D,i)
P=results_paths();L=containers.Map(P.slab,P.skey);if i<=7,T=D.A(D.A.policy=="planned",:);sc=split(D.HA.scenarios(i),'+')';c=D.HA.comparator(i);
else,T=D.C(D.C.run=="v19_confirm_C" & D.C.policy=="planned" & D.C.failures==D.HC.failures(i-7),:);sc="S1";c="Rating_Only";end
d=[];for q=sc,A=sortrows(T(T.law==L(char(q)) & T.method=="PI_DSSDM",:),'replicate');B=sortrows(T(T.law==L(char(q)) & T.method==c,:),'replicate');d=[d;log(B.MAE_h./A.MAE_h)];end %#ok<AGROW>
assert(numel(d)==D.H.fleets(i));s=sprintf('%d/%d/%d',sum(d>1e-12),sum(d<-1e-12),sum(abs(d)<=1e-12));
end

function t=s_late(P,D)
t=new('tabS_late','tab:S_late',['Bias in the last quarter of life and simultaneous coverage (planned duty). Bias: mean over fleets of predicted minus true RUL (h) at origins in the last quarter of a unit''s life [95\% $t$ interval]; positive values are optimistic. ' ...
 'Limit: 1.5\% of the mean test life. Simultaneous coverage (target 0.85) of the primary band, calibrated at each origin, and of the unit-maximum band.'],'@{}lcccccc@{}',true);t.size='\scriptsize';
t.head={'','\multicolumn{4}{c}{Late-life bias (h)}','\multicolumn{2}{c}{Simultaneous coverage, KI-SSDM}'};t.head2={'Scenario','Limit','KI-SSDM','Physics FreeExponent','Gamma RE-duty','Primary band','Unit-maximum band'};t.cmid='\cmidrule(lr){2-5}\cmidrule(lr){6-7}';
for s=1:8
 b=@(m)sprintf('%s [%s, %s]',sg(getv(D.sec,P.slab{s},"planned",m,'lateBias_h'),1),sg(getv(D.sec,P.slab{s},"planned",m,'lateBias_low'),1),sg(getv(D.sec,P.slab{s},"planned",m,'lateBias_high'),1));v=@(c)getv(D.sec,P.slab{s},"planned",'PI_DSSDM',c);
 t.rows(end+1,:)={[P.slab{s} ' ' P.sname{s}],['$\pm$' f1(v('lateBiasLimit_h'))],b('PI_DSSDM'),b('Physics_FreeExponent'),b('Gamma_RE_Duty'),sprintf('%.2f',v('simultaneousCoverage')),sprintf('%.2f',v('unitMaxBandSimultaneousCoverage'))};
end
end

function t=s_selection(P,D)
t=new('tabS_selection','tab:S_selection','Knowledge selected by KI-SSDM and convergence, number of fleets. Converged: fleets in which all three candidate fits met the convergence criteria; candidates that did not converge were not eligible for selection. Time: mean wall-clock time per fleet on one processor core, all methods.','@{}lccccccccc@{}',true);t.size='\footnotesize';
t.head={'','','\multicolumn{3}{c}{Planned duty}','\multicolumn{3}{c}{Probabilistic duty}','',''};t.head2={'Scenario','Fleets','fixed $p$','estimated $p$','competing','fixed $p$','estimated $p$','competing','Converged','Time (min)'};t.cmid='\cmidrule(lr){3-5}\cmidrule(lr){6-8}';
for s=1:8
 a=D.sel(D.sel.scenario==P.slab{s} & D.sel.policy=="planned",:);b=D.sel(D.sel.scenario==P.slab{s} & D.sel.policy=="probabilistic",:);i=@(x)sprintf('%d',x);
 t.rows(end+1,:)={[P.slab{s} ' ' P.sname{s}],i(a.fleets),i(a.selectedPhysics),i(a.selectedFreeExponent),i(a.selectedCompetingClocks),i(b.selectedPhysics),i(b.selectedFreeExponent),i(b.selectedCompetingClocks),i(a.allCandidatesConverged),sprintf('%.0f',a.meanMinutesPerFleet)};
end
end

function t=s_contrasts(~,D)
t=new('tabS_censoring_ratios','tab:S_censoring','Error ratios KI-SSDM/comparator in the censoring study (planned duty, 19 fleets per law; descriptive, unadjusted 95\% $t$ intervals). Selected: fleets in which the fixed-exponent, the estimated-exponent and the competing-clock model was selected.','@{}lccccc@{}',true);t.size='\footnotesize';
t.head={'Observed failures','Physics SSM','Physics FreeExponent','Weibull Lifetime','Rating only','Selected'};nm={'\textit{S1 law (fatigue only)}','\textit{S7 law (fatigue and wear)}'};l={'fatigue_matched','mech_wear_preload'};
for a=1:2
 t.rows(end+1,:)=[nm(a) repmat({''},1,5)];
 for k=[24 12 6 3 0]
  r={sprintf('%d',k)};for m=["Physics_SSM","Physics_FreeExponent","Weibull_Lifetime","Rating_Only"],q=D.con(D.con.law==l{a} & D.con.failures==k & D.con.comparator==m,:);if isempty(q),r{end+1}='--';else,r{end+1}=sprintf('%.2f [%.2f, %.2f]',exp(-q.meanR),exp(-q.upper95),exp(-q.lower95));end,end %#ok<AGROW>
  s=D.selC(D.selC.law==l{a} & D.selC.failures==k,:);t.rows(end+1,:)=[r {sprintf('%d/%d/%d',s.usedPhysics,s.usedFreeExponent,s.usedCompetingClocks)}];
 end
end
t.rules=6;
end

function t=s_cost(P,D)
t=new('tabS_costs','tab:S_costs','Long-run cost rate per 1{,}000~h of every method for failure-cost ratios $r_c$ of 4, 8 and 16 (planned duty). Each cell gives the untuned 90\% lower bound / the cost-tuned rule. S1--S6 weights the scenarios equally.','@{}lccccccccc@{}',true);t.size='\scriptsize';
t.head={'','\multicolumn{3}{c}{S1--S6}','\multicolumn{3}{c}{S7}','\multicolumn{3}{c}{S8}'};t.head2=[{'Method'} repmat({'$r_c=4$','$r_c=8$','$r_c=16$'},1,3)];t.cmid='\cmidrule(lr){2-4}\cmidrule(lr){5-7}\cmidrule(lr){8-10}';g=["S1-S6","S7","S8"];
q=@(m,r,s,c)D.mnt.costRatePer1000h(D.mnt.policy=="planned" & D.mnt.method==m & D.mnt.rule==r & D.mnt.scenarios==s & D.mnt.failureCostRatio==c);
for m=1:8,r=P.mlab(m);for s=g,for c=[4 8 16],r{end+1}=sprintf('%.2f / %.2f',q(P.mkey{m},"conformal_lower",s,c),q(P.mkey{m},"cost_tuned",s,c));end,end,t.rows(end+1,:)=r;end %#ok<AGROW>
for k={'Age_replacement','age_replacement','Age replacement';'Corrective_only','corrective_only','Replacement at failure only'}',r=k(3);for s=g,for c=[4 8 16],r{end+1}=sprintf('%.2f',q(k{1},k{2},s,c));end,end,t.rows(end+1,:)=r;end %#ok<AGROW>
t.rules=8;
end

% ================================================================ figures
function F=figures_()
F={'Fig_hypotheses','fig:hypotheses','Confirmatory hypotheses: geometric-mean error ratio KI-SSDM/comparator with 95\% interval over fleets. Filled circles: planned duty, on which the hypotheses were tested; open squares: probabilistic duty (descriptive). (a) Non-inferiority, supported if the planned-duty interval lies below the margin of 1.05 (dashed). (b) Superiority, logarithmic scale.';
 'Fig_fleet_ratios','fig:gain_forest','Error ratio of every benchmark fleet, by scenario and comparator (planned duty; number of fleets in parentheses). Dots: fleets; diamonds and bars: geometric mean with 95\% $t$ interval. Values below 1 favour KI-SSDM.';
 'Fig_mechanism','fig:mechanism','Error ratio of KI-SSDM against Physics FreeExponent in each fleet (planned duty), against the number of the 24 training failures that the fitted wear clock explains. Filled markers: the competing-clock model was selected; open markers: a single-clock model was selected. Grey area: simulated number of wear failures in the S7 and S8 fleets (17--24). In the fleets with competing clocks to the left of it, the clocks have exchanged their roles.';
 'Fig_forecasts','fig:prognosis_combined','Example forecasts under planned duty for the first S1 fleet (top) and the first S7 fleet (bottom), both chosen by index. (a, d) True RUL and median forecasts for the first test unit with forecasts at all origins; shaded: calibrated 90\% band of KI-SSDM. (b, e) Predicted median against true RUL for all test forecasts of the fleet; the shaded cone marks $\pm20\%$. (c, f) MAE by forecast origin.';
 'Fig_calibration','fig:cal_sharpness','Calibrated 90\% bands (planned duty). (a) Coverage of KI-SSDM at each origin (nominal 0.90, dashed) and at all origins of a unit (target 0.85, dotted), for the primary band, calibrated at each origin, and for the unit-maximum band. (b) Mean band width divided by the mean true RUL, median over fleets, logarithmic scale.';
 'Fig_censoring','fig:censoring','Training with few or no observed failures (planned duty; 19 fleets per law). (a, b) Test MAE, mean with 95\% $t$ interval, logarithmic scale. Weibull Lifetime needs at least three failures. (c, d) Pointwise coverage of the KI-SSDM 90\% bands before and after conformal calibration (nominal 0.90, dashed). The calibration units run to failure in the simulation at every censoring level.';
 'Fig_decision','fig:decision','Long-run cost rate of the maintenance rules at a failure-cost ratio of 8 (planned duty), with 95\% two-stage bootstrap intervals. Circles: untuned one-sided 90\% conformal lower bound; diamonds: cost-tuned rule; grey line and band: age replacement. Replacement at failure only costs about 24--25 in every panel and lies outside the plotted range.'};
end

% ================================================================ formatting
function t=new(file,label,caption,spec,wide),t=struct('file',file,'label',label,'caption',caption,'spec',spec,'wide',wide,'tabularx',false,'size','\small','head2',{{}},'cmid','','rules',[],'head',{{}},'rows',{cell(0,0)});end
function s=f1(x),s=sprintf('%.1f',x);end
function s=fx(x,d),s=sprintf('%.*f',d,x);end
function s=sg(x,d),s=sprintf('%.*f',d,abs(x));if str2double(s)==0,s=['$' s '$'];elseif x<0,s=['$-' s '$'];else,s=['$+' s '$'];end,end
function s=thou(n),s=sprintf('%d',n);if n>=1000,s=[s(1:end-3) '{,}' s(end-2:end)];end,end
function s=pv(p),if p<.001,e=floor(log10(p));m=p/10^e;if round(m,1)>=10,m=m/10;e=e+1;end,s=sprintf('$%.1f\\times10^{%d}$',m,e);else,s=sprintf('%.2g',p);end,end
function s=mname(m),P=results_paths();i=strcmp(P.mkey,m);if any(i),s=P.mlab{i};else,assert(m=="Rating_Only");s='Rating only';end,end
function v=getv(T,s,p,m,c),q=T(T.scenario==s & T.policy==p & T.method==m,:);assert(height(q)==1);v=q.(c);end
function r=boldmin(v,d),u=round(v,d);r=arrayfun(@(x)sprintf('%.*f',d,x),v,'UniformOutput',false);z=find(u==min(u));for i=z,r{i}=['\textbf{' r{i} '}'];end,end

function s=tex(t)
e='table';o='pos=!t';if t.wide,e='table*';end
if startsWith(t.file,'tabS'),e='table';o='!ht';end % the supplement uses the article class
L={sprintf('\\begin{%s}[%s]',e,o),'\centering',['\caption{' t.caption '}'],['\label{' t.label '}'],'\renewcommand{\arraystretch}{1.1}','\setlength{\tabcolsep}{3pt}',t.size};
if t.tabularx,L{end+1}=['\begin{tabularx}{\columnwidth}{' t.spec '}'];else,L{end+1}='\begin{adjustbox}{max width=\textwidth}';L{end+1}=['\begin{tabular}{' t.spec '}'];end
L{end+1}='\toprule';L{end+1}=[strjoin(t.head,' & ') ' \\'];if ~isempty(t.cmid),L{end+1}=t.cmid;end
if ~isempty(t.head2),L{end+1}=[strjoin(t.head2,' & ') ' \\'];end
L{end+1}='\midrule';
for i=1:size(t.rows,1)
 r=t.rows(i,:);if startsWith(r{1},'\textit'),L{end+1}=sprintf('\\multicolumn{%d}{@{}l}{%s} \\\\',numel(r),r{1});else,L{end+1}=[strjoin(r,' & ') ' \\'];end %#ok<AGROW>
 if ismember(i,t.rules),L{end+1}='\midrule';end %#ok<AGROW>
end
L{end+1}='\bottomrule';if t.tabularx,L{end+1}='\end{tabularx}';else,L{end+1}='\end{tabular}';L{end+1}='\end{adjustbox}';end
L{end+1}=sprintf('\\end{%s}',e);s=strjoin(L,newline);
end

function s=document(T,F)
L={'\documentclass[a4paper,fleqn]{cas-sc}','\usepackage[numbers,sort&compress]{natbib}','\usepackage{graphicx}','\usepackage{amsmath,amssymb,bm}','\usepackage{booktabs,tabularx,array}','\usepackage{xcolor}','\usepackage{adjustbox}','\graphicspath{{figures/}}','\raggedbottom', ...
 '\begin{document}','\let\WriteBookmarks\relax','\def\floatpagepagefraction{1}','\def\textpagefraction{.001}','\shorttitle{Results: tables and figures}','\shortauthors{H.S. Thota et al.}','\title[mode=title]{Confirmatory results: tables and figures}','\author[1]{Harikrishna S. Thota}','\affiliation[1]{organization={Central Manufacturing Technology Institute}, city={Bengaluru}, country={India}}','\begin{abstract}','Preview of the tables and figures of the confirmatory results, to be placed in the manuscript.','\end{abstract}','\begin{keywords}','preview','\end{keywords}','\maketitle','\section{Tables and figures for the paper}'};
m=~cellfun(@(t)startsWith(t.file,'tabS'),T);
for i=find(m),L{end+1}=['\input{tables/' T{i}.file '}'];end %#ok<AGROW>
L{end+1}='\clearpage';for i=1:size(F,1),L=[L {'\begin{figure*}[pos=!t]','  \centering',['  \includegraphics[' width_(F{i,1}) ']{' F{i,1} '}'],['  \caption{' F{i,3} '}'],['  \label{' F{i,2} '}'],'\end{figure*}'}];end %#ok<AGROW>
L{end+1}='\clearpage';L{end+1}='\section{Tables for the Supplementary Material}';for i=find(~m),L{end+1}=['\input{tables/' T{i}.file '}'];end %#ok<AGROW>
L{end+1}='\end{document}';s=strjoin(L,newline);
end
function s=width_(f),s='width=\textwidth';if strcmp(f,'Fig_mechanism'),s='width=9.8cm';end,end

function s=html(T,F)
c=['<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>KI-SSDM results preview</title><style>' ...
 'body{font:15px/1.5 Georgia,serif;color:#191919;background:#fff;max-width:1060px;margin:24px auto;padding:0 16px}h1{font-size:24px}h2{font-size:19px;margin-top:40px}figure,section{margin:34px 0}' ...
 '.cap{font-size:13.5px;margin:0 0 8px}table{border-collapse:collapse;font:12.5px/1.4 Arial,sans-serif;border-top:1.5px solid #191919;border-bottom:1.5px solid #191919}td,th{padding:3px 8px;text-align:center;white-space:nowrap}td:first-child,th:first-child{text-align:left}th{font-weight:600}' ...
 'thead tr:last-child th{border-bottom:1px solid #191919}th.g{border-bottom:1px solid #999}tr.r td{border-bottom:1px solid #999}.l td:nth-child(2),.l td{white-space:normal;text-align:left}.s{overflow-x:auto}img{max-width:100%}@page{size:A4 landscape;margin:12mm}@media print{section,figure{break-inside:avoid;margin:18px 0}h2{break-after:avoid;break-before:page}h1+h2{break-before:auto}.s{overflow:visible}img{max-height:150mm;width:auto!important}}</style></head><body><h1>Confirmatory results: tables and figures</h1>'];
m=~cellfun(@(t)startsWith(t.file,'tabS'),T);b='';k=0;b=[b '<h2>Tables for the paper</h2>'];for i=find(m),k=k+1;b=[b htab(T{i},sprintf('Table %d',k))];end %#ok<AGROW>
b=[b '<h2>Figures for the paper</h2>'];for i=1:size(F,1),b=[b sprintf('<figure><img src="data:image/png;base64,%s" alt="%s" style="width:%s"><figcaption class="cap"><b>Fig. %d.</b> %s</figcaption></figure>',png64(F{i,1}),F{i,1},pick(strcmp(F{i,1},'Fig_mechanism')),i,h(F{i,3}))];end %#ok<AGROW>
b=[b '<h2>Tables for the Supplementary Material</h2>'];k=0;for i=find(~m),k=k+1;b=[b htab(T{i},sprintf('Table S%d',k))];end %#ok<AGROW>
s=[c b '</body></html>'];
end
function s=png64(n),P=results_paths();q=fopen(fullfile(P.fig,[n '.png']),'r');b=fread(q,Inf,'*uint8');fclose(q);s=char(matlab.net.base64encode(b));end
function s=pick(a),s='100%';if a,s='56%';end,end
function s=htab(t,n)
row=@(r,tag)strjoin(cellfun(@(x)cellh(x,tag),r,'UniformOutput',false),'');s=['<section><p class="cap"><b>' n '.</b> ' h(t.caption) '</p><div class="s"><table' repmat(' class="l"',1,t.tabularx) '><thead><tr>' row(t.head,'th') '</tr>'];if ~isempty(t.head2),s=[s '<tr>' row(t.head2,'th') '</tr>'];end
s=[s '</thead><tbody>'];
for i=1:size(t.rows,1),r=t.rows(i,:);k='';if ismember(i,t.rules),k=' class="r"';end
 if startsWith(r{1},'\textit'),s=[s sprintf('<tr%s><td colspan="%d">%s</td></tr>',k,numel(r),h(r{1}))];else,s=[s '<tr' k '>' row(r,'td') '</tr>'];end,end %#ok<AGROW>
s=[s '</tbody></table></div></section>'];
end
function s=cellh(x,tag),q=regexp(x,'^\\multicolumn\{(\d+)\}\{[^}]*\}\{(.*)\}$','tokens','once');if isempty(q),s=['<' tag '>' h(x) '</' tag '>'];else,s=sprintf('<%s class="g" colspan="%s">%s</%s>',tag,q{1},h(q{2}),tag);end,end
function s=h(s) % the small LaTeX subset used here
s=strrep(s,'&','&amp;');s=regexprep(s,'\\textbf\{([^}]*)\}','<b>$1</b>');s=regexprep(s,'\\textit\{([^}]*)\}','<i>$1</i>');s=strrep(s,'\times','&times;');s=strrep(s,'\alpha','&alpha;');s=strrep(s,'\pm','&plusmn;');
s=regexprep(s,'\^\{(-?\d+)\}','<sup>$1</sup>');s=regexprep(s,'r_c','r<sub>c</sub>');s=strrep(s,'{,}',',');s=strrep(s,'<0','&lt;0');s=strrep(s,'\%','%');s=strrep(s,'~','&nbsp;');s=regexprep(s,'(\d)--(\d)','$1&ndash;$2');s=strrep(s,'--S','&ndash;S');s=regexprep(s,'^--$','&ndash;');s=regexprep(s,'\$-(?=\d)','&minus;');s=strrep(s,'<sup>-','<sup>&minus;');s=strrep(s,'$','');
end
function w(f,s),q=fopen(f,'w','n','UTF-8');assert(q>0);fwrite(q,unicode2native(s,'UTF-8'));fclose(q);end

function make_results_figures(which)
%MAKE_RESULTS_FIGURES Figures of the confirmatory results (KI-SSDM, MSSP paper).
% Every value is read from the frozen outputs; nothing is refitted or tuned:
%   outputs/analysis/*.csv                confirmatory analysis
%   outputs/benchmark, cache              per-fleet results
% Output: results/figures/Fig_*.pdf (vector) and Fig_*.png (300 dpi).
%   make_results_figures                % all
%   make_results_figures('censoring')   % one
% Error ratio everywhere = MAE(KI-SSDM) / MAE(comparator); below 1 favours KI-SSDM.
all_={'hypotheses','fleet_ratios','mechanism','forecasts','calibration','censoring','decision'};
if nargin<1 || isempty(which),which=all_;end
which=cellstr(which);P=results_paths();if ~exist(P.fig,'dir'),mkdir(P.fig);end
set(groot,'defaultAxesFontName','Arial','defaultTextFontName','Arial','defaultAxesFontSize',7,'defaultTextFontSize',7, ...
 'defaultLegendFontSize',6.5,'defaultAxesTickDir','out','defaultAxesBox','off','defaultAxesLineWidth',0.5,'defaultLineLineWidth',1, ...
 'defaultAxesTickLength',[0.012 0.012],'defaultFigureColor','w','defaultAxesTitleFontWeight','normal', ...
 'defaultAxesTitleFontSizeMultiplier',1,'defaultAxesLabelFontSizeMultiplier',1,'defaultAxesXColor',P.ink2,'defaultAxesYColor',P.ink2,'defaultTextColor',P.ink);
D=results_data(P);
for k=1:numel(which),t=tic;feval(['fig_' which{k}],P,D);fprintf('Figure %-13s %.1f s\n',which{k},toc(t));end
end

% ---------------------------------------------------------------- helpers
function f=newfig(w,h),f=figure('Visible','off','Units','centimeters','Position',[2 2 w h],'PaperUnits','centimeters','PaperSize',[w h]);end

function saveit(f,P,name)
exportgraphics(f,fullfile(P.fig,[name '.pdf']),'ContentType','vector','BackgroundColor','white','Padding',4);
exportgraphics(f,fullfile(P.fig,[name '.png']),'Resolution',300,'BackgroundColor','white','Padding',4);close(f);
end

function noaxle(ax),plot(ax,ax.XLim([1 1]),ax.YLim+[0 .006*diff(ax.YLim)],'-','Color','w','LineWidth',2,'Clipping','off','HandleVisibility','off');end % covers the vertical axis line

function titled(ax,s),t=title(ax,s,'Color',[.1 .1 .1]);ax.TitleHorizontalAlignment='left';t.FontWeight='bold';end

function vgrid(ax,x,y),for v=x,plot(ax,[v v],y,'-','Color',[.91 .91 .91],'LineWidth',.4,'HandleVisibility','off');end,end
function hgrid(ax,y,x),for v=y,plot(ax,x,[v v],'-','Color',[.91 .91 .91],'LineWidth',.4,'HandleVisibility','off');end,end

function h=ci(ax,lo,hi,y,c,lw,vert)
if nargin<6,lw=1.1;end
if nargin<7,vert=false;end
if vert,h=plot(ax,[y y],[lo hi],'-','Color',c,'LineWidth',lw,'HandleVisibility','off');else,h=plot(ax,[lo hi],[y y],'-','Color',c,'LineWidth',lw,'HandleVisibility','off');end
end

function h=dot_(ax,x,y,mk,ms,face,edge),h=plot(ax,x,y,mk,'MarkerSize',ms,'MarkerFaceColor',face,'MarkerEdgeColor',edge,'LineWidth',.9,'LineStyle','none');end

% ---------------------------------------------------------------- 1 hypotheses
function fig_hypotheses(P,D)
H=D.H;f=newfig(P.W2,6.6);tl=tiledlayout(f,1,9,'TileSpacing','loose','Padding','compact');d=P.dash;
lab={['A1  S1' d 'S6, Physics SSM'],['A1  S1' d 'S6, Physics FreeExponent'],'A2  S7, Physics FreeExponent','A3  S8, Physics FreeExponent','A4  S6, Physics SSM', ...
 ['A5  S7' d 'S8, Gamma RE-duty'],'A6  S6, Physics FreeExponent','C1  S1, 3 failures, rating only','C2  S1, no failures, rating only'};
set_={[1 2 7],[3 4 5 6 8 9]};ttl={'(a) Non-inferiority','(b) Superiority'};span=[4 5];xl={[.905 1.075],[.075 1.25]};xt={[.92 .96 1 1.04],[.1 .2 .5 1]};
for g=1:2
 ax=nexttile(tl,[1 span(g)]);hold(ax,'on');q=set_{g};n=numel(q);yl=[.4 n+.75];
 vgrid(ax,setdiff(xt{g},1),yl);plot(ax,[1 1],yl,'-','Color',[.45 .45 .45],'LineWidth',.7);
 if g==1,plot(ax,[1.05 1.05],yl,'--','Color',[.2 .2 .2],'LineWidth',.8);text(ax,1.047,yl(2)-.06,'margin','FontSize',6.3,'Color',P.ink2,'HorizontalAlignment','right','VerticalAlignment','top');end
 for i=1:n
  y=n-i+1;r=H(q(i),:);
  ci(ax,r.ratio_lo_prob,r.ratio_hi_prob,y-.15,P.grey,1);h2=dot_(ax,r.ratio_prob,y-.15,'s',4,'w',P.grey);
  ci(ax,r.ratio_lo,r.ratio_hi,y+.15,P.cKI,1.4);h1=dot_(ax,r.ratio,y+.15,'o',4.6,P.cKI,P.cKI);
 end
 set(ax,'YLim',yl,'YTick',1:n,'YTickLabel',flip(lab(q)),'XLim',xl{g},'XTick',xt{g});ax.YAxis.TickLength=[0 0];ax.YAxis.Color=P.ink;noaxle(ax);
 if g==2,set(ax,'XScale','log','XMinorTick','off');end
 ax.XTickLabel=compose('%g',xt{g});titled(ax,ttl{g});
 if g==2,lg=legend(ax,[h1 h2],{'Planned duty (tested)','Probabilistic duty'},'Box','off','Orientation','horizontal');lg.Layout.Tile='south';end
end
xlabel(tl,'Error ratio, KI-SSDM / comparator (below 1: KI-SSDM more accurate)','FontSize',7,'Color',P.ink2);
saveit(f,P,'Fig_hypotheses');
end

% ---------------------------------------------------------------- 2 fleet ratios
function fig_fleet_ratios(P,D)
T=D.A(D.A.policy=="planned",:);cmp=P.mkey(2:end);lab=P.mlab(2:end);n=numel(cmp);f=newfig(P.W2,11.4);tl=tiledlayout(f,2,4,'TileSpacing','compact','Padding','compact');
xt=[.1 .2 .5 1 2];xl=[.055 2.6];
for s=1:8
 ax=nexttile(tl);hold(ax,'on');yl=[.4 n+.6];vgrid(ax,setdiff(xt,1),yl);plot(ax,[1 1],yl,'-','Color',[.45 .45 .45],'LineWidth',.7);
 for j=1:n
  x=-logratio(T,P.skey{s},cmp{j});y=n-j+1;k=numel(x);jit=.30*(mod((0:k-1)'*.618034,1)*2-1);if k<10,jit=linspace(-.2,.2,k)';end
  plot(ax,exp(x),y+jit,'o','MarkerSize',2.4,'MarkerFaceColor',P.cKIlight,'MarkerEdgeColor','none');
  [m,lo,hi]=tci(x);ci(ax,exp(lo),exp(hi),y,P.ink,1.1);dot_(ax,exp(m),y,'d',3.8,P.ink,'w');
 end
 set(ax,'XScale','log','XMinorTick','off','XLim',xl,'XTick',xt,'YLim',yl,'YTick',1:n);ax.XTickLabel=compose('%g',xt);ax.YAxis.TickLength=[0 0];ax.YAxis.Color=P.ink;noaxle(ax);
 if mod(s,4)==1,ax.YTickLabel=flip(lab);else,ax.YTickLabel={};end
 titled(ax,sprintf('%s  %s (%d)',P.slab{s},P.sname{s},k));
end
xlabel(tl,'Error ratio of each fleet, KI-SSDM / comparator (log scale; below 1: KI-SSDM more accurate)','FontSize',7,'Color',P.ink2);
saveit(f,P,'Fig_fleet_ratios');
end

% ---------------------------------------------------------------- 3 mechanism
function fig_mechanism(P,D)
T=D.A(D.A.policy=="planned",:);f=newfig(P.W1+1.2,7.4);ax=axes(f);hold(ax,'on');yt=[.4 .6 .8 1 1.2 1.6];xl=[-.5 24.5];T7=readtable(fullfile(P.cache,'attribution_fleets.csv'));T7=T7.simulatedWearFailures(T7.scenario>=7);yl=[.36 1.75];hs=fill(ax,[min(T7) max(T7) max(T7) min(T7)]+[-.5 .5 .5 -.5]*.6,yl([1 1 2 2]),[.95 .95 .95],'EdgeColor','none');hgrid(ax,setdiff(yt,1),xl);plot(ax,xl,[1 1],'-','Color',[.45 .45 .45],'LineWidth',.7);
h=gobjects(1,5);M=table();
for s=1:8
 [x,r]=logratio(T,P.skey{s},'Physics_FreeExponent');W=D.W(D.W.law==P.skey{s},:);[ok,i]=ismember(r,W.replicate);assert(all(ok));w=W.expectedWearFailures(i);
 S=D.S(D.S.law==P.skey{s} & D.S.policy=="planned" & D.S.selected==1,:);[ok,i]=ismember(r,S.replicate);assert(all(ok));c=S.family(i)=="competing";M=[M;table(repmat(s,numel(r),1),r,w,c,exp(-x),'VariableNames',{'s','rep','w','c','ratio'})]; %#ok<AGROW>
end
a=M.s<=6;h(1)=plot(ax,M.w(a),M.ratio(a),'.','MarkerSize',7,'Color',[.72 .72 .72]);
mk={'o','s'};
for s=7:8
 z=M.s==s & ~M.c;h(2*(s-6)+1)=dot_(ax,M.w(z),M.ratio(z),mk{s-6},4.4,'w',P.cKI);
 z=M.s==s & M.c;h(2*(s-6))=dot_(ax,M.w(z),M.ratio(z),mk{s-6},4.6,P.cKI,'w');
end
set(ax,'YScale','log','YMinorTick','off','YTick',yt,'YLim',[.36 1.75],'XLim',xl,'XTick',0:4:24);ax.YTickLabel=compose('%g',yt);
xlabel(ax,'Training failures attributed to the wear clock (expected number of 24)');ylabel(ax,{'Error ratio,','KI-SSDM / Physics FreeExponent'});
n=@(q)sum(q);lg=legend(ax,[h hs],{sprintf('S1%sS6 (%d fleets)',P.dash,n(a)),sprintf('S7, competing clocks used (%d)',n(M.s==7 & M.c)),sprintf('S7, single clock used (%d)',n(M.s==7 & ~M.c)), ...
 sprintf('S8, competing clocks used (%d)',n(M.s==8 & M.c)),sprintf('S8, single clock used (%d)',n(M.s==8 & ~M.c)),sprintf('Simulated wear failures, S7%sS8',P.dash)},'Box','off','Location','southoutside','NumColumns',2);lg.ItemTokenSize=[8 6];
saveit(f,P,'Fig_mechanism');writetable(M,fullfile(P.cache,'mechanism_points.csv'));
for s=7:8,for c=[1 0],z=M.s==s & M.c==c;fprintf('  S%d competing=%d: %d fleets, ratio %.2f to %.2f, geometric mean %.3f, expected wear failures %.1f to %.1f\n',s,c,sum(z),min(M.ratio(z)),max(M.ratio(z)),exp(mean(log(M.ratio(z)))),min(M.w(z)),max(M.w(z)));end,end
fprintf('  S1-S6: expected wear failures at most %.2f; competing clocks used in %d of %d fleets; ratio %.2f to %.2f\n',max(M.w(a)),sum(M.c(a)),sum(a),min(M.ratio(a)),max(M.ratio(a)));
end

% ---------------------------------------------------------------- 4 forecasts
function fig_forecasts(P,D)
R=D.F;show={'PI_DSSDM','Physics_FreeExponent','Gamma_RE_Duty'};lab={'KI-SSDM','Physics FreeExponent','Gamma RE-duty'};col=[P.cKI;P.cFree;P.cGamma];mk={'o','s','^'};
f=newfig(P.W2,10.6);tl=tiledlayout(f,2,3,'TileSpacing','compact','Padding','compact');L='abcdef';laws={'fatigue_matched','mech_wear_preload'};nm={'S1, fleet 1','S7, fleet 1'};
for r=1:2
 Q=R(R.law==laws{r} & R.policy=="planned" & isfinite(R.trueRUL_h),:);K=Q(Q.method=="PI_DSSDM",:);[u,~,i]=unique(K.unit);c=accumarray(i,1);u0=u(find(c==max(c),1));
 % one unit
 ax=nexttile(tl);hold(ax,'on');z=sortrows(K(K.unit==u0,:),'origin_h');yy=[0 ceil(max([z.upper_h;z.trueRUL_h])/100)*100];
 fill(ax,[z.origin_h;flipud(z.origin_h)],[z.lower_h;flipud(z.upper_h)],P.cKIwash,'EdgeColor','none');
 h=plot(ax,z.origin_h,z.trueRUL_h,'-','Color',P.ink,'LineWidth',1.3);hh=h;
 for j=[3 2 1],w=sortrows(Q(Q.method==show{j} & Q.unit==u0,:),'origin_h');hh(5-j)=plot(ax,w.origin_h,w.predictedRUL_h,['-' mk{j}],'Color',col(j,:),'MarkerFaceColor',col(j,:),'MarkerEdgeColor',col(j,:),'MarkerSize',3.6,'LineWidth',1);end
 xlim(ax,[65 335]);ylim(ax,yy);ax.XTick=80:80:320;xlabel(ax,'Forecast origin (h)');ylabel(ax,'RUL (h)');titled(ax,sprintf('(%s) %s: one test unit',L(3*r-2),nm{r}));
 if r==1,lg=legend(ax,hh([1 4 3 2]),[{'True RUL'},lab],'Box','off','Orientation','horizontal');lg.Layout.Tile='south';end
 % all forecasts
 ax=nexttile(tl);hold(ax,'on');a=Q(Q.method=="Physics_FreeExponent",:);mx=ceil(max([a.trueRUL_h;a.predictedRUL_h;K.predictedRUL_h])/50)*50;
 fill(ax,[0 mx mx],[0 .8*mx 1.2*mx],[.95 .95 .95],'EdgeColor','none');plot(ax,[0 mx],[0 mx],'-','Color',[.45 .45 .45],'LineWidth',.7);
 dot_(ax,a.trueRUL_h,a.predictedRUL_h,'s',3,'w',P.cFree);plot(ax,K.trueRUL_h,K.predictedRUL_h,'o','MarkerSize',3,'MarkerFaceColor',P.cKI,'MarkerEdgeColor','none');
 axis(ax,[0 mx 0 mx]);axis(ax,'square');xlabel(ax,'True RUL (h)');ylabel(ax,'Predicted median RUL (h)');titled(ax,sprintf('(%s) All test forecasts',L(3*r-1)));
 % error by origin
 ax=nexttile(tl);hold(ax,'on');o=unique(Q.origin_h)';
 for j=[3 2 1],w=Q(Q.method==show{j},:);e=arrayfun(@(t)mean(abs(w.predictedRUL_h(w.origin_h==t)-w.trueRUL_h(w.origin_h==t))),o);plot(ax,o,e,['-' mk{j}],'Color',col(j,:),'MarkerFaceColor',col(j,:),'MarkerEdgeColor',col(j,:),'MarkerSize',3.6,'LineWidth',1);
  fprintf('  %s %s: MAE by origin %s, all %.2f h (%d forecasts), coverage %.3f, width %.0f h\n',nm{r},lab{j},mat2str(round(e,1)),mean(abs(w.predictedRUL_h-w.trueRUL_h)),height(w),mean(w.lower_h<=w.trueRUL_h & w.trueRUL_h<=w.upper_h),mean(w.upper_h-w.lower_h));end
 ax.YLim=[0 ax.YLim(2)];hgrid(ax,ax.YTick(2:end),[65 335]);uistack(findall(ax,'Type','line','Color',[.91 .91 .91]),'bottom');xlim(ax,[65 335]);ax.XTick=80:80:320;xlabel(ax,'Forecast origin (h)');ylabel(ax,'MAE (h)');titled(ax,sprintf('(%s) Error by origin',L(3*r)));
 s=D.S(D.S.law==laws{r} & D.S.replicate==1 & D.S.policy=="planned" & D.S.selected==1,:);fprintf('  %s: selected member %s, unit shown %s\n',nm{r},s.family,u0);
end
saveit(f,P,'Fig_forecasts');
end

% ---------------------------------------------------------------- 5 calibration
function fig_calibration(P,D)
S=D.sec(D.sec.policy=="planned",:);K=S(S.method=="PI_DSSDM",:);assert(isequal(K.scenario,string(P.slab)'));f=newfig(P.W2,6.6);tl=tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
ax=nexttile(tl);hold(ax,'on');xl=[.5 8.5];hgrid(ax,[.6 .7 .8 1],xl);plot(ax,xl,[.9 .9],'--','Color',[.2 .2 .2],'LineWidth',.8);plot(ax,xl,[.85 .85],':','Color',[.2 .2 .2],'LineWidth',1);
h(1)=dot_(ax,(1:8)-.18,K.coverage,'o',5,P.cKI,'w');h(2)=dot_(ax,1:8,K.simultaneousCoverage,'s',4.8,'w',P.cKI);h(3)=dot_(ax,(1:8)+.18,K.unitMaxBandSimultaneousCoverage,'d',5,P.cKIdark,'w');
set(ax,'XLim',xl,'XTick',1:8,'XTickLabel',P.slab,'YLim',[.6 1.005],'YTick',.6:.1:1);ylabel(ax,'Empirical coverage of the 90% bands');titled(ax,'(a) Coverage of KI-SSDM');
lg=legend(ax,h,{'Each origin','All origins, primary band','All origins, unit-maximum band'},'Box','off','Location','southoutside','NumColumns',2);lg.ItemTokenSize=[8 6];
ax=nexttile(tl);hold(ax,'on');yt=[.2 .5 1 2 5];hgrid(ax,setdiff(yt,1),xl);plot(ax,xl,[1 1],'-','Color',[.45 .45 .45],'LineWidth',.7);W=D.width;
oth=setdiff(P.mkey,{'PI_DSSDM','Physics_FreeExponent','Gamma_RE_Duty'},'stable');
for m=1:numel(oth),q=W(W.method==oth{m},:);g(4)=plot(ax,q.s+(m-3)*.05,q.relwidth,'.','MarkerSize',7,'Color',[.72 .72 .72]);end
w=@(m)W.relwidth(W.method==m);g(3)=dot_(ax,(1:8)+.22,w("Gamma_RE_Duty"),'^',4.6,P.cGamma,'w');g(2)=dot_(ax,(1:8)+.11,w("Physics_FreeExponent"),'s',4.6,P.cFree,'w');g(1)=dot_(ax,(1:8)-.22,w("PI_DSSDM"),'o',5,P.cKI,'w');
set(ax,'YScale','log','YMinorTick','off','XLim',xl,'XTick',1:8,'XTickLabel',P.slab,'YLim',[.2 6],'YTick',yt);ax.YTickLabel=compose('%g',yt);ylabel(ax,'Band width / mean true RUL');titled(ax,'(b) Width of the calibrated 90% bands');
lg=legend(ax,g,{'KI-SSDM','Physics FreeExponent','Gamma RE-duty','Other five methods'},'Box','off','Location','southoutside','NumColumns',2);lg.ItemTokenSize=[8 6];
saveit(f,P,'Fig_calibration');disp(unstack(W(:,{'s','method','relwidth'}),'relwidth','method'));
end

% ---------------------------------------------------------------- 6 censoring
function fig_censoring(P,D)
C=D.curves(D.curves.policy=="planned",:);f=newfig(P.W2,11);tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');k=[24 12 6 3 0];laws={'fatigue_matched','mech_wear_preload'};nm={'S1 law (fatigue only)','S7 law (fatigue and wear)'};
ms={'Rating_Only','Weibull_Lifetime','Physics_FreeExponent','PI_DSSDM'};lab={'Rating only','Weibull Lifetime','Physics FreeExponent','KI-SSDM'};col=[.55 .55 .55;.25 .25 .25;P.cFree;P.cKI];mk={'d','^','s','o'};ls={'--','-','-','-'};off=[.12 -.12 .05 -.05];L='abcd';yt=[10 20 50 100 200];xl=[.6 5.4];
for a=1:2
 ax=nexttile(tl);hold(ax,'on');hgrid(ax,yt,xl);h=gobjects(1,4);
 for m=1:4,q=C(C.law==laws{a} & C.method==ms{m},:);[ok,i]=ismember(k,q.failures);x=find(ok)+off(m);q=q(i(ok),:);
  for j=1:height(q),ci(ax,q.MAE_lower95(j),q.MAE_upper95(j),x(j),col(m,:),.9,true);end
  h(m)=plot(ax,x,q.MAE_h,[ls{m} mk{m}],'Color',col(m,:),'MarkerFaceColor',col(m,:),'MarkerEdgeColor','w','MarkerSize',5,'LineWidth',1.1);end
 set(ax,'YScale','log','YMinorTick','off','YTick',yt,'YLim',[10 240],'XLim',xl,'XTick',1:5,'XTickLabel',compose('%d',k));ax.YTickLabel=compose('%g',yt);titled(ax,sprintf('(%s) Error, %s',L(a),nm{a}));
 if a==1,ylabel(ax,'Test MAE (h)');lg=legend(ax,flip(h),flip(lab),'Box','off','Orientation','horizontal');lg.Layout.Tile='south';end
end
for a=1:2
 ax=nexttile(tl);hold(ax,'on');hgrid(ax,0:.2:1,xl);plot(ax,xl,[.9 .9],'--','Color',[.2 .2 .2],'LineWidth',.8);q=C(C.law==laws{a} & C.method=="PI_DSSDM",:);[~,i]=ismember(k,q.failures);q=q(i,:);
 hc(1)=plot(ax,1:5,q.coverage,'-o','Color',P.cKI,'MarkerFaceColor',P.cKI,'MarkerEdgeColor','w','MarkerSize',5,'LineWidth',1.1);hc(2)=plot(ax,1:5,q.coverageBeforeCalibration,'-o','Color',P.cKI,'MarkerFaceColor','w','MarkerEdgeColor',P.cKI,'MarkerSize',4.5,'LineWidth',1.1);
 set(ax,'YLim',[0 1.02],'YTick',0:.2:1,'XLim',xl,'XTick',1:5,'XTickLabel',compose('%d',k));titled(ax,sprintf('(%s) KI-SSDM band coverage, %s',L(a+2),extractBefore(nm{a},' (')));
 if a==1,legend(ax,hc,{'After conformal calibration','Before calibration'},'Box','off','Location','southwest');end
 if a==1,ylabel(ax,'Coverage of the 90% bands');end
end
xlabel(tl,'Observed failures among the 24 training units (the others are censored)','FontSize',7,'Color',P.ink2);saveit(f,P,'Fig_censoring');
end

% ---------------------------------------------------------------- 7 maintenance
function fig_decision(P,D)
M=D.mnt(D.mnt.policy=="planned" & D.mnt.failureCostRatio==8,:);G={'S1-S6','S7','S8'};nm={['S1' P.dash 'S6 (85 fleets)'],'S7 (19 fleets)','S8 (38 fleets)'};n=numel(P.mkey);f=newfig(P.W2,7.4);tl=tiledlayout(f,1,3,'TileSpacing','compact','Padding','compact');
xl=[3.5 11.4];xt=4:2:10;yl=[.4 n+.6];
for g=1:3
 ax=nexttile(tl);hold(ax,'on');X=M(M.scenarios==G{g},:);a=X(X.rule=="age_replacement",:);hb=fill(ax,[a.costRate_low a.costRate_high a.costRate_high a.costRate_low],yl([1 1 2 2]),[.93 .93 .93],'EdgeColor','none');
 vgrid(ax,xt,yl);ha=plot(ax,a.costRatePer1000h*[1 1],yl,'-','Color',[.35 .35 .35],'LineWidth',1);
 for m=1:n
  y=n-m+1;c=[.35 .35 .35];if m==1,c=P.cKI;end
  r=X(X.method==P.mkey{m} & X.rule=="conformal_lower",:);ci(ax,r.costRate_low,r.costRate_high,y+.15,c,1.1);h1=dot_(ax,r.costRatePer1000h,y+.15,'o',4.6,c,'w');
  r=X(X.method==P.mkey{m} & X.rule=="cost_tuned",:);ci(ax,r.costRate_low,r.costRate_high,y-.15,c,1.1);h2=dot_(ax,r.costRatePer1000h,y-.15,'d',4.4,'w',c);
 end
 assert(max(X.costRate_high(X.rule~="corrective_only"))<xl(2) && min(X.costRate_low)>xl(1),'Axis range %s: %.2f to %.2f',G{g},min(X.costRate_low),max(X.costRate_high(X.rule~="corrective_only")));
 set(ax,'XLim',xl,'XTick',xt,'YLim',yl,'YTick',1:n);ax.YAxis.TickLength=[0 0];ax.YAxis.Color=P.ink;noaxle(ax);if g==1,ax.YTickLabel=flip(P.mlab);else,ax.YTickLabel={};end
 titled(ax,sprintf('(%s) %s',char(96+g),nm{g}));
 if g==2,g1=dot_(ax,NaN,NaN,'o',4.6,[.35 .35 .35],'w');g2=dot_(ax,NaN,NaN,'d',4.4,'w',[.35 .35 .35]);lg=legend(ax,[g1 g2 ha hb],{'90% lower bound','Cost-tuned rule','Age replacement','Age replacement, 95% interval'},'Box','off','Orientation','horizontal');lg.Layout.Tile='south';end
end
xlabel(tl,'Long-run cost rate per 1,000 h (failure-cost ratio 8, planned duty)','FontSize',7,'Color',P.ink2);saveit(f,P,'Fig_decision');
end

% ---------------------------------------------------------------- statistics
function [x,r]=logratio(T,law,method) % log(MAE comparator / MAE KI-SSDM) per fleet
A=sortrows(T(T.law==law & T.method=="PI_DSSDM",:),'replicate');B=sortrows(T(T.law==law & T.method==method,:),'replicate');assert(isequal(A.replicate,B.replicate));x=log(B.MAE_h./A.MAE_h);r=A.replicate;assert(all(isfinite(x)));
end
function [m,lo,hi]=tci(x),n=numel(x);m=mean(x);q=tinv(.975,n-1)*std(x)/sqrt(n);lo=m-q;hi=m+q;end

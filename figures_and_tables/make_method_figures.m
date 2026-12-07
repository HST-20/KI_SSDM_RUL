function make_method_figures(which)
%MAKE_METHOD_FIGURES Framework diagram and latent-state example of the paper.
%   make_method_figures('framework')  schematic, no data
%   make_method_figures('states')     filtered states of two test units, from the
%                                     saved fits of the confirmatory benchmark;
%                                     nothing is refitted
%   make_method_figures('theory')     identification of the damage scale and of the labels
if nargin<1 || isempty(which),which={'framework','states','theory'};end
which=cellstr(which);P=results_paths();if ~exist(P.fig,'dir'),mkdir(P.fig);end
set(groot,'defaultAxesFontName','Arial','defaultTextFontName','Arial','defaultAxesFontSize',7,'defaultTextFontSize',7,'defaultLegendFontSize',6.5, ...
 'defaultAxesTickDir','out','defaultAxesBox','off','defaultAxesLineWidth',0.5,'defaultLineLineWidth',1,'defaultAxesTickLength',[0.012 0.012], ...
 'defaultFigureColor','w','defaultAxesTitleFontWeight','normal','defaultAxesTitleFontSizeMultiplier',1,'defaultAxesLabelFontSizeMultiplier',1);
for k=1:numel(which),feval(['fig_' which{k}],P);fprintf('Figure %s done\n',which{k});end
end
function fig_theory(P)
% (a) Log-likelihood of one training set along the damage scale, with 24, 3 and 0
% observed failures; (b) error of the fitted fatigue rate against the number of
% observed failures, with the limit set by the frailty; (c) normalised damage of
% the two clocks under the same duty. Data: cache\theory_scale.csv and the
% parameter table of the censoring study.
T=readtable(fullfile(P.cache,'theory_scale.csv'));Q=readtable(P.parC,'TextType','string');c={P.cKIdark,P.cKI,P.cFree};
f=figure('Visible','off','Units','centimeters','Position',[2 2 P.W2 5.6],'PaperUnits','centimeters','PaperSize',[P.W2 5.6]);
ax=axes(f,'Units','centimeters','Position',[1.25 1.15 4.15 3.75]);hold(ax,'on');yl=[-12 1.2];
for y=[-12 -8 -4 0],plot(ax,[-1.2 1.2],[y y],'-','Color',[.91 .91 .91],'LineWidth',.4);end
k=[24 3 0];st={'-','--','-'};
for i=1:3,z=sortrows(T(T.fleet==1 & T.failures==k(i),:),'logScale');[x,ia]=unique(z.logScale);l=z.logLikelihood(ia);xi=linspace(-1.2,1.2,1201);li=interp1(x,l,xi,'pchip');li=li-max(li);li(li<yl(1)-3)=NaN;plot(ax,xi,li,st{i},'Color',c{i},'LineWidth',1.3);end
set(ax,'XLim',[-1.2 1.2],'YLim',yl,'YTick',-12:4:0,'XTick',-1:.5:1,'XTickLabel',{[P.minus '1'],[P.minus '0.5'],'0','0.5','1'},'YTickLabel',{[P.minus '12'],[P.minus '8'],[P.minus '4'],'0'});
xlabel(ax,'log(fatigue rate / true rate)');ylabel(ax,'Log-likelihood minus maximum');hh=title(ax,'(a) Damage scale, one fleet','Color',[.1 .1 .1]);hh.FontWeight='bold';ax.TitleHorizontalAlignment='left';
text(ax,-1.12,-1.35,'no failure','Color',c{3},'FontSize',6.5,'FontWeight','bold');text(ax,-1.12,-5.3,'24 failures','Color',c{1},'FontSize',6.5,'FontWeight','bold');text(ax,-1.12,-6.5,'3 failures','Color',c{2},'FontSize',6.5,'FontWeight','bold');
ax=axes(f,'Units','centimeters','Position',[6.85 1.15 3.9 3.75]);hold(ax,'on');n=[24 12 6 3 0];r=zeros(5,3);s=zeros(5,1);
for i=1:5,x=Q.logRateError(Q.law=="fatigue_matched" & Q.fit=="physics" & Q.observedTrainFailures==n(i));m=numel(x);v=mean(x.^2);r(i,:)=sqrt([v m*v/chi2inv(.975,m) m*v/chi2inv(.025,m)]);s(i)=mean(Q.fatigueFrailtySD(Q.law=="fatigue_matched" & Q.fit=="physics" & Q.observedTrainFailures==n(i)));end
for y=[.02 .05 .1 .2 .5],plot(ax,[.4 5.6],[y y],'-','Color',[.91 .91 .91],'LineWidth',.4);end
lim=s(1)/sqrt(24);plot(ax,[.4 5.6],[lim lim],'--','Color',P.ink2,'LineWidth',.9);for i=1:5,plot(ax,[i i],r(i,2:3),'-','Color',c{1+2*(i==5)},'LineWidth',1.1);plot(ax,i,r(i,1),'o','MarkerSize',4.5,'MarkerFaceColor',c{1+2*(i==5)},'MarkerEdgeColor','w');end
set(ax,'YScale','log','XLim',[.4 5.6],'YLim',[.02 .8],'YTick',[.02 .05 .1 .2 .5],'YTickLabel',{'0.02','0.05','0.1','0.2','0.5'},'YMinorTick','off','XTick',1:5,'XTickLabel',{'24','12','6','3','0'});
xlabel(ax,'Observed failures among 24 units');ylabel(ax,'RMS error of log rate');text(ax,.55,lim*.8,'frailty limit \sigma_f / \surd{24}','FontSize',6.5,'Color',P.ink2,'VerticalAlignment','middle');hh=title(ax,'(b) Fitted fatigue rate, 19 fleets','Color',[.1 .1 .1]);hh.FontWeight='bold';ax.TitleHorizontalAlignment='left';
ax=axes(f,'Units','centimeters','Position',[12.15 1.15 4.0 3.75]);hold(ax,'on');t=(0:2:360)';ph=linspace(0,2*pi,73);ph(end)=[];d=zeros(numel(t),numel(ph));Ef=d;Ew=d;
for j=1:numel(ph),L=1+.16*sin(t/70+ph(j))+.08*(t>180);v=1+.12*cos(t/90+ph(j));a=[0;cumsum(diff(t).*L(1:end-1).^3.*v(1:end-1))];b=[0;cumsum(diff(t).*L(1:end-1).*v(1:end-1))];Ef(:,j)=a/a(end);Ew(:,j)=b/b(end);end
m=max(abs(Ef-Ew));[~,o]=sort(m);j=o(round(end/2));for y=0:.25:1,plot(ax,[0 1],[y y],'-','Color',[.91 .91 .91],'LineWidth',.4);end
x=t/t(end);plot(ax,x,Ew(:,j),'-','Color',P.cGamma,'LineWidth',1.3);plot(ax,x,Ef(:,j),'-','Color',P.cKI,'LineWidth',1.3);
set(ax,'XLim',[0 1],'YLim',[0 1],'XTick',0:.25:1,'YTick',0:.25:1,'XTickLabel',{'0','0.25','0.5','0.75','1'},'YTickLabel',{'0','0.25','0.5','0.75','1'});xlabel(ax,'Fraction of life');ylabel(ax,'Damage');
text(ax,.06,.86,'wear law','Color',P.cGamma,'FontSize',6.5,'FontWeight','bold');text(ax,.06,.76,'fatigue law','Color',P.cKI,'FontSize',6.5,'FontWeight','bold');hh=title(ax,'(c) Two clocks, same duty','Color',[.1 .1 .1]);hh.FontWeight='bold';ax.TitleHorizontalAlignment='left';
exportgraphics(f,fullfile(P.fig,'Fig_theory.pdf'),'ContentType','vector','BackgroundColor','white','Padding',4);exportgraphics(f,fullfile(P.fig,'Fig_theory.png'),'Resolution',300,'BackgroundColor','white','Padding',4);close(f);
fprintf('  RMS log-rate error %s, frailty limit %.3f; largest difference of the two normalised paths: median %.3f, range %.3f to %.3f\n',mat2str(r(:,1)',3),lim,median(m),min(m),max(m));
end
function fig_framework(P)
% Methodology of KI-SSDM in four panels: (1) Level-1 signal path, (2) Level-2
% generative model as a graphical model with its equations, (3) offline
% estimation and selection, (4) online filtering, conformal calibration and
% maintenance decision; the strip at the bottom gives the single role of each
% data split. All geometry is in centimetres (data units = cm).
W = 17.8; H = 16.5; d = P.dash;
f = figure('Visible','off','Units','centimeters','Position',[2 2 W H],'PaperUnits','centimeters','PaperSize',[W H]);
ax = axes(f, 'Position', [0 0 1 1]); hold(ax, 'on'); axis(ax, 'off');
set(ax, 'XLim', [0 W], 'YLim', [0 H], 'DataAspectRatio', [1 1 1]);
K = fw_style_();

% ---------------- 1  Level 1: signal path --------------------------------
fw_panel_(ax, [0.15 12.85 17.5 3.55], K.A, '1   Level 1: signal path on a drive (in this paper, channels and duty are simulated)', K);
xa = 0.35 + (0:4) * 3.51; wa = 3.06; ya = 13.05; ha = 2.75;
A = {
 {'Feed-drive bench', 'PMI R32-10T3 screw, C3', 'double nut, F_p^0 = 1.2 kN', 'Siemens 840Dsl, PMSM', ['payload 0' d '150 kg']}
 {'Controller telemetry', 'OPC UA, about 9 Hz', 'values refresh every 0.5 s', 'u, i_q, \tau, \omega_m, P, x', 'motor temperature \vartheta'}
 {'Windowing', '100 Hz grid, T_w = 1 s', '50% overlap (500 ms hop)', '$\Delta t=1.389\times10^{-4}$ h', 'reversals from sgn(\Delta x)'}
 {'Digital twin (fixed)', 'motor + two-inertia drive', 'backlash, LuGre friction', 'cascaded position and speed', 'control with anti-windup'}
 {'Channels and duty', '$e_k=\tau^{\mathrm{m}}_k-h_\psi(\mathbf{r}_k,\vartheta_k)$', ...
  '$\mathbf{y}_k=[\,i_{q,k},\ \omega_{m,k},\ e_k\,]^{\top}$', 'inputs c_k = (L, v, \vartheta)'}};
for i = 1:5
    fw_box_(ax, [xa(i) ya wa ha], K.A.e, A{i}, K);
    if i < 5, fw_arrow_(ax, [xa(i) + wa, ya + ha / 2; xa(i + 1), ya + ha / 2], K); end
end

% ---------------- 2  Level 2: generative model ---------------------------
fw_panel_(ax, [0.15 5.95 9.55 6.5], K.B, '2   Level 2: KI-SSDM generative model', K);
fw_rect_(ax, [1.05 6.22 3.95 5.53], 'w', [0.35 0.35 0.35], 0.5, 0.12, '-');          % plate
text(ax, 4.92, 11.56, '$u=1,\ldots,U$', 'Interpreter', 'latex', 'FontSize', 6.6, ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle', 'Color', K.ink);
r = 0.3;
N.Th = [0.5 9.3]; N.ef = [1.75 10.05]; N.Df = [3.05 10.05];
N.ew = [1.75 8.55]; N.Dw = [3.05 8.55]; N.T = [4.3 9.3]; N.B = [1.85 7.0]; N.y = [4.3 7.0];
fw_node_(ax, N.Th, 0.28, '$\Theta$', 'latent', false);
text(ax, N.Th(1), N.Th(2) - 0.48, 'fleet', 'FontSize', 5.4, 'Color', K.grey, 'HorizontalAlignment', 'center');
fw_arrow_(ax, [N.Th(1) + 0.3, N.Th(2); 1.05, N.Th(2)], K, [0.2 0.2 0.2], 0.55);
fw_node_(ax, N.ef, r, '$\eta_f$', 'latent', false);
fw_node_(ax, N.Df, r, '$D_f$', 'latent', false);
fw_node_(ax, N.ew, r, '$\eta_w$', 'latent', true);
fw_node_(ax, N.Dw, r, '$D_w$', 'latent', true);
fw_node_(ax, N.T, r, '$T_u$', 'obs', false);
fw_node_(ax, N.B, r, '$B_k$', 'latent', false);
fw_node_(ax, N.y, r, '$\mathbf{y}_k$', 'obs', false);
fw_edge_(ax, N.ef, N.Df, r, r, K); fw_edge_(ax, N.ew, N.Dw, r, r, K);
fw_edge_(ax, N.Df, N.T, r, r, K); fw_edge_(ax, N.Dw, N.T, r, r, K);
fw_edge_(ax, N.Df, N.y, r, r, K); fw_edge_(ax, N.Dw, N.y, r, r, K); fw_edge_(ax, N.B, N.y, r, r, K);
% exogenous duty covariates enter the clocks and the emission
fw_stub_(ax, [N.Df(1) N.Df(2) + 0.82], [N.Df(1) N.Df(2) + r + 0.03], [N.Df(1) + 0.08, N.Df(2) + 0.74], K);
fw_stub_(ax, [N.Dw(1) N.Dw(2) - 0.78], [N.Dw(1) N.Dw(2) - r - 0.03], [N.Dw(1) + 0.08, N.Dw(2) - 0.72], K);
fw_stub_(ax, [N.y(1) 6.32], [N.y(1) N.y(2) - r - 0.03], [N.y(1) + 0.1, 6.42], K);
% OU self-loop on B
cc = N.B + [-0.42 0]; rr = 0.2; th = linspace(deg2rad(41.4), deg2rad(318.6), 40)';
fw_arrow_(ax, [cc(1) + rr * cos(th), cc(2) + rr * sin(th)], K, [0.2 0.2 0.2], 0.55);
text(ax, cc(1), cc(2) + 0.38, 'OU', 'FontSize', 5.4, 'Color', K.grey, 'HorizontalAlignment', 'center');
text(ax, 1.15, 6.38, 'dashed: competing member only', 'FontSize', 5.2, 'Color', K.grey, 'VerticalAlignment', 'middle');
% equations of the generative model
plot(ax, [5.12 5.12], [6.2 11.95], '-', 'Color', [0.8 0.8 0.8], 'LineWidth', 0.4);
E = {
 'Fatigue',    '$\dot D_f=e^{\eta_f}\,k_f\,L^{p}\,v$'
 'Wear',       '$\dot D_w=e^{\eta_w}\,k_w\,L\,v\,e^{\beta_w\vartheta}$'
 'Increments', '$\Delta D\sim\mathrm{Gamma}(\Delta t/\kappa,\ \kappa\,r)$'
 'No healing', '$\dot D_j\ge0,\ \ \Delta D\ge0$'
 'Failure',    '$T_u=\min_j\,\inf\{t:\ D_j(t)\ge1\}$'
 'Censored',   '$T_u>t_u^{c}:\ D_f,D_w<1\ \mathrm{at}\ t_u^{c}$'
 'Frailty',    '$\eta_j\sim\mathcal{N}(0,\sigma_j^2),\ \ |\eta_j|\le2$'
 'Rating',     '$\mathrm{Pr}(T_f\le L_{10\mathrm{h}})=0.10$'
 'Nuisance',   '$B_k=\phi B_{k-1}+\sqrt{1-\phi^2}\,\xi_k$'
 '',           '$\phi=e^{-\theta_B\Delta t},\ \ \xi_k\sim\mathcal{N}(0,1)$'
 'Emission',   '$\mathbf{y}_k=\mathbf{X}_k\beta+\gamma B_k+\epsilon_k$'};
for i = 1:size(E, 1)
    y = 11.8 - (i - 1) * 0.525;
    text(ax, 5.22, y, E{i, 1}, 'FontSize', 5.9, 'Color', K.grey, 'VerticalAlignment', 'middle');
    fw_text_(ax, 6.28, y, E{i, 2}, K, 'left');
end

% ---------------- 3  Offline estimation and selection --------------------
fw_panel_(ax, [10.0 5.95 7.65 6.5], K.C, '3   Offline estimation and selection', K);
fw_rect_(ax, [10.2 9.6 7.25 2.35], 'w', K.C.e, 0.6, 0.1, '-');
text(ax, 13.825, 11.68, 'Event-time likelihood (training units)', 'FontWeight', 'bold', ...
    'FontSize', K.fsBox, 'Color', K.C.e, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
fw_text_(ax, 13.825, 11.07, ['$p(\mathbf{y}_u,T_u\mid\Theta)=\sum_{j\in\{f,w\}}p(\eta_j^{\ast})\left|' ...
    '\frac{\partial\eta_j^{\ast}}{\partial T_u}\right|\int_{\eta_o<\eta_o^{\ast}}p(\eta_o)\,' ...
    'p(\mathbf{y}_u\mid\mathbf{D}_u)\,\mathrm{d}\eta_o$'], K, 'center');
B1 = {'\bullet  B_k integrated out exactly; \beta profiled (GLS or Newton); BFGS', ...
      '\bullet  censored units: joint survival of both clocks, adaptive 2-D quadrature', ...
      '\bullet  weak priors; candidates that do not converge are excluded'};
for i = 1:3, fw_text_(ax, 10.35, 10.48 - (i - 1) * 0.33, B1{i}, K, 'left', 5.7); end
fw_rect_(ax, [10.2 6.1 7.25 3.25], 'w', K.C.e, 0.6, 0.1, '-');
text(ax, 13.825, 9.07, 'Knowledge hierarchy and selection', 'FontWeight', 'bold', ...
    'FontSize', K.fsBox, 'Color', K.C.e, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
xm = [10.45 12.9 15.35]; Mt = {'fixed p = 3', 'estimated p', 'competing clocks'};
for i = 1:3
    fw_rect_(ax, [xm(i) 7.98 2.0 0.75], K.C.f, K.C.e, 0.5, 0.08, '-');
    text(ax, xm(i) + 1.0, 8.53, sprintf('$\\mathcal{M}_%d$', i), 'Interpreter', 'latex', 'FontSize', 7, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'Color', K.ink);
    fw_text_(ax, xm(i) + 1.0, 8.2, Mt{i}, K, 'center', 5.8);
    if i < 3
        text(ax, xm(i) + 2.225, 8.355, '$\prec$', 'Interpreter', 'latex', 'FontSize', 8.5, ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'Color', K.ink);
    end
end
C2 = {'one member is selected for each duty protocol by its log-RUL loss', ...
      'simplest candidate within one paired standard error of the best', ...
      'loss on validation units and three cross-validated training folds', ...
      '(validation units only, if training units are censored)', ...
      [char(954) ' and the duty law are chosen on validation units']};
yc = [7.66 7.32 6.98 6.64 6.3];
for i = 1:numel(C2), fw_text_(ax, 13.825, yc(i), C2{i}, K, 'center', 5.7); end
fw_arrow_(ax, [9.7 10.75; 10.2 10.75], K);
fw_arrow_(ax, [16.9 ya; 16.9 11.95], K);
text(ax, 16.78, 12.65, 'training data', 'FontSize', 5.5, 'FontAngle', 'italic', 'Color', K.grey, ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle');

% ---------------- 4  Online forecasting, calibration, decision ------------
fw_panel_(ax, [0.15 1.6 17.5 3.95], K.D, ...
    '4   Online filtering, calibrated forecasting and maintenance decision (test units, parameters frozen)', K);
xd = 0.35 + (0:3) * 4.39; wd = 3.94; yd = 1.8; hd = 3.2;
Dd = {
 {'Filtering (every window)', 'test stream y_k and duty c_k', 'frailty posterior on an adaptive', ...
  'grid, conditioned on survival', 'Kalman update of B_k per node', 'D_k advanced along each clock'}
 {'Forecast at fixed origins', '$t_0\in\{80,160,240,320\}$ h', '$\Pr(\mathrm{RUL}>h)=\mathcal{G}(t_0+h)/\mathcal{G}(t_0)$', ...
 'planned duty: exact quadrature', ['uncertain duty: 384 ' char(215) ' 4 paths'], ...
 '$\widehat{\mathrm{RUL}}_{0.5}$: predictive median'}
 {'Origin-stratified conformal', '$s_i=\max\left\{0,\ \frac{\ell_i-y_i}{w_i},\ \frac{y_i-u_i}{w_i}\right\}$', ...
  '$q_o=s_{(k_\alpha)},\ \ k_\alpha=\lceil(n+1)(1-\alpha)\rceil$', '$\underline{R}_i=\max(0,\,e^{\ell_i-q_ow_i}-h_0)$', '$\overline{R}_i=e^{u_i+q_ow_i}-h_0$', ...
  '$\mathrm{Pr}\{\mathrm{RUL}_i\in[\underline{R}_i,\overline{R}_i]\}\ge1-\alpha$'}
 {'Maintenance decision', '$\tau=t_0+\underline{R}^{(1)}(t_0)$', 'with the one-sided conformal bound,', ...
  'committed if before the next origin', '$\mathcal{C}_u=C_p+C_f\,\mathbf{1}[\tau_u>T_u]$', ...
  '$\mathrm{cost\ rate}=\sum_u\mathcal{C}_u/\sum_u\min(\tau_u,T_u)$'}};
gapsD = {[], [], [0.56 0.47 0.38 0.38 0.38], []};
for i = 1:4
    fw_box_(ax, [xd(i) yd wd hd], K.D.e, Dd{i}, K, gapsD{i});
    if i < 4, fw_arrow_(ax, [xd(i) + wd, yd + hd / 2; xd(i + 1), yd + hd / 2], K); end
end
fw_arrow_(ax, [10.6 6.1; 10.6 5.55], K);
text(ax, 10.75, 5.78, ['frozen ' char(920) ', selected member, ' char(954)], 'FontSize', 5.5, ...
    'FontAngle', 'italic', 'Color', K.grey, 'VerticalAlignment', 'middle');

% ---------------- data roles ---------------------------------------------
text(ax, 0.35, 0.98, 'Data roles', 'FontWeight', 'bold', 'FontSize', 6.4, 'Color', K.ink, 'VerticalAlignment', 'middle');
text(ax, 0.35, 0.56, '74 units per fleet', 'FontSize', 5.6, 'Color', K.grey, 'VerticalAlignment', 'middle');
n = [24 10 24 16]; x0 = 2.25; wtot = W - 0.15 - x0; ws = wtot * n / sum(n);
fc = [0.80 0.91 0.84; 0.90 0.96 0.92; 0.89 0.85 0.95; 0.90 0.90 0.90];
S = {{'Training (24)', ['estimate ' char(920) ' and emission;'], 'three CV folds'}, ...
     {'Validation (10)', ['select M, ' char(954) ', duty law'], ['w_i, ' char(945) ' and age cap']}, ...
     {'Calibration (24)', 'conformal quantiles q_o', 'and the one-sided bound'}, ...
     {'Test (16)', 'evaluation only;', 'never used for fitting'}};
xx = x0;
for i = 1:4
    rectangle(ax, 'Position', [xx 0.15 ws(i) 1.2], 'FaceColor', fc(i, :), 'EdgeColor', 'w', 'LineWidth', 1.2);
    text(ax, xx + ws(i) / 2, 1.08, S{i}{1}, 'FontWeight', 'bold', 'FontSize', 5.9, 'Color', K.ink, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
    for j = 2:3
        fw_text_(ax, xx + ws(i) / 2, 1.08 - (j - 1) * 0.32, S{i}{j}, K, 'center', 5.5);
    end
    xx = xx + ws(i);
end
% Letter positions in the PDF are rounded to screen pixels. The figure is
% therefore enlarged before the export; the paper scales it to the text width.
S = 4; f.Position(3:4) = S * [W H]; f.PaperSize = S * [W H];
h = findall(f, '-property', 'LineWidth'); for i = 1:numel(h), h(i).LineWidth = S * h(i).LineWidth; end
h = findall(f, 'Type', 'text'); for i = 1:numel(h), h(i).FontSize = S * h(i).FontSize; end
drawnow;
exportgraphics(f,fullfile(P.fig,'Fig_framework.pdf'),'ContentType','vector','BackgroundColor','white');
exportgraphics(f,fullfile(P.fig,'Fig_framework.png'),'Resolution',75,'BackgroundColor','white');close(f);
end

function K = fw_style_()
K.A = struct('f', [0.93 0.95 0.98], 'e', [0.20 0.35 0.60]);
K.B = struct('f', [0.99 0.95 0.91], 'e', [0.75 0.35 0.05]);
K.C = struct('f', [0.93 0.97 0.94], 'e', [0.10 0.50 0.30]);
K.D = struct('f', [0.96 0.94 0.98], 'e', [0.40 0.25 0.55]);
K.ink = [0.12 0.12 0.12]; K.grey = [0.38 0.38 0.38];
K.fsT = 7.2; K.fsBox = 6.4; K.fsBody = 5.9; K.fsEq = 6.6; K.step = 0.42;
end

function fw_rect_(ax, r, fc, ec, lw, rad, ls)
c = [min(1, 2 * rad / r(3)), min(1, 2 * rad / r(4))];
rectangle(ax, 'Position', r, 'Curvature', c, 'FaceColor', fc, 'EdgeColor', ec, 'LineWidth', lw, 'LineStyle', ls);
end

function fw_panel_(ax, r, S, ttl, K)
fw_rect_(ax, r, S.f, S.e, 0.8, 0.18, '-');
text(ax, r(1) + 0.2, r(2) + r(4) - 0.23, ttl, 'FontWeight', 'bold', 'FontSize', K.fsT, 'Color', S.e, ...
    'VerticalAlignment', 'middle');
end

function fw_box_(ax, r, ec, C, K, gaps)
fw_rect_(ax, r, 'w', ec, 0.6, 0.1, '-');
xc = r(1) + r(3) / 2; y = r(2) + r(4) - 0.28;
text(ax, xc, y, C{1}, 'FontWeight', 'bold', 'FontSize', K.fsBox, 'Color', ec, ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
n = numel(C) - 1;
if nargin < 6 || isempty(gaps), gaps = [0.46, K.step * ones(1, n - 1)]; end
for i = 1:n
    y = y - gaps(i);
    fw_text_(ax, xc, y, C{i + 1}, K, 'center');
end
end

function h = fw_text_(ax, x, y, s, K, ha, fs)
if contains(s, '$')
    if nargin < 7, fs = K.fsEq; else, fs = fs + 0.7; end
    h = text(ax, x, y, s, 'Interpreter', 'latex', 'FontSize', fs);
else
    if nargin < 7, fs = K.fsBody; end
    h = text(ax, x, y, s, 'Interpreter', 'tex', 'FontSize', fs);
end
set(h, 'HorizontalAlignment', ha, 'VerticalAlignment', 'middle', 'Color', K.ink);
end

function fw_arrow_(ax, pts, K, col, lw)
if nargin < 4, col = [0.3 0.3 0.3]; end
if nargin < 5, lw = 0.7; end
L = 0.17; Wd = 0.075;
tip = pts(end, :); u = tip - pts(end - 1, :); u = u / norm(u); nr = [-u(2) u(1)];
base = tip - L * u;
plot(ax, [pts(1:end - 1, 1); base(1)], [pts(1:end - 1, 2); base(2)], '-', 'Color', col, 'LineWidth', lw);
patch(ax, [tip(1), base(1) + Wd * nr(1), base(1) - Wd * nr(1)], ...
    [tip(2), base(2) + Wd * nr(2), base(2) - Wd * nr(2)], col, 'EdgeColor', 'none');
end

function fw_node_(ax, c, r, lab, kind, dashed)
ls = '-'; if dashed, ls = '--'; end
ec = [0.2 0.2 0.2];
if strcmp(kind, 'det')
    patch(ax, c(1) + r * [0 1 0 -1], c(2) + r * [1 0 -1 0], 'w', 'EdgeColor', ec, 'LineWidth', 0.6, 'LineStyle', ls);
else
    fc = 'w'; if strcmp(kind, 'obs'), fc = [0.82 0.82 0.82]; end
    rectangle(ax, 'Position', [c - r, 2 * r, 2 * r], 'Curvature', [1 1], 'FaceColor', fc, ...
        'EdgeColor', ec, 'LineWidth', 0.6, 'LineStyle', ls);
end
text(ax, c(1), c(2), lab, 'Interpreter', 'latex', 'FontSize', 7.4, 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'middle', 'Color', [0.1 0.1 0.1]);
end

function fw_edge_(ax, a, b, ra, rb, K)
u = (b - a) / norm(b - a);
fw_arrow_(ax, [a + (ra + 0.02) * u; b - (rb + 0.03) * u], K, [0.2 0.2 0.2], 0.55);
end

function fw_stub_(ax, from, to, labpos, K)
fw_arrow_(ax, [from; to], K, [0.45 0.45 0.45], 0.5);
text(ax, labpos(1), labpos(2), '$\mathbf{c}_k$', 'Interpreter', 'latex', 'FontSize', 6.2, ...
    'Color', [0.35 0.35 0.35], 'VerticalAlignment', 'middle');
end

% ======================================================================
function fig_states(P)
% Filtered states of the two test units shown in the forecast example, computed
% with the saved fits and the unchanged functions of the evaluated code.
f0=fullfile(P.cache,'states_extract.mat');if ~isfile(f0),states_extract(P,f0);end
S=load(f0);A=S.A;W=S.W;V=S.V;cB=[.45 .45 .45];f=figure('Visible','off','Units','centimeters','Position',[2 2 P.W2 14.2],'PaperUnits','centimeters','PaperSize',[P.W2 14.2]);
tl=tiledlayout(f,3,2,'TileSpacing','compact','Padding','compact');
ax=nexttile(tl);h=panel(ax,P,A.t,A.trueD,A.D,[0 1],'Damage','(a) S1 unit: fatigue clock');legend(ax,h,{'Simulated','Filtered mean','90% posterior band'},'Box','off','Location','northwest');
ax=nexttile(tl);panel(ax,P,A.t,A.trueB,A.B(:,[1 1 1]),[-3 3],'Nuisance (standardised)','(b) S1 unit: reversible nuisance');plot(ax,xlim(ax),[0 0],'-','Color',cB,'LineWidth',.5);ax.YTick=-3:3;ax.YTickLabel=strrep(compose('%d',-3:3),'-',P.minus);
ax=nexttile(tl);panel(ax,P,W.t,W.trueF,W.F,[0 1],'Damage',sprintf('(c) S7, fleet %d: fatigue clock',W.fleet));
ax=nexttile(tl);panel(ax,P,W.t,W.trueW,W.W,[0 1],'Damage',sprintf('(d) S7, fleet %d: wear clock',W.fleet));
ax=nexttile(tl);panel(ax,P,V.t,V.trueF,V.F,[0 1],'Damage',sprintf('(e) S7, fleet %d: fatigue clock',V.fleet));xlabel(ax,'Operating time (h)');
ax=nexttile(tl);panel(ax,P,V.t,V.trueW,V.W,[0 1],'Damage',sprintf('(f) S7, fleet %d: wear clock',V.fleet));xlabel(ax,'Operating time (h)');
exportgraphics(f,fullfile(P.fig,'Fig_states.pdf'),'ContentType','vector','BackgroundColor','white','Padding',4);exportgraphics(f,fullfile(P.fig,'Fig_states.png'),'Resolution',300,'BackgroundColor','white','Padding',4);close(f);
c=@(x,q)mean(q(:,2)<=x & x<=q(:,3));fprintf('S1 unit %s: life %.0f h, damage error mean |.| %.3f, band holds truth %.2f; nuisance correlation %.2f, band %.2f\n',A.id,A.life,mean(abs(A.D(:,1)-A.trueD)),c(A.trueD,A.D),corr(A.B(:,1),A.trueB),c(A.trueB,A.B));
W=V;fprintf('S7 unit %s: life %.0f h, failed by %s; fatigue error %.3f band %.2f; wear error %.3f band %.2f; P(wear ahead) at start %.2f end %.2f\n',W.id,W.life,W.mode,mean(abs(W.F(:,1)-W.trueF)),c(W.trueF,W.F),mean(abs(W.W(:,1)-W.trueW)),c(W.trueW,W.W),W.pw(1),W.pw(end));
disp(S.T);
end

function h=panel(ax,P,t,truth,q,yl,ylab,ttl)
hold(ax,'on');h(3)=fill(ax,[t;flipud(t)],[q(:,2);flipud(q(:,3))],P.cKIwash*.93,'EdgeColor','none');h(1)=plot(ax,t,truth,'-','Color',P.ink,'LineWidth',1.3);h(2)=plot(ax,t,q(:,1),'-','Color',P.cKI,'LineWidth',1.1);
set(ax,'XLim',[0 max(t)],'YLim',yl,'XColor',P.ink2,'YColor',P.ink2);ylabel(ax,ylab);x=title(ax,ttl,'FontWeight','bold');x.Color=[.1 .1 .1];ax.TitleHorizontalAlignment='left';
end

function states_extract(P,file)
[~,cl]=evaluated_code(P); %#ok<ASGLU>
R=load(fullfile(P.runA,'Results.mat'),'R');c=R.R.config;PR=R.R.predictions;clear R
rows=cell(0,6);
T=readtable(fullfile(P.cache,'attribution_fleets.csv'),'TextType','string');z=T.fleet(T.scenario==7 & T.selected=="competing" & T.attributedWearFailures>=12);fleet=[1 1 min(z)]; % third row: first S7 fleet whose clocks match the simulated mechanisms
PR=PR(strcmp(PR.method,'PI_DSSDM') & strcmp(PR.policy,'planned') & PR.available & isfinite(PR.trueRUL_h),:);
for k=1:3
 law={'fatigue_matched','mech_wear_preload','mech_wear_preload'};law=law{k};ss=find(strcmp(c.scenarios,law));units=KI_states_copy({'generate_fleet',c,law,c.seed+100000*fleet(k)+1009*ss});
 Q=PR(strcmp(PR.law,law) & PR.replicate==fleet(k),:);Q.unit=string(Q.unit);[u,~,i]=unique(Q.unit);n=accumarray(i,1);u0=u(find(n==max(n),1));U=units(strcmp({units.id},u0));
 E=load(fullfile(P.runA,'fleets',sprintf('%s_rep%02d',law,fleet(k)),'fleet_result.mat'),'E');E=E.E;M=E.models{1}.policyModels.planned;cc=c;cc.policies={'planned'};
 % the regenerated unit must be the one that was forecast
 z=Q(Q.unit==u0,:);assert(all(abs(z.trueRUL_h-(U.failureTime-z.origin_h))<1e-6),'Regenerated unit differs from the run');
 K=find(U.t<U.failureTime-1e-6);G=struct('D',zeros(numel(K),3),'B',zeros(numel(K),3),'F',zeros(numel(K),3),'W',zeros(numel(K),3),'pw',nan(numel(K),1));
 for j=1:numel(K)
  H=KI_states_copy({'causal_prefix',U,K(j)});p=KI_states_copy({'model_posterior',M,H,cc});w=p.weights(:)/sum(p.weights);G.D(j,:)=qs(p.D,w);G.B(j,:)=qs(p.B,w);
  if isfield(p,'Df'),G.F(j,:)=qs(p.Df,w);G.W(j,:)=qs(p.Dw,w);G.pw(j)=p.wearAheadProbability;end
 end
 T=U.truth;G.t=U.t(K);G.id=char(u0);G.life=U.failureTime;G.trueD=T.D(K);G.trueB=T.B(K)/c.truthBsd;G.fleet=fleet(k);G.mode='fatigue';
 if k>1,G.trueF=T.fatigue(K);G.trueW=T.wear(K);G.mode=T.failureMode;end
 if k==1,A=G;elseif k==2,W=G;else,V=G;end %#ok<NASGU>
 % the posterior at an origin must reproduce the damage estimate stored by the run
 s=PR(strcmp(PR.unit,u0) & strcmp(PR.method,'PI_DSSDM') & strcmp(PR.policy,'planned') & PR.replicate==fleet(k) & strcmp(PR.law,law),:);[~,jj]=ismember(round(s.origin_h,6),round(G.t,6));fprintf('%s: stored damage estimates %s, recomputed %s\n',u0,mat2str(round(s.estimatedD',5)),mat2str(round(G.D(jj,1)',5)));
 % all test units of the fleet: error of the damage estimate at the forecast origins
 s=PR(strcmp(PR.method,'PI_DSSDM') & strcmp(PR.policy,'planned') & PR.replicate==fleet(k) & strcmp(PR.law,law) & PR.available,:);e=nan(height(s),1);
 for r=1:height(s),u1=units(strcmp({units.id},s.unit{r}));e(r)=s.estimatedD(r)-interp1(u1.t,u1.truth.D,s.origin_h(r));end
 rows(end+1,:)={law,height(s),mean(abs(e)),mean(e),max(abs(e)),numel(unique(s.unit))}; %#ok<AGROW>
end
T=cell2table(rows,'VariableNames',{'law','forecasts','meanAbsDamageError','meanDamageError','largest','units'});save(file,'A','W','V','T');
end

function q=qs(x,w) % mean, 5% and 95% quantiles of a weighted sample
[x,o]=sort(x(:));w=w(o);F=cumsum(w)-w/2;[F,i]=unique(F);q=[sum(w.*x) interp1(F,x(i),[.05 .95],'linear','extrap')];q(2)=max(q(2),x(1));q(3)=min(q(3),x(end));
end

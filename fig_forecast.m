% FIG_FORECAST  Figure 5 of the paper: forecasts for 2024-2025.
% Needs fig_forecast_data.mat in the same folder. No toolboxes required.
% Saves fig_forecast.pdf (vector graphics).
clear; close all; addpath(fullfile(fileparts(mfilename('fullpath')),'core'));
f = fullfile(results_folder(),'fig_forecast_data.mat'); if ~exist(f,'file'), f = 'fig_forecast_data.mat'; end   % own results, or the stored results of the paper
D = load(f);

blue = [37 125 224]/255; orange = [244 114 48]/255; gray = [.53 .53 .53]; fs = 10;
light = @(c,a) 1-a*(1-c);                                  % light version of a colour
band = @(t,lo,hi,c) fill([t; flipud(t)], [lo'; flipud(hi')], c, 'EdgeColor','none');

fig = figure('Color','w','Units','centimeters','Position',[2 2 19 9.5]);

% (a) two of the 26 forecasts: median, 50% and 90% intervals (rows of q: 5, 25, 50, 75, 95%)
ax1 = axes('Position',[.09 .30 .49 .62]); hold on
band(D.t1, D.q1(1,:), D.q1(5,:), light(blue,.15));   band(D.t2, D.q2(1,:), D.q2(5,:), light(orange,.15));
band(D.t1, D.q1(2,:), D.q1(4,:), light(blue,.35));   band(D.t2, D.q2(2,:), D.q2(4,:), light(orange,.35));
h1 = plot(D.t1, D.q1(3,:), '-','Color',blue,'LineWidth',1.4);
h2 = plot(D.t2, D.q2(3,:), '-','Color',orange,'LineWidth',1.4);
h3 = plot(D.t_rep, D.rep, 'o','MarkerSize',2,'Color',[.2 .2 .2],'MarkerFaceColor',[.2 .2 .2]);
tk = datenum([2023 2024 2024 2025 2025 2026],[7 1 7 1 7 1],1);
set(ax1,'YScale','log','YLim',[40 60000],'YTick',[100 1000 10000],'XLim',[datenum(2023,5,1) datenum(2026,1,20)],'XTick',tk, ...
    'XTickLabel',{'Jul 23','Jan 24','Jul 24','Jan 25','Jul 25','Jan 26'},'FontSize',fs,'Layer','top','Box','off','TickDir','out');
ylabel('Cases per week'); title('(a)','FontWeight','normal')
legend([h1 h2 h3],{'issued 31 Dec 2023','issued 28 Dec 2024','reported'},'Location','northeast','FontSize',8); legend boxoff

% (b) forecast error by horizon
ax2 = axes('Position',[.68 .43 .30 .49]); hold on
x = D.horizon;
g1 = plot(x, D.crps_main, '-','Color',blue,'LineWidth',1.4);
g2 = plot(x, D.crps_noeta,':','Color',blue,'LineWidth',1.4);
g3 = plot(x, D.crps_arma, '-','Color',[.13 .13 .13],'LineWidth',1.4);
g4 = plot(x, D.crps_clim, '-','Color',gray,'LineWidth',1.4);
g5 = plot(x, D.crps_rw,   '--','Color',gray,'LineWidth',1.4);
v = D.crps_lstm; v(v > 1) = NaN;                            % values above 1 lie outside the axes
g6 = plot(x, v, '-','Color',orange,'LineWidth',1.4);
set(ax2,'XLim',[1 52],'YLim',[0 1],'XTick',10:10:50,'FontSize',fs,'Box','off','TickDir','out');
xlabel('Forecast horizon (weeks)'); ylabel('CRPS (log scale)'); title('(b)','FontWeight','normal')
lg = legend([g1 g2 g3 g4 g5 g6],{'this model','without control','ARIMA with harmonics','seasonal average','random walk','SIR with LSTM'},'FontSize',8);
set(lg,'Position',[.68 .02 .28 .25]); legend boxoff

if exist('exportgraphics','file') || exist('exportgraphics','builtin')
    exportgraphics(fig,'fig_forecast.pdf','ContentType','vector');
else
    set(fig,'PaperUnits','centimeters','PaperSize',[19 9.5],'PaperPosition',[0 0 19 9.5]); print(fig,'fig_forecast.pdf','-dpdf');
end

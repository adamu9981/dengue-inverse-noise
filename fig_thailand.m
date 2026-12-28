% FIG_THAILAND  Figure 4 of the paper: fit to Thailand, 2016-2023.
% Needs fig_thailand_data.mat in the same folder. No toolboxes required.
% Saves fig_thailand.pdf (vector graphics).
clear; close all; addpath(fullfile(fileparts(mfilename('fullpath')),'core'));
f = fullfile(results_folder(),'fig_thailand_data.mat'); if ~exist(f,'file'), f = 'fig_thailand_data.mat'; end   % own results, or the stored results of the paper
D = load(f);

blue = [37 125 224]/255;  lightblue = [211 229 249]/255;
orange = [244 114 48]/255; lightorange = [252 220 203]/255;  gray = [.53 .53 .53];
fs = 10; years = 2016:2024; tk = datenum(years,1,1); xl = [datenum(2015,12,15) datenum(2024,1,15)];
band = @(t,q,c) fill([t; flipud(t)], [q(1,:)'; flipud(q(3,:)')], c, 'EdgeColor','none');

fig = figure('Color','w','Units','centimeters','Position',[2 2 19 14.5]);

% (a) reported and fitted cases
ax1 = axes('Position',[.10 .70 .50 .24]); hold on
u = D.used == 1;
h1 = plot(D.t_cases(u), D.cases(u)/1e3, 'o','MarkerSize',2,'Color',gray,'MarkerFaceColor',gray);
h2 = plot(D.t_cases(~u), D.cases(~u)/1e3, 'o','MarkerSize',2.5,'Color',[.7 .7 .7]);
h3 = plot(D.t_fit, D.fitted/1e3, '-','Color',blue,'LineWidth',1.1);
ylim([0 9]); ylabel({'Cases per week','(thousands)'}); title('(a)','FontWeight','normal')
legend([h1 h2 h3],{'reported','not used','fitted'},'Location','northwest','FontSize',8); legend boxoff

% (b) uncontrolled noise
ax2 = axes('Position',[.10 .40 .50 .21]); hold on
band(D.t_noise, D.noise, lightorange);
plot(xl,[0 0],'-','Color',[.6 .6 .6]);
plot(D.t_noise, D.noise(2,:), '-','Color',orange,'LineWidth',1.1);
ylabel('Uncontrolled noise y'); title('(b)','FontWeight','normal')

% (c) reduction of vector abundance by control
ax3 = axes('Position',[.10 .10 .50 .21]); hold on
band(D.t_control, D.control, lightblue);
plot(D.t_control, D.control(2,:), '-','Color',blue,'LineWidth',1.1);
ylim([0 100]); ylabel({'Reduction by','control (%)'}); title('(c)','FontWeight','normal')

for a = [ax1 ax2 ax3]
    set(a,'XLim',xl,'XTick',tk,'XTickLabel',cellstr(num2str(years')),'FontSize',fs,'Layer','top','Box','off','TickDir','out');
end
set([ax1 ax2],'XTickLabel',{});                           % years are shown below panel (c) only

% (d) posterior samples and Hopf curves
ax4 = axes('Position',[.70 .40 .28 .54]); hold on
c = D.cycles == 1;
p1 = plot(D.recovery(~c), D.effect(~c), '.','MarkerSize',5,'Color',[130 180 238]/255);
p2 = plot(D.recovery(c), D.effect(c), '^','MarkerSize',3.5,'Color',orange,'MarkerFaceColor',orange);
p3 = plot(D.hopf100(1,:),  D.hopf100(2,:),  'k:', 'LineWidth',1.2);
p4 = plot(D.hopf365(1,:),  D.hopf365(2,:),  'k-', 'LineWidth',1.2);
p5 = plot(D.hopf1000(1,:), D.hopf1000(2,:), 'k--','LineWidth',1.2);
set(ax4,'XScale','log','XLim',[20 400],'YLim',[0 2.6],'XTick',[20 50 100 200 400], ...
    'XTickLabel',{'20','50','100','200','400'},'XMinorTick','off','FontSize',fs,'Box','off','TickDir','out');
xlabel('Vector recovery time 1/\theta (days)'); ylabel('Control effect E'); title('(d)','FontWeight','normal')
lg = legend([p1 p2 p3 p4 p5],{'stable','cycles','Hopf, \tau_c = 100 d','Hopf, \tau_c = 365 d','Hopf, \tau_c = 1000 d'},'FontSize',9);
set(lg,'Position',[.70 .09 .26 .19]); legend boxoff

if exist('exportgraphics','file') || exist('exportgraphics','builtin')
    exportgraphics(fig,'fig_thailand.pdf','ContentType','vector');
else
    set(fig,'PaperUnits','centimeters','PaperSize',[19 14.5],'PaperPosition',[0 0 19 14.5]); print(fig,'fig_thailand.pdf','-dpdf');
end

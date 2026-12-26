% plt_benchmark_Torne1991Fig3.m

close all;
clear;
clc;

% SM data
load('./bosk_data/boskData_sm.mat');
kk0_sm = kk0;
wr_norm_sm = real(ww)/wcs(1);
wi_norm_sm = imag(ww)/wcs(1);


% load data
load('./bosk_data/beamMode_sm.mat');
k0_sm = pas;
w1_sm = wws(:,1,1);
w2_sm = wws(:,1,2);
w3_sm = wws(:,1,3);
w4_sm = wws(:,1,4);

% Xie2019BO report case 3
load('./Xie2019BO_data/beamMode_Xie2019BO_reportCase3.mat');
k0_xie19 = pas;
w1_xie19 = wws(:,1,1);
w2_xie19 = wws(:,1,2);
w3_xie19 = wws(:,1,3);
w4_xie19 = wws(:,1,4);

%% SM data (kappa=2)
load('./bosk_data/boskData_sk2.mat');
kk0_sk2 = kk0;
wr_norm_sk2 = real(ww)/wcs(1);
wi_norm_sk2 = imag(ww)/wcs(1);


% load SK data (kappa=2)
load('./bosk_data/beamMode_sk2.mat');
k0_sk2 = pas;
w1_sk2 = wws(:,1,1);
w2_sk2 = wws(:,1,2);
w3_sk2 = wws(:,1,3);
w4_sk2 = wws(:,1,4);

%%
pltc=[0.0  1.0  0.0 % different colors
  1.0  0.0  0.0
  0.2  0.2  1.0
  0.8  0.8  0.0
  1.0  0.6  0.0
  0.9  0.0  0.9
  0.0  0.8  0.8
  0.0  0.0  0.0
  0.6  0.0  0.0
  0.4  0.7  0.4 
  0.0  0.0  0.5 
  0.6  0.0  0.6 
  0.0  0.5  1.0
  ];


%% plots
h=figure('unit','normalized','Position',[0.01 0.45 0.65 0.68],'DefaultAxesFontSize',20);
% ha = tight_subplot(2,2,[.05 .02],[0.12 0.03],[0.09 0.05]);
% ha = tight_subplot(2,1,[0.065 .03],[0.12 0.03],[0.19 0.05]);
ha = tight_subplot(2,2,[0.02, 0.02],[0.12, 0.08],[0.09, 0.05]);  % 上边距改为0.08

%% plt SM
axes(ha(1)); 
% BO-SK results
h1 = plot(k0_sm,real(w1_sm),'-','Color',pltc(1,:),'linewidth',4,'DisplayName','\textbf{Branch 1}'); 
hold on;
h2 = plot(k0_sm,real(w2_sm),'-','Color',pltc(2,:),'linewidth',4,'DisplayName','\textbf{Branch 2}'); 
h3 = plot(k0_sm,real(w4_sm),'-','Color',pltc(3,:),'linewidth',4,'DisplayName','\textbf{Branch 3}'); 
h4 = plot(k0_sm,real(w3_sm),'-','Color',pltc(4,:),'linewidth',4,'DisplayName','\textbf{Branch 4}'); 
%
% to benchmark the bm real part curve from Xie2019 BO report case 03
h5 = plot(k0_xie19,real(w1_xie19),'k--','Markersize',10,'linewidth',3,'DisplayName','\textbf{BO(Xie2019)}');
plot(k0_xie19,real(w2_xie19),'k--','Markersize',10,'linewidth',4);
plot(k0_xie19,real(w3_xie19),'k--','Markersize',10,'linewidth',4);
plot(k0_xie19,real(w4_xie19),'k--','Markersize',10,'linewidth',4);
%
h1_gray = plot(kk0_sm,wr_norm_sm,'.','Color', [0.7 0.7 0.7]);
uistack(h1_gray, 'bottom'); 
%
ylabel('$\omega_r/\omega_{ci}$','Fontsize',33,'Interpreter','latex');
%
lgd = legend([h1,h2,h3,h4,h5],'Interpreter','latex','FontSize',20,'Location','best');
% legend('boxoff');
lgd.Location = 'northoutside';   % 放到图顶部
lgd.Orientation = 'horizontal';  % 横向排列
lgd.FontSize = 25; 
legend('boxoff');

%
xlim([0.0,1.0]);
ylim([-1.0,2.0]);
set(ha(1),'XTickLabel',''); 
set_XY_Tick;
text(0.1,0.9,'(a)',...
    'Units','normalized',...
    'FontSize',40,...
    'FontName','Times New Roman',...
    'FontWeight','bold');
% grid on;

% subplot(2,1,2);
axes(ha(3)); 
% BO-SK results
plot(k0_sm,imag(w1_sm),'-','Color',pltc(1,:),'linewidth',4); 
hold on;
plot(k0_sm,imag(w2_sm),'-','Color',pltc(2,:),'linewidth',4); 
plot(k0_sm,imag(w4_sm),'-','Color',pltc(3,:),'linewidth',4); 
plot(k0_sm,imag(w3_sm),'-','Color',pltc(4,:),'linewidth',4); 
%
% to benchmark the bm real part curve from Xie2019 BO report case 03
plot(k0_xie19,imag(w1_xie19),'k--','Markersize',10,'linewidth',4);
plot(k0_xie19,imag(w2_xie19),'k--','Markersize',10,'linewidth',4);
plot(k0_xie19,imag(w3_xie19),'k--','Markersize',10,'linewidth',4);
plot(k0_xie19,imag(w4_xie19),'k--','Markersize',10,'linewidth',4);
%
h3_gray = plot(kk0_sm,wi_norm_sm,'.','Color', [0.7 0.7 0.7]);
uistack(h3_gray, 'bottom'); 
%
ylabel('$\omega_i/\omega_{ci}$','Fontsize',33,'Interpreter','latex');
xlabel('$ck/\omega_{pi}$','Fontsize',33,'Interpreter','latex');
%
% legend([h1,h2,h3,h4,h5],...
%        'Interpreter','latex','FontSize',20,'Location','best');
% legend('boxoff');
set_XY_Tick;
%
xlim([0.0,1.0]);
ylim([-1.0,0.3]);

text(0.1,0.15,'(c)',...
    'Units','normalized',...
    'FontSize',40,...
    'FontName','Times New Roman',...
    'FontWeight','bold');
% grid on;

%% plt kappa=2
axes(ha(2)); 
% BO-SK results
plot(k0_sk2,real(w1_sk2),'-','Color',pltc(1,:),'linewidth',4); 
hold on;
plot(k0_sk2,real(w3_sk2),'-','Color',pltc(2,:),'linewidth',4); 
plot(k0_sk2,real(w2_sk2),'-','Color',pltc(3,:),'linewidth',4); 
plot(k0_sk2,real(w4_sk2),'-','Color',pltc(4,:),'linewidth',4); 
%
h2_gray = plot(kk0_sk2,wr_norm_sk2,'.','Color', [0.7 0.7 0.7]);
uistack(h2_gray, 'bottom'); 
%
% ylabel('$\omega_r/\Omega_{i}$','Fontsize',33,'Interpreter','latex');
% legend('BO-SK(SM, branch 1)','BO-SK(SM, branch 2)', ...
%        'BO-SK(SM, branch 3)','BO-SK(SM, branch 4)', ...
%        'BO(Xie2019)',...
%        'Interpreter','latex','FontSize',20,'Location','best');
% legend('boxoff');
xlim([0.0,1.0]);
ylim([-1.0,2.0]);
set(ha(2),'XTickLabel',''); 
set(ha(2),'YTickLabel',''); 
set_XY_Tick;
text(0.1,0.9,'(b)',...
    'Units','normalized',...
    'FontSize',40,...
    'FontName','Times New Roman',...
    'FontWeight','bold');


% subplot(2,1,2);
axes(ha(4)); 
% BO-SK results
h1 = plot(k0_sk2,imag(w1_sk2),'-','Color',pltc(1,:),'linewidth',4,'DisplayName','\textbf{BO-SK(SM, Branch 1)}'); 
hold on;
h2 = plot(k0_sk2,imag(w2_sk2),'-','Color',pltc(2,:),'linewidth',4,'DisplayName','\textbf{BO-SK(SM, Branch 2)}'); 
h3 = plot(k0_sk2,imag(w3_sk2),'-','Color',pltc(3,:),'linewidth',4,'DisplayName','\textbf{BO-SK(SM, Branch 3)}'); 
h4 = plot(k0_sk2,imag(w4_sk2),'-','Color',pltc(4,:),'linewidth',4,'DisplayName','\textbf{BO-SK(SM, Branch 4)}'); 
%
h4_gray = plot(kk0_sk2,wi_norm_sk2,'.','Color', [0.7 0.7 0.7]);
uistack(h4_gray, 'bottom'); 
%
% ylabel('$\omega_i/\Omega_{i}$','Fontsize',33,'Interpreter','latex');
xlabel('$ck/\omega_{pi}$','Fontsize',33,'Interpreter','latex');
%
% legend([h1,h2,h3,h4],...
%        'Interpreter','latex','FontSize',20,'Location','best');
% legend('boxoff');
set_XY_Tick;
set(ha(4),'YTickLabel',''); 
%
xlim([0.0,1.0]);
ylim([-1.0,0.3]);
%
text(0.1,0.15,'(d)',...
    'Units','normalized',...
    'FontSize',40,...
    'FontName','Times New Roman',...
    'FontWeight','bold');

% grid on;

%% save figure
savefig('benchmark_Xie2019BO_ReportCase3.fig');

set(gcf,'Units','inches');
screenposition = get(gcf,'Position');
set(gcf,'PaperPosition',[0 0 screenposition(3:4)],...
  'PaperSize',[screenposition(3:4)]);

% print(gcf,['benchmark_lazar2010Fig2','.eps'],'-depsc');
print(gcf,['benchmark_Xie2019BO_ReportCase3','.pdf'],'-dpdf');

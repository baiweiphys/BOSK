% plt_benchmark_Bai25Fig3.m

close all;
clear;
clc;

%% load data
load('./bosk_data/boskData_ke2.mat');
k0_ke2 = kk0;
wr_ke2 = real(ww)/abs(wcs(1)); % normalized
wi_ke2 = imag(ww)/abs(wcs(1)); % normalized


load('./bosk_data/boskData_ke2_del0dot9.mat');
k0_ke2del9 = kk0;
wr_ke2del9 = real(ww)/abs(wcs(1)); % normalized
wi_ke2del9 = imag(ww)/abs(wcs(1)); % normalized


load('./bosk_data/boskData_ke2_del0dot8.mat');
k0_ke2del8 = kk0;
wr_ke2del8 = real(ww)/abs(wcs(1)); % normalized
wi_ke2del8 = imag(ww)/abs(wcs(1)); % normalized

load('./bosk_data/boskData_ke2_del0dot7.mat');
k0_ke2del7 = kk0;
wr_ke2del7 = real(ww)/abs(wcs(1)); % normalized
wi_ke2del7 = imag(ww)/abs(wcs(1)); % normalized


%% load data
load('./bosk_data/boskData_ki2.mat');
k0_ki2 = kk0;
wr_ki2 = real(ww)/abs(wcs(1)); % normalized
wi_ki2 = imag(ww)/abs(wcs(1)); % normalized

load('./bosk_data/boskData_ki2_del0dot9.mat');
k0_ki2del0dot9 = kk0;
wr_ki2del0dot9 = real(ww)/abs(wcs(1)); % normalized
wi_ki2del0dot9 = imag(ww)/abs(wcs(1)); % normalized

load('./bosk_data/boskData_ki2_del0dot8.mat');
k0_ki2del0dot8 = kk0;
wr_ki2del0dot8 = real(ww)/abs(wcs(1)); % normalized
wi_ki2del0dot8 = imag(ww)/abs(wcs(1)); % normalized

load('./bosk_data/boskData_ki2_del0dot7.mat');
k0_ki2del0dot7 = kk0;
wr_ki2del0dot7 = real(ww)/abs(wcs(1)); % normalized
wi_ki2del0dot7 = imag(ww)/abs(wcs(1)); % normalized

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
h=figure('unit','normalized','Position',[0.01 0.45 0.6 0.8],'DefaultAxesFontSize',20);
ha = tight_subplot(1,2,[0.02 0.02],[0.13 0.08],[0.09 0.05]);
% ha = tight_subplot(2,1,[0.065 .03],[0.12 0.03],[0.19 0.05]);
% subplot(2,1,1);
axes(ha(1)); 
% % BO-SK results
% plot(k0_ke2,wr_ke2,'s','Color',pltc(2,:),'MarkerSize',4); 
% hold on;
% plot(k0_ke4,wr_ke4,'*','Color',pltc(3,:),'MarkerSize',4); 
% plot(k0_ke10,wr_ke10,'o','Color',pltc(4,:),'MarkerSize',4); 
% plot(k0_ke500,wr_ke500,'<','Color',pltc(5,:),'MarkerSize',4); 
plot(k0_ke2(2:2:end),wr_ke2(2:2:end,:),'s','Color',pltc(3,:),'MarkerFaceColor',pltc(3,:),'MarkerSize',7); 
hold on;
plot(k0_ke2del9(2:2:end),wr_ke2del9(2:2:end,:),'p','Color',pltc(5,:),'MarkerFaceColor',pltc(5,:),'MarkerSize',7); 
plot(k0_ke2del8(2:2:end),wr_ke2del8(2:2:end,:),'o','Color',pltc(1,:),'MarkerFaceColor',pltc(1,:),'MarkerSize',7); 
plot(k0_ke2del7(2:2:end),wr_ke2del7(2:2:end,:),'d','Color',pltc(2,:),'MarkerFaceColor',pltc(2,:),'MarkerSize',7); 
%
% to benchmark the bm real part curve from Xie2019 BO report case 03
% plot(k0_xie19,real(w1_xie19),'k--','Markersize',10,'linewidth',3);
xlabel('$k\rho_{ce}$','Fontsize',38,'Interpreter','latex');
ylabel('(a) $\omega_r/|\omega_{ce}|$,\quad (b) $\omega_r/\omega_{ci}$','Fontsize',38,'Interpreter','latex');
% legend('BO-SK(SM, branch 1)','BO-SK(SM, branch 2)', ...
%        'BO-SK(SM, branch 3)','BO-SK(SM, branch 4)', ...
%        'BO(Xie2019)',...
%        'Interpreter','latex','FontSize',20,'Location','best');
% legend('boxoff');
% xlim([0.0,6.0]);
% ylim([1.005,4.25]);
ylim([1.002,5.2]);
% set(ha(1),'XTickLabel',''); 
set_XY_Tick;
%
text(0.06,0.85,'(a)',...
    'Units','normalized',...
    'FontSize',40,...
    'FontName','Times New Roman',...
    'FontWeight','bold');


% subplot(2,1,2);
axes(ha(2)); 
% BO-SK results
plot(k0_ki2(1:2:end),wr_ki2(1:2:end,1),'s','Color',pltc(3,:),'MarkerFaceColor',pltc(3,:),'MarkerSize',7); 
hold on;
plot(k0_ki2del0dot9(1:2:end),wr_ki2del0dot9(1:2:end,1),'p','Color',pltc(5,:),'MarkerFaceColor',pltc(5,:),'MarkerSize',7); 
plot(k0_ki2del0dot8(1:2:end),wr_ki2del0dot8(1:2:end,1),'o','Color',pltc(1,:),'MarkerFaceColor',pltc(1,:),'MarkerSize',7); 
plot(k0_ki2del0dot7(1:2:end),wr_ki2del0dot7(1:2:end,1),'d','Color',pltc(2,:),'MarkerFaceColor',pltc(2,:),'MarkerSize',7); 
%
plot(k0_ki2(1:2:end),wr_ki2(1:2:end,2:end),'s','Color',pltc(3,:),'MarkerFaceColor',pltc(3,:),'MarkerSize',7); 
plot(k0_ki2del0dot9(1:2:end),wr_ki2del0dot9(1:2:end,2:end),'p','Color',pltc(5,:),'MarkerFaceColor',pltc(5,:),'MarkerSize',7); 
plot(k0_ki2del0dot8(1:2:end),wr_ki2del0dot8(1:2:end,2:end),'o','Color',pltc(1,:),'MarkerFaceColor',pltc(1,:),'MarkerSize',7); 
plot(k0_ki2del0dot7(1:2:end),wr_ki2del0dot7(1:2:end,2:end),'d','Color',pltc(2,:),'MarkerFaceColor',pltc(2,:),'MarkerSize',7); 
%
% to benchmark the bm real part curve from Xie2019 BO report case 03
% plot(k0_xie19,imag(w1_xie19),'k--','Markersize',10,'linewidth',3);
xlabel('$k\rho_{ci}$','Fontsize',38,'Interpreter','latex');
% ylabel('$\omega_r/\Omega_{i}$','Fontsize',38,'Interpreter','latex');
% xlim([0.0,6.0]);
% ylim([1.005,4.25]);
ylim([1.002,5.2]);
lgd = legend('\textbf{$\Delta=1$}','\textbf{$\Delta=0.9$}', ...
             '\textbf{$\Delta=0.8$}','\textbf{$\Delta=0.7$}', ...
             'Interpreter','latex','FontSize',20,'Location','best');

lgd.Location = 'northoutside';   % 放到图顶部
lgd.Orientation = 'horizontal';  % 横向排列
lgd.FontSize = 32; 
legend('boxoff');

set(ha(2),'YTickLabel',''); 
set_XY_Tick;
%
text(0.06,0.85,'(b)',...
    'Units','normalized',...
    'FontSize',40,...
    'FontName','Times New Roman',...
    'FontWeight','bold');


% save figure
savefig('benchmark_BernsteinModes_k2delts.fig');

set(gcf,'Units','inches');
screenposition = get(gcf,'Position');
set(gcf,'PaperPosition',[0 0 screenposition(3:4)],...
  'PaperSize',[screenposition(3:4)]);

% print(gcf,['benchmark_lazar2010Fig2','.eps'],'-depsc');
print(gcf,['benchmark_BernsteinModes_k2delts','.pdf'],'-dpdf');

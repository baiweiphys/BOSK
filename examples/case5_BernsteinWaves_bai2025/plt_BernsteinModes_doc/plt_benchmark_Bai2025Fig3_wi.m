% plt_benchmark_Bai25Fig3.m

close all;
clear;
clc;

%% load data
load('./bosk_data/boskData_ke2.mat');
k0_ke2 = kk0;
wr_ke2 = real(ww)/abs(wcs(1)); % normalized
log10_wi_ke2 = log10(abs(imag(ww))/abs(wcs(1))); % normalized


load('./bosk_data/boskData_ke4dot8.mat');
k0_ke4 = kk0;
wr_ke4 = real(ww)/abs(wcs(1)); % normalized
log10_wi_ke4 = log10(abs(imag(ww))/abs(wcs(1))); % normalized


load('./bosk_data/boskData_ke10dot4.mat');
k0_ke10 = kk0;
wr_ke10 = real(ww)/abs(wcs(1)); % normalized
log10_wi_ke10 = log10(abs(imag(ww))/abs(wcs(1))); % normalized

load('./bosk_data/boskData_ke500.mat');
k0_ke500 = kk0;
wr_ke500 = real(ww)/abs(wcs(1)); % normalized
log10_wi_ke500 = log10(abs(imag(ww))/abs(wcs(1))); % normalized


%% load data
load('./bosk_data/boskData_ki2.mat');
k0_ki2 = kk0;
wr_ki2 = real(ww)/abs(wcs(1)); % normalized
log10_wi_ki2 = log10(abs(imag(ww))/abs(wcs(1))); % normalized


load('./bosk_data/boskData_ki4dot8.mat');
k0_ki4 = kk0;
wr_ki4 = real(ww)/abs(wcs(1)); % normalized
log10_wi_ki4 = log10(abs(imag(ww))/abs(wcs(1))); % normalized


load('./bosk_data/boskData_ki10dot4.mat');
k0_ki10 = kk0;
wr_ki10 = real(ww)/abs(wcs(1)); % normalized
log10_wi_ki10 = log10(abs(imag(ww))/abs(wcs(1))); % normalized

load('./bosk_data/boskData_ki500.mat');
k0_ki500 = kk0;
wr_ki500 = real(ww)/abs(wcs(1)); % normalized
log10_wi_ki500 = log10(abs(imag(ww))/abs(wcs(1))); % normalized

%% Data from Bai & Xie (2025), Comput. Phys. Commun., Fig. 3.
load('./bokm_data/saveData_BernsteinModes_deg90_BM8.mat');
kk_electronBM8 = pas;
for ii=1:4
    ww(:,ii) = wws(:,1,ii);
end
realw_electronBM8 = real(ww);
log10_imagw_electronBM8 = log10(imag(ww));

%
load('./bokm_data/saveData_BernsteinModes_ion_deg90_BM8.mat');
kk_ionBM8 = pas;
for ii=1:4
    ww(:,ii) = wws(:,1,ii);
end
realw_ionBM8 = real(ww);
log10_imagw_ionBM8 = log10(imag(ww));


%
load('./bokm_data/saveData_BernsteinModes_deg90_BK2.mat');
kk_electronBK2 = pas;
for ii=1:4
    ww(:,ii) = wws(:,1,ii);
end
realw_electronBK2 = real(ww);
log10_imagw_electronBK2 = log10(imag(ww));

%
load('./bokm_data/saveData_BernsteinModes_ion_deg90_BK2.mat');
kk_ionBK2 = pas;
for ii=1:4
    ww(:,ii) = wws(:,1,ii);
end
realw_ionBK2 = real(ww);
log10_imagw_ionBK2 = log10(imag(ww));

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
h=figure('unit','normalized','Position',[0.01 0.45 0.65 0.6],'DefaultAxesFontSize',20);
ha = tight_subplot(1,2,[0.02 0.02],[0.13 0.08],[0.09 0.05]);
% ha = tight_subplot(2,1,[0.065 .03],[0.12 0.03],[0.19 0.05]);
% subplot(2,1,1);
axes(ha(1)); 
% % BO-SK results
plot(k0_ke2,log10_wi_ke2,'+','Color',pltc(3,:),'MarkerSize',12,'LineWidth',2); 
hold on; 
plot(k0_ki2,log10_wi_ke4,'*','Color',pltc(5,:),'MarkerSize',12,'LineWidth',2); 
plot(k0_ki2(1:3:end),log10_wi_ke10(1:3:end,:),'x','Color',pltc(1,:),'MarkerSize',12,'LineWidth',2); 
plot(k0_ki2(1:3:end),log10_wi_ke500(1:3:end,:),'.','Color',pltc(2,:),'MarkerSize',12,'LineWidth',2);

%
% to benchmark the bm real part curve from Xie2019 BO report case 03
% plot(k0_xie19,real(w1_xie19),'k--','Markersize',10,'linewidth',3);
xlabel('$k\rho_{ce}$','Fontsize',38,'Interpreter','latex');
ylabel('(a) $\log_{10}(|\omega_i|/|\omega_{ce}|)$,\quad (b) $\log_{10}(|\omega_i|/\omega_{ci})$','Fontsize',30,'Interpreter','latex');
% legend('BO-SK(SM, branch 1)','BO-SK(SM, branch 2)', ...
%        'BO-SK(SM, branch 3)','BO-SK(SM, branch 4)', ...
%        'BO(Xie2019)',...
%        'Interpreter','latex','FontSize',20,'Location','best');
% legend('boxoff');
% xlim([0.0,6.0]);
% ylim([-40,-10]);
% set(ha(1),'XTickLabel',''); 
set_XY_Tick;
%
text(0.1,0.95,'(a)',...
    'Units','normalized',...
    'FontSize',40,...
    'FontName','Times New Roman',...
    'FontWeight','bold');

% subplot(2,1,2);
axes(ha(2)); 
% BO-SK results
plot(k0_ke2,log10_wi_ki2(:,1),'+','Color',pltc(3,:),'MarkerSize',12,'LineWidth',2); 
hold on; 
plot(k0_ki2,log10_wi_ki4(:,1),'*','Color',pltc(5,:),'MarkerSize',12,'LineWidth',2); 
plot(k0_ki2(1:3:end),log10_wi_ki10(1:3:end,1),'x','Color',pltc(1,:),'MarkerSize',12,'LineWidth',2); 
plot(k0_ki2(1:3:end,1),log10_wi_ki500(1:3:end,1),'.','Color',pltc(2,:),'MarkerSize',12,'LineWidth',2);
%
plot(k0_ke2,log10_wi_ki2(:,2:end),'+','Color',pltc(3,:),'MarkerSize',12,'LineWidth',2); 
plot(k0_ki2,log10_wi_ki4(:,2:end),'*','Color',pltc(5,:),'MarkerSize',12,'LineWidth',2); 
plot(k0_ki2(1:3:end),log10_wi_ki10(1:3:end,2:end),'x','Color',pltc(1,:),'MarkerSize',12,'LineWidth',2); 
plot(k0_ki2(1:3:end),log10_wi_ki500(1:3:end,2:end),'.','Color',pltc(2,:),'MarkerSize',12,'LineWidth',2);
%
% to benchmark the bm real part curve from Xie2019 BO report case 03
% plot(k0_xie19,imag(w1_xie19),'k--','Markersize',10,'linewidth',3);
xlabel('$k\rho_{ci}$','Fontsize',38,'Interpreter','latex');
% ylabel('$\omega_r/\Omega_{i}$','Fontsize',38,'Interpreter','latex');
% xlim([0.0,6.0]);
% ylim([1.005,4.25]);
lgd = legend('\textbf{$\kappa=2$}','\textbf{$\kappa=4.8$}', ...
             '\textbf{$\kappa=10.4$}','\textbf{$\kappa=500$}', ...
             'Interpreter','latex','FontSize',20,'Location','best');
%
lgd.Location = 'northoutside';   % 放到图顶部
lgd.Orientation = 'horizontal';  % 横向排列
lgd.FontSize = 32; 
legend('boxoff');

set(ha(2),'YTickLabel',''); 
set_XY_Tick;
%
text(0.1,0.95,'(b)',...
    'Units','normalized',...
    'FontSize',40,...
    'FontName','Times New Roman',...
    'FontWeight','bold');


% save figure
savefig('benchmark_BernsteinModes_wi.fig');

set(gcf,'Units','inches');
screenposition = get(gcf,'Position');
set(gcf,'PaperPosition',[0 0 screenposition(3:4)],...
  'PaperSize',[screenposition(3:4)]);

% print(gcf,['benchmark_lazar2010Fig2','.eps'],'-depsc');
print(gcf,['benchmark_BernsteinModes_wi','.pdf'],'-dpdf');

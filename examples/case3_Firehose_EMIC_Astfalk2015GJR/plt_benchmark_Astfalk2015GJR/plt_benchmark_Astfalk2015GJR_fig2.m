% plot_benchmark_Astfalk2015Fig2.m

close all;
clear;
clc;

% load data
load('./bosk_data/Astfalk2015Fig2_ke301ki2.mat');
w_ke301ki2 = wws;
k0_ke301ki2 = pas;
%
load('./bosk_data/Astfalk2015Fig2_bm.mat');
w_bm = wws;
k0_bm = pas;

%% Load csv file
% load csv file of Astfalk2015Fig2
wr = csvread('./Astfalk2015GJR_data/Astfalk2015Fig2_wr.csv',1,0);
wi = csvread('./Astfalk2015GJR_data/Astfalk2015Fig2_wi.csv',1,0);
%
kr_Astfalk2015Fig2 = wr(:,1);
wr_ke301ki2_Astfalk2015Fig2 = wr(:,2);
wr_bm_Astfalk2015Fig2 = wr(:,3);
%
ki_Astfalk2015Fig2 = wi(:,1);
wi_ke301ki2_Astfalk2015Fig2 = wi(:,2);
wi_bm_Astfalk2015Fig2 = wi(:,3);

%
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
h=figure('unit','normalized','Position',[0.01 0.45 0.35 0.6],'DefaultAxesFontSize',20);
ha = tight_subplot(2,1,[0.03 .03],[0.12 0.03],[0.19 0.05]);
% subplot(2,1,1);
axes(ha(1)); 
% to benchmark the bm real part curve from Astfalk2015 Fig2
plot(k0_ke301ki2,real(w_ke301ki2),'-','Color',pltc(1,:),'linewidth',4); 
hold on;
plot(k0_bm,real(w_bm),'-','Color',pltc(2,:),'linewidth',4); 
%
% to benchmark the pbk real part curve from Astfalk2015 Fig2
plot(kr_Astfalk2015Fig2,wr_ke301ki2_Astfalk2015Fig2,'k--','Markersize',10,'linewidth',4);
plot(kr_Astfalk2015Fig2,wr_bm_Astfalk2015Fig2,'k--','Markersize',10,'linewidth',4);
ylabel('$\omega_r/\omega_{ci}$','Fontsize',33,'Interpreter','latex');
% xlabel('k\rho_{ce}');
xlim([0.11, 1.5]);
ylim([0.2, 0.8]);
legend('BO-SK($\kappa_e\rightarrow\infty,\kappa_i=2$)',...
       'BO-SK($\kappa_{e,i}\rightarrow\infty$)', ...
       'Astfalk(2015)',...
       'Interpreter','latex','FontSize',21,'Location','best');
% legend('BO-SK($\kappa_e=\kappa_i=8$)','BO-SK($\kappa_e=4,\kappa_i=5$)', ...
%         'Interpreter','latex','FontSize',20,'Location','best');
legend('boxoff');
% ylim([-0.1,0.5]);
set(ha(1),'XTickLabel',''); 
set_XY_Tick;

% subplot(2,1,2);
axes(ha(2)); 
% to benchmark the bm image part curve from Astfalk2015 Fig2
plot(k0_ke301ki2,imag(w_ke301ki2),'-','Color',pltc(1,:),'linewidth',4);
hold on;
plot(k0_bm,imag(w_bm),'-','Color',pltc(2,:),'linewidth',4); 
%
% to benchmark the pbk real part curve from Astfalk2015 Fig2
plot(ki_Astfalk2015Fig2,wi_ke301ki2_Astfalk2015Fig2,'k--','Markersize',10,'linewidth',4);
plot(ki_Astfalk2015Fig2,wi_bm_Astfalk2015Fig2,'k--','Markersize',10,'linewidth',4);
ylabel('$\omega_i/\omega_{ci}$','Fontsize',33,'Interpreter','latex');
xlabel('$kd_{i}$','Fontsize',33,'Interpreter','latex');
xlim([0.11, 1.5]);
ylim([0.0, 0.3]);
set_XY_Tick;


% save figure
savefig('benchmark_Astfalk2015Fig2.fig');

set(gcf,'Units','inches');
screenposition = get(gcf,'Position');
set(gcf,'PaperPosition',[0 0 screenposition(3:4)],...
  'PaperSize',[screenposition(3:4)]);

% print(gcf,['benchmark_lazar2010Fig2','.eps'],'-depsc');
print(gcf,['benchmark_Astfalk2015Fig2','.pdf'],'-dpdf');

% ﻿fig2_wi_ke301ki2
% ﻿﻿fig2_wi_bm
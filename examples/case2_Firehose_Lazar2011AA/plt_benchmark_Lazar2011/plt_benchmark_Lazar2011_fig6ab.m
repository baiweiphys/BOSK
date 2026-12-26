% plt_benchmark_Lazar2011A&A_fig6ab.m

close all;
clear;
clc;

% load data
load('./bosk_data/Lazar2011fig6ab_kei8.mat');
w_kei8 = wws;
k0_kei8 = pas;
%
load('./bosk_data/Lazar2011fig6ab_ke4ki5.mat');
w_ke4ki5 = wws;
k0_ke4ki5 = pas;
%
load('./bosk_data/Lazar2011fig6ab_bm.mat');
w_bm = wws;
k0_bm = pas;

%% Load csv file
% load csv file of Lazar2011fig6ab
wr_bm = csvread('./Lazar2011_data/Lazar2011fig6a_wr_bm.csv',1,0);
kr_Lazar2011fig6a_bm = wr_bm(:,1);
wr_Lazar2011fig6a_bm = wr_bm(:,2);
%
wi_bm = csvread('./Lazar2011_data/Lazar2011fig6b_wi_bm.csv',1,0);
ki_Lazar2011fig6a_bm = wi_bm(:,1);
wi_Lazar2011fig6a_bm = wi_bm(:,2);

%
wr_bk = csvread('./Lazar2011_data/Lazar2011fig6a_wr_bk.csv',1,0);
wi_bk = csvread('./Lazar2011_data/Lazar2011fig6b_wi_bk.csv',1,0);
%
kr_Lazar2011fig6a_bk = wr_bk(:,1);
wr_kei8_Lazar2011fig6a_bk = wr_bk(:,2);
wr_ke4ki5_Lazar2011fig6a_bk = wr_bk(:,3);
%
ki_Lazar2011fig6b_bk = wi_bk(:,1);
wi_kei8_Lazar2011fig6b_bk = wi_bk(:,2);
wi_ke4ki5_Lazar2011fig6b_bk = wi_bk(:,3);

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
ha = tight_subplot(2,1,[0.065 .03],[0.12 0.03],[0.19 0.05]);
% subplot(2,1,1);
axes(ha(1)); 
% to benchmark the bm real part curve from Lazar2011 Fig6
plot(k0_bm,real(w_bm),'-','Color',pltc(1,:),'linewidth',4); 
hold on;
plot(k0_kei8,real(w_kei8),'-','Color',pltc(2,:),'linewidth',4); 
plot(k0_ke4ki5,real(w_ke4ki5),'-','Color',pltc(4,:),'linewidth',4); %
% to benchmark the pbk real part curve from Lazar2011 Fig6
plot(kr_Lazar2011fig6a_bm,wr_Lazar2011fig6a_bm,'k--','Markersize',10,'linewidth',4);
plot(kr_Lazar2011fig6a_bk,wr_kei8_Lazar2011fig6a_bk,'k--','Markersize',10,'linewidth',4);
plot(kr_Lazar2011fig6a_bk,wr_ke4ki5_Lazar2011fig6a_bk,'k--','Markersize',10,'linewidth',4);
ylabel('$\omega_r/\omega_{ci}$','Fontsize',33,'Interpreter','latex');
% xlabel('k\rho_{ce}');
% xlim([1e-3 1e5]);
% ylim([0 3]);
legend('BO-SK($\kappa_e=\kappa_i\rightarrow\infty$)',... ...
       'BO-SK($\kappa_e=\kappa_i=8$)',...
       'BO-SK($\kappa_e=4,\kappa_i=5$)', ...
       'Lazar(2011)',...
       'Interpreter','latex','FontSize',20,'Location','best');
% legend('BO-SK($\kappa_e=\kappa_i=8$)','BO-SK($\kappa_e=4,\kappa_i=5$)', ...
%         'Interpreter','latex','FontSize',20,'Location','best');
legend('boxoff');
% xlim([0.0,6.0]);
ylim([-0.1,0.5]);
% set(ha(1),'XTickLabel',''); 
set_XY_Tick;

% subplot(2,1,2);
axes(ha(2)); 
% to benchmark the bm image part curve from Lazar2011 Fig6
plot(k0_bm,imag(w_bm),'-','Color',pltc(1,:),'linewidth',4); 
hold on;
plot(k0_kei8,imag(w_kei8),'-','Color',pltc(2,:),'linewidth',4);
plot(k0_ke4ki5,imag(w_ke4ki5),'-','Color',pltc(4,:),'linewidth',4); 
%
% to benchmark the pbk real part curve from Lazar2011 Fig6
plot(ki_Lazar2011fig6a_bm,wi_Lazar2011fig6a_bm,'k--','Markersize',10,'linewidth',4);
plot(ki_Lazar2011fig6b_bk,wi_kei8_Lazar2011fig6b_bk,'k--','Markersize',10,'linewidth',4);
plot(ki_Lazar2011fig6b_bk,wi_ke4ki5_Lazar2011fig6b_bk,'k--','Markersize',10,'linewidth',4);
ylabel('$\omega_i/\omega_{ci}$','Fontsize',33,'Interpreter','latex');
xlabel('$kd_{i}$','Fontsize',33,'Interpreter','latex');
% xlim([0.0,6.0]);
ylim([0.0,0.35]);
set_XY_Tick;


% save figure
savefig('benchmark_Lazar2011Fig6ab.fig');

set(gcf,'Units','inches');
screenposition = get(gcf,'Position');
set(gcf,'PaperPosition',[0 0 screenposition(3:4)],...
  'PaperSize',[screenposition(3:4)]);

% print(gcf,['benchmark_lazar2010Fig2','.eps'],'-depsc');
print(gcf,['benchmark_Lazar2011Fig6ab','.pdf'],'-dpdf');

% fig1_wi_kei8
% ﻿fig1_wi_ke4ki5
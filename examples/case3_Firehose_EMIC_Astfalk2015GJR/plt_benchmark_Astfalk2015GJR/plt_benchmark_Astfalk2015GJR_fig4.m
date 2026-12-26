% plot_benchmark_Astfalk2015Fig4.m

close all;
clear;
clc;

% load data
load('./bosk_data/Astfalk2015Fig4a_ki4.mat');
w_ki4_fig4a = wws;
k0_ki4_fig4a = pas;
%
load('./bosk_data/Astfalk2015Fig4a_ki8.mat');
w_ki8_fig4a = wws;
k0_ki8_fig4a = pas;
%
load('./bosk_data/Astfalk2015Fig4a_bm.mat');
w_bm_fig4a = wws;
k0_bm_fig4a = pas;

%
load('./bosk_data/Astfalk2015Fig4b_ki4.mat');
w_ki4_fig4b = wws;
k0_ki4_fig4b = pas;
%
load('./bosk_data/Astfalk2015Fig4b_ki8.mat');
w_ki8_fig4b = wws;
k0_ki8_fig4b = pas;
%
load('./bosk_data/Astfalk2015Fig4b_bm.mat');
w_bm_fig4b = wws;
k0_bm_fig4b = pas;

%% Load csv file
% load csv file of Astfalk2015Fig4
wi_fig4a = csvread('./Astfalk2015GJR_data/Astfalk2015Fig4a_wi.csv',1,0);
wi_fig4b = csvread('./Astfalk2015GJR_data/Astfalk2015Fig4b_wi.csv',1,0);
%
ki_Astfalk2015Fig4a = wi_fig4a(:,1);
wi_ki4_Astfalk2015Fig4a = wi_fig4a(:,2);
wi_ki8_Astfalk2015Fig4a = wi_fig4a(:,3);
wi_bm_Astfalk2015Fig4a = wi_fig4a(:,4);
%
ki_Astfalk2015Fig4b = wi_fig4b(:,1);
wi_ki4_Astfalk2015Fig4b = wi_fig4b(:,2);
wi_ki8_Astfalk2015Fig4b = wi_fig4b(:,3);
wi_bm_Astfalk2015Fig4b = wi_fig4b(:,4);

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
% ha = tight_subplot(2,1,[0.03 .03],[0.12 0.03],[0.19 0.05]);
ha = tight_subplot(2,1,[0.085 .03],[0.12 0.03],[0.19 0.05]);
% subplot(2,1,1);
axes(ha(1)); 
% to benchmark the bm real part curve from Astfalk2015 Fig4a
plot(k0_ki4_fig4a,imag(w_ki4_fig4a),'-','Color',pltc(1,:),'linewidth',4); 
hold on;
plot(k0_ki8_fig4a,imag(w_ki8_fig4a),'-','Color',pltc(2,:),'linewidth',4); 
plot(k0_bm_fig4a,imag(w_bm_fig4a),'-','Color',pltc(4,:),'linewidth',4); 
%
% to benchmark the pbk real part curve from Astfalk2015 Fig4a
plot(ki_Astfalk2015Fig4a,wi_ki4_Astfalk2015Fig4a,'k--','Markersize',10,'linewidth',4);
plot(ki_Astfalk2015Fig4a,wi_ki8_Astfalk2015Fig4a,'k--','Markersize',10,'linewidth',4);
plot(ki_Astfalk2015Fig4a,wi_bm_Astfalk2015Fig4a,'k--','Markersize',10,'linewidth',4);
ylabel('$\omega_i/\omega_{ci}$','Fontsize',33,'Interpreter','latex');
% xlabel('k\rho_{ce}');
xlim([0.0, 1.5]);
ylim([0.0, 0.2]);
% legend('BO-SK($\kappa_e=\infty,\kappa_i=4$)','BO-SK($\kappa_e=\infty,\kappa_i=8$)', ...
%        'BO-SK($\kappa_e=\kappa_i=\infty$)',...
%        'Astfalk(2015)',...
%        'Interpreter','latex','FontSize',20,'Location','best');
% legend('boxoff');
% set(ha(1),'XTickLabel',''); 
set_XY_Tick;


% subplot(2,1,2);
axes(ha(2)); 
% to benchmark the bm image part curve from Astfalk2015 Fig4b
plot(k0_ki4_fig4b,imag(w_ki4_fig4b),'-','Color',pltc(1,:),'linewidth',4); 
hold on;
plot(k0_ki8_fig4b,imag(w_ki8_fig4b),'-','Color',pltc(2,:),'linewidth',4); 
plot(k0_bm_fig4b,imag(w_bm_fig4b),'-','Color',pltc(4,:),'linewidth',4); 
%
% to benchmark the pbk real part curve from Astfalk2015 Fig4b
plot(ki_Astfalk2015Fig4b,wi_ki4_Astfalk2015Fig4b,'k--','Markersize',10,'linewidth',4);
plot(ki_Astfalk2015Fig4b,wi_ki8_Astfalk2015Fig4b,'k--','Markersize',10,'linewidth',4);
plot(ki_Astfalk2015Fig4b,wi_bm_Astfalk2015Fig4b,'k--','Markersize',10,'linewidth',4);
ylabel('$\omega_i/\omega_{ci}$','Fontsize',33,'Interpreter','latex');
xlabel('$kd_{i}$','Fontsize',33,'Interpreter','latex');
legend('BO-SK($\kappa_e\rightarrow\infty,\kappa_i=4$)',...
       'BO-SK($\kappa_e\rightarrow\infty,\kappa_i=8$)', ...
       'BO-SK($\kappa_{e,i}\rightarrow\infty$)',...
       'Astfalk(2015)',...
       'Interpreter','latex','FontSize',21,'Location','best');
legend('boxoff');
% xlim([0.11, 1.5]);
ylim([0.0, 0.0014]);
set_XY_Tick;


% save figure
savefig('benchmark_Astfalk2015Fig4.fig');

set(gcf,'Units','inches');
screenposition = get(gcf,'Position');
set(gcf,'PaperPosition',[0 0 screenposition(3:4)],...
  'PaperSize',[screenposition(3:4)]);

% print(gcf,['benchmark_lazar2010Fig4','.eps'],'-depsc');
print(gcf,['benchmark_Astfalk2015Fig4','.pdf'],'-dpdf');


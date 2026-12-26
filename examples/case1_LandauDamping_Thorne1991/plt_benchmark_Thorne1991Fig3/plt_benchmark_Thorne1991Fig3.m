% plt_benchmark_Torne1991Fig3.m

close all;
clear;
clc;

% load data
load('./bosk_data/saveData_Thorne1991Fig3_sk2.mat');
k0_sk2 = pas;
w_sk2 = wws;
%
load('./bosk_data/saveData_Thorne1991Fig3_sm.mat');
w_sm = wws;
k0_sm = pas;

%% Load csv file
% load csv file of Astfalk2015Fig1
k0_wr_sm_Thorne1991Fig3 = csvread('./Thorne1991PoF_data/Thorne1991Fig3_wr_sm.csv',1,0);
k0_wi_sm_Thorne1991Fig3 = csvread('./Thorne1991PoF_data/Thorne1991Fig3_wi_sm.csv',1,0);
%
w_sk2_Thorne1991Fig3 = csvread('./Thorne1991PoF_data/Thorne1991Fig3_sk2.csv',1,0);
%
k0wr_sm_Thorne1991Fig3 = k0_wr_sm_Thorne1991Fig3(:,1);
wr_sm_Thorne1991Fig3 = k0_wr_sm_Thorne1991Fig3(:,2);
%
k0wi_sm_Thorne1991Fig3 = k0_wi_sm_Thorne1991Fig3(:,1);
wi_sm_Thorne1991Fig3 = k0_wi_sm_Thorne1991Fig3(:,2);
%
k0_sk2_Thorne1991Fig3 = w_sk2_Thorne1991Fig3(:,1);
wr_sk2_Thorne1991Fig3 = w_sk2_Thorne1991Fig3(:,2);
wi_sk2_Thorne1991Fig3 = w_sk2_Thorne1991Fig3(:,3);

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

%% exact solutions
wr_kappa2_normExact = @(k)     0.5*(((1+27*k.^2).^0.5 + 3*sqrt(3)*k).^(2./3) ...
                             +     ((1+27*k.^2).^0.5 - 3*sqrt(3)*k).^(1./2) + 2).^(0.5);
wi_kappa2_normExact = @(k) k - ((1+27*k.^2).^0.5 + 3*sqrt(3)*k).^(1./3)/(2*sqrt(3)) ...
                             + ((1+27*k.^2).^0.5 - 3*sqrt(3)*k).^(1./3)/(2*sqrt(3));

%% plots
h=figure('unit','normalized','Position',[0.01 0.42 0.4 0.52],'DefaultAxesFontSize',20);
% ha = tight_subplot(1,1,[0.065 .03],[0.12 0.03],[0.19 0.05]);

% subplot(2,1,1);
% to benchmark the bm real part curve from Astfalk2015 Fig1
plot(k0_sm,real(w_sm),'-','Color',pltc(1,:),'linewidth',4); 
hold on
plot(k0_sm,abs(imag(w_sm)),'-','Color',pltc(2,:),'linewidth',4); 
%
plot(k0_sk2,real(w_sk2),'-','Color',pltc(3,:),'linewidth',4); 
plot(k0_sk2,abs(imag(w_sk2)),'-','Color',pltc(4,:),'linewidth',4); 

% Torne1991 Fig3, exact solutions
plot(k0_sk2(1:5:end),wr_kappa2_normExact(k0_sk2(1:5:end)),'k--','Markersize',10,'linewidth',4); 
plot(k0_sk2(1:5:end),wi_kappa2_normExact(k0_sk2(1:5:end)),'k--','Markersize',10,'linewidth',3); 
%
% to benchmark the sk real part curve from Torne1991Fig3
plot(k0wr_sm_Thorne1991Fig3,wr_sm_Thorne1991Fig3,'k--','Markersize',10,'linewidth',4);
plot(k0wi_sm_Thorne1991Fig3,wi_sm_Thorne1991Fig3,'k--','Markersize',10,'linewidth',4);

% plot(k0_sk2_Thorne1991Fig3,wr_sk2_Thorne1991Fig3,'k--','Markersize',10,'linewidth',4);
% plot(k0_sk2_Thorne1991Fig3,wi_sk2_Thorne1991Fig3,'k--','Markersize',10,'linewidth',4);

ylabel('$\omega_r/\omega_{pe}$, $-\omega_i/\omega_{pe}$','Fontsize',33,'Interpreter','latex');

% xlabel('k\rho_{ce}');
% xlim([1e-3 1e5]);
% ylim([0 3]);
legend('BO-SK($\omega_r/\omega_{pe}$, $\kappa_e\rightarrow\infty$)', ...
       'BO-SK($-\omega_i/\omega_{pe}$, $\kappa_e\rightarrow\infty$)', ...
       'BO-SK($\omega_r/\omega_{pe}$, $\kappa_e=2$)', ...
       'BO-SK($-\omega_i/\omega_{pe}$, $\kappa_e=2$)', ...
       'Thorne(1991)',...
       'Interpreter','latex','FontSize',22,'Location','best');
% legend('BO-SK($\kappa_e=\kappa_i=8$)','BO-SK($\kappa_e=4,\kappa_i=5$)', ...
%         'Interpreter','latex','FontSize',20,'Location','best');
legend('boxoff');
xlim([0.0,3.0]);
ylim([0.0,3.0]);
% set(ha(1),'XTickLabel',''); 
xlabel('$k\lambda_{De}$','Fontsize',33,'Interpreter','latex');
set_XY_Tick;


% save figure
savefig('benchmark_Thorne1991Fig3.fig');

set(gcf,'Units','inches');
screenposition = get(gcf,'Position');
set(gcf,'PaperPosition',[0 0 screenposition(3:4)],...
  'PaperSize',[screenposition(3:4)]);

% print(gcf,['benchmark_Torne1991Fig3','.eps'],'-depsc');
print(gcf,['benchmark_Thorne1991Fig3','.pdf'],'-dpdf');

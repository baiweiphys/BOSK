
clear all
% clc;
close all;


%load BOKM data
load('./Fig1_bokmData/saveData_Case1_BumpOnTail-Mode_J=8.mat');
k0_BOKM_J8 = pas;
wr_BOKM_J8 = real(wws(:,1,2));
wi_BOKM_J8 = imag(wws(:,1,1));

load('./Fig1_bokmData/saveData_Case1_BumpOnTail-Mode_kappa=4.mat');
k0_BOKM_km4 = pas;
wr_BOKM_km4 = real(wws(:,1,2));
wi_BOKM_km4 = imag(wws(:,1,1));

%load SK mdata
load('./skData/bumpOnTailMode_sm.mat');
% load('./pbkData/bumpOnTailMode_bm.mat');
k0_SM_J8 = pas;
wr_SM_J8 = real(wws(:,1,1));
wi_SM_J8 = imag(wws(:,1,1));


load('./skData/bumpOnTailMode_sk4.mat');
k0_SK_km4 = pas;
wr_SK_km4 = real(wws(:,1,1));
wi_SK_km4 = imag(wws(:,1,1));

%%
% for plots with different colors
pltc=[0.0  1.0  0.0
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


%%
h=figure('unit','normalized','Position',[0.01 0.45 0.35 0.6],'DefaultAxesFontSize',20);
ha = tight_subplot(2,1,[.03 .03],[0.12 0.03],[0.19 0.05]);

% subplot(2,1,1);
axes(ha(1)); 
%
plot(k0_SK_km4,wr_SK_km4,'-','Color',pltc(1,:),'linewidth',4);
hold on;
plot(k0_SM_J8(1:end-7),wr_SM_J8(1:end-7,1),'-','Color',pltc(2,:),'linewidth',4);
%
plot(k0_BOKM_km4(1:end-3),wr_BOKM_km4(1:end-3,1),'k--','linewidth',4);
plot(k0_BOKM_J8(1:end-7),wr_BOKM_J8(1:end-7,1),'k--','linewidth',4);

xlim([0,0.37]);
legend('BO-SK($\kappa_{e,b,i}=4$)',...
       'BO-SK($\kappa_{e,b,i}\to\infty$)',...
       'BO-KM (Bai2025)',...
       'Interpreter','latex','Location','northwest');
legend('boxoff');
set(gca,'fontsize',23);
a = gca;
a.TickLabelInterpreter = 'latex';
% xlabel('$k\lambda_{De}$','Interpreter','latex','fontsize',32);
ylabel('$\omega_r/\omega_{pe}$','Interpreter','latex','fontsize',32);
% ylim([-1.0,2.0]);
set(ha(1),'XTickLabel',''); 
set_XY_Tick;

%%
% subplot(2,1,2);
axes(ha(2)); 
%
plot(k0_SK_km4,wi_SK_km4,'-','Color',pltc(1,:),'linewidth',4);
hold on;
plot(k0_SM_J8,wi_SM_J8,'-','Color',pltc(2,:),'linewidth',4);
%
plot(k0_BOKM_km4(1:end-3),wi_BOKM_km4(1:end-3,1),'k--','linewidth',4);
plot(k0_BOKM_J8(1:end-6),wi_BOKM_J8(1:end-6,1),'k--','linewidth',4);
xlim([0,0.37]);
ylim([0,0.25]);
set(gca,'fontsize',22);
a = gca;
a.TickLabelInterpreter = 'latex';

xlabel('$k\lambda_{De}$','Interpreter','latex','fontsize',32);
ylabel('$\omega_i/\omega_{pe}$','Interpreter','latex','fontsize',32);
set_XY_Tick;

% save figure
savefig('Benchmark_Bai2025Fig1.fig');

set(gcf,'Units','inches');
screenposition = get(gcf,'Position');
set(gcf,'PaperPosition',[0 0 screenposition(3:4)],...
  'PaperSize',[screenposition(3:4)]);

print(gcf,['Benchmark_Bai2025Fig1', '.pdf'],'-dpdf');

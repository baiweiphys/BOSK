% plt_FHI_contour.m
% baiweiphys@gmail.com

clear;
close all;
clc;

%% 1. BM
foldername = 'bosk_data';
fname = ['./',foldername,'/boskData_scan_betae_bm.mat'];
load(fname);
par_bm = par;
ww_bm = ww/abs(wcs(2)); % normailized
%
[KK0_bm,TexTezs_bm] = meshgrid(kk0,log10(TexOverTezs));
% [KK0,TexTezs] = meshgrid(kk0,(TexOverTezs));
%
index = (imag(ww_bm) < 2.0e-2) & (imag(ww_bm) > 0.0); %8e-6;
ww_bm(index) = NaN + 1i*NaN;
wr_bm = real(ww_bm);
wi_bm = imag(ww_bm);
num_bm = 1;

%% 2.BK (kappa_e=kappa_i=8)
foldername = 'bosk_data';
fname = ['./',foldername,'/boskData_scan_betae_kie8.mat'];
load(fname);
par_kie8 = par;
ww_kie8 = ww/abs(wcs(2)); % normailized
%
[KK0_kie8,TexTezs_kie8] = meshgrid(kk0,log10(TexOverTezs));
% [KK0,TexTezs] = meshgrid(kk0,(TexOverTezs));
%
index = (imag(ww_kie8) < 2.0e-2) & (imag(ww_kie8) > 0.0); %8e-6;
ww_kie8(index) = NaN + 1i*NaN;
wr_kie8 = real(ww_kie8);
wi_kie8 = imag(ww_kie8);
num_kie8 = 1;

%% 3.BK (kappa_e=4, kappa_i=5)
foldername = 'bosk_data';
fname = ['./',foldername,'/boskData_scan_betae_ke4ki5.mat'];
load(fname);
par_ke4ki5 = par;
ww_ke4ki5 = ww/abs(wcs(2)); % normailized
%
[KK0_ke4ki5,TexTezs_ke4ki5] = meshgrid(kk0,log10(TexOverTezs));
% [KK0,TexTezs] = meshgrid(kk0,(TexOverTezs));
%
index = (imag(ww_ke4ki5) < 2.0e-2) & (imag(ww_ke4ki5) > 0.0); %8e-6;
ww_ke4ki5(index) = NaN + 1i*NaN;
wr_ke4ki5 = real(ww_ke4ki5);
wi_ke4ki5 = imag(ww_ke4ki5);
num_ke4ki5 = 1;


%% Growth rate and frequency contour plot
legend_txt=["(a) BM", "(b) BK($\kappa_{e}=\kappa_{i}=8$)", "(c) BK($\kappa_{e}=4,\kappa_i=5$)"];

h=figure('unit','normalized','Position',[0.02 0.45 0.7 0.42],'DefaultAxesFontSize',23);
% h=figure('unit','normalized','Position',[0.01 0.45 0.7 0.65],'DefaultAxesFontSize',23);
ha = tight_subplot(1,3,[0.0 0.005],[0.17 0.09],[0.082 0.1]);
% ha = tight_subplot(1,3,[0.0 0.02],[0.16 0.09],[0.08 0.1]);
%
cmin = 5e-3;
cmax = 0.99;
%
axes(ha(1)); 
for ii=1:num_bm
    % contourf(KK0,THETA*180/pi,imagw_contour(:,:,ii)/wcs(3));
    contourf(KK0_bm,TexTezs_bm,wi_bm(:,:,ii)',...
            40,'LineColor','none');
    hold on;
    contour(KK0_bm,TexTezs_bm,wi_bm(:,:,ii)',...
            8, 'k', 'LineWidth',0.5)
end
%
caxis([cmin, cmax]);
% shading interp
colormap('jet');
% colorbar;
xlabel('$kd_i$','Interpreter','latex','FontSize',36);
ylabel('$\log_{10}(T_{\perp e}/T_{\parallel e})$','Interpreter','latex','FontSize',29);
xlim([0 7.5]);
% ylim([0 0.7]);
title(['(a) BM ($J_{e,i}=8$)'],'Interpreter','latex','FontSize',27);
set_XY_Tick;
% legend(legend_txt(2), 'Interpreter','latex','FontSize',20);
% legend("boxoff");

% reference anisotropy line
yline(log10(0.5),...
      '-',...
      'Color','w',...
      'LineWidth',2.0)

yline(log10(0.5),...
      '--k',...
      'LineWidth',2.0)

axes(ha(2)); 
for ii=1:num_kie8
    % contourf(KK0,THETA*180/pi,imagw_contour(:,:,ii)/wcs(3));
    contourf(KK0_kie8,TexTezs_kie8,wi_kie8(:,:,ii)',...
            40,'LineColor','none');
    hold on;
    contour(KK0_kie8,TexTezs_kie8,wi_kie8(:,:,ii)',...
            8, 'k', 'LineWidth',0.5)
end
%
set(ha(2),'YTickLabel','');
caxis([cmin, cmax]);
% shading interp
colormap('jet');
% colorbar;
xlabel('$kd_i$','Interpreter','latex','FontSize',36);
xlim([0 7.5]);
% ylim([0 0.7]);
title(['(b) BK ($\kappa_{e}=\kappa_{i}=8$)'],'Interpreter','latex','FontSize',27);
set_XY_Tick;

% reference anisotropy line
yline(log10(0.5),...
      '-',...
      'Color','w',...
      'LineWidth',2.0)

yline(log10(0.5),...
      '--k',...
      'LineWidth',2.0)

%
axes(ha(3)); 
for ii=1:num_kie8
    % contourf(KK0,THETA*180/pi,imagw_contour(:,:,ii)/wcs(3));
    contourf(KK0_ke4ki5,TexTezs_ke4ki5,wi_ke4ki5(:,:,ii)',...
            40,'LineColor','none');
    hold on;
    contour(KK0_ke4ki5,TexTezs_ke4ki5,wi_ke4ki5(:,:,ii)',...
            8, 'k', 'LineWidth',0.5)
end
%
set(ha(3),'YTickLabel','');
caxis([cmin, cmax]);
% shading interp
colormap('jet');
% colorbar;
xlabel('$kd_i$','Interpreter','latex','FontSize',36);
xlim([0 7.5]);
% ylim([0 0.7]);
title(['(c) BK ($\kappa_{e}=4,\kappa_{i}=5$)'],'Interpreter','latex','FontSize',27);
set_XY_Tick;

% reference anisotropy line
yline(log10(0.5),...
      '-',...
      'Color','w',...
      'LineWidth',2.0)

yline(log10(0.5),...
      '--k',...
      'LineWidth',2.0)

% colorbar('Position', [0.91, 0.25, 0.015, 0.65]);  % [左, 下, 宽, 高]
% colorbar('Position', [0.91, 0.195, 0.015, 0.68]);  % [左, 下, 宽, 高]
cb = colorbar('Position', [0.91, 0.195, 0.015, 0.68]);
ylabel(cb, '$\omega_i/\omega_{ci}$', 'Interpreter', 'latex', 'FontSize', 37);

%% save
set(gcf,'Units','inches');
screenposition = get(gcf,'Position');
set(gcf,'PaperPosition',[0 0 screenposition(3:4)],...
  'PaperSize',[screenposition(3:4)]);

filename = "FHI_contour";
print(gcf,filename,'-dpdf');

% print(filename,'-dpdf','-bestfit');

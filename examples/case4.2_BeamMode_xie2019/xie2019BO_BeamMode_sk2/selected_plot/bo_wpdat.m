% 18-10-19 17:56 Hua-sheng XIE, huashengxie@gmail.com, CCF-ENN, China
% Initial data for run bo_plot_select

% Search the most close dispersion surfaces to these data.
% Initial data for find the corresponding dispersion surfaces.
% Please use bo_plot_all.m to visualize all the solutions, and then
% modify here the initial point of which mode(s) you want plot/store.

% wpdat(:,1) is pa; wpdat(:,2) is pb for 2D scan and arbitrary for 1D scan;
% wpdat(:,3) is Re or Im(omega)


wpdat=[0.334,0,0.238707i; 
       0.243182,0,0.0313546i;
       0.253273,0,-0.0638326i;
       0.313818,0,-0.105917i;
  ];


jselc=0; % jselc=1, alway plot the most unstable dispersion surface
% wpdat=[];

%%
% new add

npa = size(www,1);
npb = size(www,2);
nw = size(www,3);
ipa = 1;
ipb = 1;
iloga = 0;
jsetplot = 1;
iem = 3;

wwn = www/wcs(1);
pa = kk0;
pb = 0;

%%
run ./bo_plot_select;
% subplot(122);xlim([0,2]);ylim([-1e-3,2e-3]);subplot(121);xlim([0,2]);
% subplot(122);ylim([-0.5,0.5]);

%% plot all perturbed and polarization quantities.
% pola(1,:)=dEy;
% pola(2,:)=dEy;
% pola(3,:)=dEz;
% pola(4,:)=dBx;
% pola(5,:)=dBy;
% pola(6,:)=dBz;
% pola(7,:)=dUE;
% pola(8,:)=dUB;
% pola(9,:)=dUE./(dUE+dUB); % UE/(UE+UB)
% pola(10,:)=dExs./dEs; % Ex^2/E^2
% pola(11,:)=dEys./dEs; % Ey^2/E^2
% pola(12,:)=dEzs./dEs; % Ez^2/E^2=E_parallel^2/E^2
% pola(13,:)=kdotdEs./kdEs; % |k dot E|^2/(k^2 * |E|^2)
% pola(14,:)=kdotdEs./(kdotdEs+kcrossdEs); % |k dot E|^2 / ( kdotE + |k cross E|^2 )
% pola(15,:)=dBxs./dBs; % Bx^2/B^2
% pola(16,:)=dBys./dBs; % By^2/B^2
% pola(17,:)=dBzs./dBs; % Bz^2/B^2=B_parallel^2/B^2
% pola(18,:)=epsilonB; % ellipticity
% pola(19,:)=thetaB; % angle of B major axis
% pola(20,:)=absalphaB; % |By/Bx|
% pola(21,:)=phiB; % angle(By/Bx)
% pola(22,:)=dJx;
% pola(23,:)=dJy;
% pola(24,:)=dJz;

modules_path = '../../../src/SK_parallel';
addpath(modules_path);

% h=figure('unit','normalized','Position',[0.01 0.45 0.5 0.6],'DefaultAxesFontSize',15);
figure;
for idx_NdEB=1:N_dEB
    subplot(8,3,idx_NdEB)
    plot(kk0,real(selected_Pola(idx_NdEB,:)),'b-','markersize',5);
    hold on
    plot(kk0,imag(selected_Pola(idx_NdEB,:)),'r-.','markersize',5);
    hold on;
    ylabel(getStrOfPolarzation(idx_NdEB),'Interpreter','latex','FontSize',12);
    xlabel('kd_i');
    grid on;
end
rmpath(modules_path); % Remove folders from search path

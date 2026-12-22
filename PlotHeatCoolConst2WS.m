% --------------------------------------------- %
% Script to generate data of the weak scalability
% test for the 1D heating-cooling OCP with 
% control constraints using the strategy 2, i.e.,
% first decompose and then semi-smooth Newtwon
% for each local nonlinear problem.
% --------------------------------------------- %
clc; clear; close all

if isfile('HeatCoolConst2data2-512_nu_1e-1_L_1_hxht_2^-7_Twl_2^-1_umin_1_umax_3_Nit_10.mat') == 0
  disp('Data does not exist!');
  HeatCoolConst2
  return;
end 

load('HeatCoolConst2data2-512_nu_1e-1_L_1_hxht_2^-7_Twl_2^-1_umin_1_umax_3_Nit_10.mat');

markers = {'*','s','+','o','x','d','p','v','h'};
nMarkers = length(markers);

figure
for k = 1:nMarkers
  semilogy(1:Nit, errp(k, :)/errp(k, 1), '--', 'Marker', markers{mod(k-1,length(markers))+1}, 'DisplayName', sprintf('$N = $ %d', Ntw(k)), 'linewidth', 2, 'MarkerSize', 15);
  hold on
end
semilogy(1:Nit,boundT.^(1:Nit),'linewidth', 2,'DisplayName', sprintf('Theo. Pred.'));
hold off
set(gca, 'fontSize', 15, 'linewidth', 1.5);
grid on
ax = gca;
ax.YMinorGrid = 'off';
xlim([1 Nit]); ylim([1e-10 1e0]);
xlabel('Iteration', 'interpret', 'latex', 'fontSize', 20);
ylabel('$L^2$ error', 'interpret', 'latex', 'fontsize', 20);
legend('interpreter', 'latex', 'location', 'southwest', 'fontsize', 20);

%saveas(gca, 'HeatCoolConst2WS_L_1_nu_1e-1_hxht_2e-7_Twl_2e-1_umin_1_umax_3_Nit_10_NormalizedCurves2-512', 'epsc');
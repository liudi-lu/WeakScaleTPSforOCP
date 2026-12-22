% --------------------------------------------- %
% Script to generate the figure of the weak
% scalability test for a 1D heat OCP with 
% periodic heating-cooling with our estimate. 
% Figure 8 in the paper.
% --------------------------------------------- %
clc; clear; close all

if isfile('HeatCooldata2-512_nu_1e-1_L_1_hxht_2^-7_Twl_2^-1_Nit_10.mat') == 0
  disp('Data does not exist!');
  HeatCool
  return;
end

load('HeatCooldata2-512_nu_1e-1_L_1_hxht_2^-7_Twl_2^-1_Nit_10.mat'); 

markers = {'*','s','+','o','x','d','p','v','h'};
nMarkers = length(markers);

figure
for k = 1:length(Ntw)
  semilogy(1:Nit, (erry(k, :)+errp(k, :))/(erry(k, 1)+errp(k, 1)), '--', 'Marker', markers{mod(k-1,length(markers))+1}, 'DisplayName', sprintf('$N = $ %d', Ntw(k)), 'linewidth', 2, 'MarkerSize', 15);
  hold on
end
semilogy(5:8,boundT.^(3:6),'linewidth', 2,'DisplayName', sprintf('Theo. Pred.'));
hold off
set(gca, 'fontSize', 15, 'linewidth', 1.5);
grid on
ax = gca;
ax.YMinorGrid = 'off';
xlim([1 Nit]); ylim([1e-10 1e0]);
xlabel('Iteration', 'interpreter', 'latex','fontSize', 20);
ylabel('$L^2$ error', 'interpreter', 'latex','fontSize', 20);
legend('interpreter', 'latex', 'location', 'southwest', 'fontSize', 20);

%saveas(gca, 'HeatCoolWS_L_1_nu_1e-1_hxht_2e-7_Twl_2e-1_Nit_10_NormalizedCurves2-512', 'epsc');


figure
semilogy(1:Nit, erry(1, :)/erry(1, 1), 'o--', 1:Nit, errp(1, :)/errp(1, 1), '+--', 'linewidth', 2, 'MarkerSize', 15);
set(gca, 'FontSize', 15, 'linewidth', 1.5);
grid on
ax = gca;
ax.YMinorGrid = 'off';
xlim([1 Nit]); 
xlabel('Iteration', 'interpreter', 'latex', 'FontSize', 20);
ylabel('$L^2$ error', 'interpreter', 'latex', 'FontSize', 20);
legend('$y$-error', '$p$-error', 'interpreter', 'latex', 'location', 'southwest', 'FontSize', 20);

%saveas(gca, 'HeatCoolWS_L_1_nu_1e-1_hxht_2e-7_Twl_2e-1_Nit_10_zigzag', 'epsc');


figure
for k = 1:length(Ntw)
  resvec = Res{k};
  semilogy(1:length(resvec), resvec/resvec(1), '--', 'Marker', markers{mod(k-1,length(markers))+1}, 'DisplayName', sprintf('$N = $ %d', Ntw(k)), 'linewidth', 2, 'MarkerSize', 15);
  hold on
end
hold off
set(gca, 'fontSize', 15, 'linewidth', 1.5);
grid on
ax = gca;
ax.YMinorGrid = 'off';
xlabel('Iteration', 'interpreter', 'latex','fontSize', 20);
ylabel('Relative residual', 'interpreter', 'latex','fontSize', 20);
legend('interpreter', 'latex', 'location', 'southwest', 'fontSize', 20);

%saveas(gca, 'HeatCoolWS_L_1_nu_1e-1_hxht_2e-7_Twl_2e-1_GMRES2-512', 'epsc');
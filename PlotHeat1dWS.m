% --------------------------------------------- %
% Script to generate the figure of the weak
% scalability test for a 1D heat OCP with 
% manufactured solutions, and the comparaison 
% of spectral radius, infinity norm with our   
% bound. The time window length (Twl) needs to be
% change to generate different figures. When
% saving the figure, change also Twl value in
% the filename manually! Figure 6 in the paper.
% --------------------------------------------- %
clc; clear; close all

nu = 1e-1;

L = 1; 
hx = 2^-5;
x = 0:hx:L;
Nx = length(x) - 1;
      
ht = hx;

Twl = 2^-4; %2^-1;2^-2;2^-3;2^-4;
Ntw = 2.^(1:1:4);

A = A1d(hx, Nx-1);
dvec = eig(A);                
d = min(abs(dvec));
[rhoT, normT, boundT] = Computebound(d, nu, Twl, Ntw(end));

Nit = 10;                   
erry = ones(length(Ntw), Nit); errp = erry;
markers = {'*','s','+','o'};

for k = 1:length(Ntw)
  t = 0:ht:Ntw(k)*Twl; Nt = length(t) - 1;
  Yhat = yhat(x(2:end-1), t', t(end), nu);

  %solve for one domain reference solutions
  M = BuildCNMatrix(A, Nx, ht, Nt, nu, speye(Nx-1), sparse(Nx-1, Nx-1), sparse(Nx-1, Nx-1), speye(Nx-1));
  F = BuildCNRHS(Nx, ht, Nt, Yhat, y0(x(2:end-1)), sparse(Nx-1, 1));
  X = M\F; X = reshape(X, Nx-1, 2*Nt+2);
  y = X(:, 1:Nt+1); p = X(:, Nt+2:end);

  %same space time matrix for each subdomain
  Mm = BuildCNMatrix(A, Nx, ht, Twl/ht, nu, speye(Nx-1), sparse(Nx-1, Nx-1), sparse(Nx-1, Nx-1), speye(Nx-1)); 
  dMm = decomposition(Mm, 'lu');

  %time parallel Schwarz iteration
  g = zeros(2*(Nx-1)*(Ntw(k)-1),1);
  for nit = 1:Nit
    [g, ytp, ptp] = TPSsolve(g, Ntw(k), Twl, dMm, Nx, x, ht, Nt, Yhat);
    erry(k,nit) = norm(ht*(full(y)-ytp));
    errp(k,nit) = norm(ht*(full(p)-ptp));  
  end

  semilogy(1:Nit, (erry(k, :)+errp(k, :))/(erry(k, 1)+errp(k, 1)), '--', 'Marker', markers{mod(k-1,length(Ntw))+1}, 'DisplayName', sprintf('$$N = $$ %d', Ntw(k)), 'linewidth', 2, 'MarkerSize', 15);
  hold on
end

semilogy(5:8, boundT.^(3:6), 'DisplayName', sprintf('Theo. Pred.'), 'linewidth', 2);
hold off
set(gca, 'FontSize', 15); 
set(gca, 'linewidth', 1.5);
grid on
ax = gca;
ax.YMinorGrid = 'off';
xlim([1 Nit]); ylim([1e-10 1e0]);
xlabel('Iteration', 'interpreter', 'latex', 'FontSize', 20);
ylabel('$$L^2$$ error', 'interpreter', 'latex', 'FontSize', 20);
legend('interpreter', 'latex', 'location', 'southwest', 'FontSize', 20);
title(['Time window length = 1/', num2str(1/Twl)], 'interpreter', 'latex', 'FontSize', 20);

%saveas(gca, 'HeatWS1d_nu_1e-1_L_1_hxht_2^-5_Twl_2^-4_Nit_10_Ntw_2-16', 'epsc');


figure
plot(2:Ntw(end), rhoT, 'k-o', 'linewidth', 2, 'Markersize', 15); 
hold on
plot(2:Ntw(end), normT, 'k--s', 'linewidth', 2, 'Markersize', 15); 
plot(2:Ntw(end), boundT*ones(1, Ntw(end)-1), 'k-.^', 'linewidth', 2, 'Markersize', 15); 
hold off
set(gca, 'FontSize', 15); 
set(gca, 'linewidth', 1.5);
grid on
xlabel('$N$', 'interpreter', 'latex', 'FontSize', 20);
xlim([2 Ntw(end)]);
legend({'$$\rho(T^{PS}_{N,m})$$', '$$\|T^{PS}_{N,m}\|_{\infty}$$', '$$\widetilde \rho(\lambda_m)$$'}, 'interpreter', 'latex', 'FontSize', 20, 'location', 'best');
title(['Time window length = 1/', num2str(1/Twl)], 'interpreter', 'latex', 'FontSize', 20);

%saveas(gca, 'CompareThreeCurves_nu_1e-1_L_1_hxht_2^-5_Twl_2^-4_Ntw_2-16', 'epsc');
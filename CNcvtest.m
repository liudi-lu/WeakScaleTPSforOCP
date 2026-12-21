% --------------------------------------------- %
% Script to produce convergence plot for both
% state y and adjoint p using manufactured 
% solutions yhat. We use optimize-then-discretize
% approach for the OCP with heat constraint.
% --------------------------------------------- %
clc; clear; close all

nu = 1e-1; L = 1; T = 1; 
hx = 2.^(-(3:8)); ht = hx;  

erry = zeros(length(hx), 1); errp = erry;
for k = 1:length(hx)
  x = 0:hx(k):L; Nx = length(x) - 1; %space grid
  t = 0:ht(k):T; Nt = length(t) - 1; %time grid
  A = A1d(hx(k), Nx-1);

  %solve all-at-once system to get solutions
  M = BuildCNMatrix(A, Nx, ht(k), Nt, nu, speye(Nx-1), sparse(Nx-1, Nx-1), sparse(Nx-1, Nx-1), speye(Nx-1));
  F = BuildCNRHS(Nx, ht(k), Nt, yhat(x(2:end-1), t', T, nu), y0(x(2:end-1)), sparse(Nx-1, 1));
  X = M\F; X = reshape(X, Nx-1, 2*Nt+2);
  y = X(:, 1:Nt+1); p = X(:, Nt+2:end);
    
  %compute L^2 error
  erry(k)=norm(ht(k)*(yexa(x(2:end-1)',t,T)-y));
  errp(k)=norm(ht(k)*(pexa(x(2:end-1)',t,T,nu)-p));
end

loglog(hx, erry, '-o', hx, errp, '-s', hx, hx.^2, 'LineWidth', 2, 'Markersize', 15);
set(gca, 'fontSize', 15, 'linewidth', 1.5);
grid on
ax = gca;
ax.XMinorGrid = 'off';
ax.YMinorGrid = 'off';
xlabel('$$h$$', 'Interpreter', 'latex', 'fontSize', 20);
ylabel('$$L^2$$ error', 'Interpreter', 'latex', 'fontSize', 20);
legend({'$$y$$', '$$p$$', 'order 2'}, 'Interpreter', 'latex', 'fontSize', 20, 'Location', 'best');
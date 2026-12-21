% --------------------------------------------- %
% Script to generate data of the weak scalability
% test for the 1D heating-cooling OCP.
% --------------------------------------------- %
clc; clear; close all

nu = 1e-1;

L = 1; 
Nx = 2^7;
x = linspace(0, L, Nx+1);
hx = x(2) - x(1);

A = A1d(hx, Nx-1);

ht = hx;
Twl = 2^-1; 
Ntw = 2.^(1:1:9);

dvec = eig(A);                
d = min(abs(dvec));
[rhoT, normT, boundT] = Computebound(d, nu, Twl, Ntw(1));

Nit = 10;

filename = sprintf('HeatCooldata2-512_nu_1e%d_L_%d_hxht_2^%d_Twl_2^%d_Nit_%d.mat',log10(nu), L, log2(hx), log2(Twl), Nit);

if isfile(filename)
  load(filename)
  PlotHeatCoolWS
  disp('Data exists and script stopped.');
  return;
end 

erry = ones(length(Ntw), Nit); errp = erry;  
tol = 1e-10; maxit = 1e2; 
Res = cell(length(Ntw),1);

%same local space time matrix for each subdomain
Mm = BuildCNMatrix(A, Nx, ht, Twl/ht, nu, speye(Nx-1), sparse(Nx-1, Nx-1), sparse(Nx-1, Nx-1), speye(Nx-1));
dMm = decomposition(Mm, 'lu'); 

for k = 1:length(Ntw)
  Ntw(k) 
  t = 0:ht:Ntw(k)*Twl; Nt = length(t)-1;
  Yhat = yhathc(x(2:end-1), t', Twl, Ntw(k));

  %get global solutions
  M = BuildCNMatrix(A, Nx, ht, Nt, nu, speye(Nx-1), sparse(Nx-1, Nx-1), sparse(Nx-1, Nx-1), speye(Nx-1));
  F = BuildCNRHS(Nx, ht, Nt, Yhat, y0(x(2:end-1)), sparse(Nx-1, 1));
  U = M\F; X = reshape(X, Nx-1, 2*Nt+2);
  y = X(:, 1:Nt+1); p = X(:, Nt+2:end);

  %time parallel Schwarz iteration
  g = zeros(2*(Nx-1)*(Ntw(k)-1),1);
  for nit = 1:Nit
    [g, ytp, ptp] = TPSsolve(g, Ntw(k), Twl, dMm, Nx, x, ht, Nt, Yhat);
    erry(k, nit) = norm(ht*(full(y)-ytp));
    errp(k, nit) = norm(ht*(full(p)-ptp));  
  end

  %use it as preconditionner in GMRES
  b = TPSsolve(zeros(2*(Nx-1)*(Ntw(k)-1), 1), Ntw(k), Twl, dMm, Nx, x, ht, Nt, Yhat);
  f = @(gx) gx - TPSsolve(gx, Ntw(k), Twl, dMm, Nx, x, ht, Nt, 0*Yhat);
  [ggmres, flag, relres, iter, resvec] = gmres(f, b, [], tol, maxit);
  fprintf('GMRES: flag = %d, iterations = %d, relres = %.2e\n', flag, iter(2), relres);
  Res{k} = resvec;
end

save(filename, 'nu', 'L', 'hx', 'Nx', 'ht', 'Twl', 'Ntw', 'Nit', 'erry', 'errp', 'A', 'rhoT', 'normT', 'boundT', 'Res');
fprintf("Save completed. \n");
% --------------------------------------------- %
% Script to generate data of the weak scalability
% test for the 1D heating-cooling OCP with 
% control constraints using the strategy 2, i.e.,
% first decompose and then semi-smooth Newtwon
% for each local nonlinear problem. Figure 10
% in the paper.
% --------------------------------------------- %
clc; clear; close all

nu = 1e-1; 
umin = 1; umax = 3; 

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

filename = sprintf('HeatCoolConst2data2-512_nu_1e%d_L_%d_hxht_2^%d_Twl_2^%d_umin_%d_umax_%d_Nit_%d.mat',log10(nu), L, log2(hx), log2(Twl), umin, umax, Nit);

if isfile(filename)
  load(filename)
  PlotHeatCoolConst2WS
  disp('Data exists and script stopped.');
  return;
end 

erry = ones(length(Ntw), Nit); errp = erry;  
iterSN = zeros(length(Ntw), Nit);

%same local block matrices for each subdomain
[Mm11, Mm12, Mm21, Mm22] = BuildCNMatrix(A, Nx, ht, Twl/ht, nu, speye(Nx-1), sparse(Nx-1, Nx-1), sparse(Nx-1, Nx-1), speye(Nx-1), true);

for k = 1:length(Ntw)
  Ntw(k)
  t = 0:ht:Ntw(k)*Twl; Nt = length(t)-1;

  %generate global block matrices
  [M11, M12, M21, M22] = BuildCNMatrix(A, Nx, ht, Nt, nu, speye(Nx-1), sparse(Nx-1, Nx-1), sparse(Nx-1, Nx-1), speye(Nx-1), true);

  %get global solutions
  [u, y, p] = SemismoothNewton(M11, M12, M21, M22, Nx, ht, Nt, nu, yhathc(x(2:end-1)', t, Twl, Ntw(k)), y0(x(2:end-1)'), zeros(Nx-1, 1), umin, umax, zeros(Nx-1, Nt+1));

  %time parallel Schwarz iteration
  gy = zeros(Nx-1, Ntw(k)-1); gp = gy;
  for nit = 1:Nit
    gytp = zeros(size(gy)); gptp = gytp;
    ytp = []; ptp = []; 

    for m = 1:Ntw(k)
      if m==1, ytc=y0(x(2:end-1)'); else ytc=gy(:, m-1); end
      if m==Ntw(k), ptc=zeros(Nx-1,1); else ptc=gp(:,m); end

      [um,ym,pm,iter] = SemismoothNewton(Mm11, Mm12, Mm21, Mm22, Nx, ht, Twl/ht, nu, yhathc(x(2:end-1)', t((m-1)*Twl/ht+1:m*Twl/ht+1), Twl, Ntw(k)), ytc, ptc, umin, umax, zeros(Nx-1, Twl/ht+1));

      %keep volume data
      if m==1, ytp=[ytp ym]; else ytp=[ytp ym(:, 2:end)]; end
      if m==Ntw(k), ptp=[ptp pm]; else ptp=[ptp pm(:,1:end-1)]; end

      %keep interface data
      if m < Ntw(k), gytp(:, m) = ym(:, end); end
      if m > 1, gptp(:, m-1) = pm(:, 1); end

      iterSN(k,nit)=iterSN(k,nit)+iter
    end

    %update tc
    gy = gytp; gp = gptp;                   
        
    utp = max(umin, min(ptp/nu, umax));
    
    %compute error
    erry(k, nit) = norm(ht*(full(y)-ytp));
    errp(k, nit) = norm(ht*(full(p)-ptp));
    erru(k, nit) = norm(ht*(full(u)-utp));
  end
end


save(filename, 'nu', 'umin', 'umax', 'L', 'hx', 'Nx', 'ht', 'Twl', 'Ntw', 'Nit', 'erry', 'errp', 'erru', 'iterSN', 'A', 'rhoT', 'normT', 'boundT');
fprintf("Save completed. \n");
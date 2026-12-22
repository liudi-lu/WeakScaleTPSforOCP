% --------------------------------------------- %
% Script to generate data of the weak scalability
% test for a 1D advection-diffusion OCP.
% --------------------------------------------- %
clc; clear; close all

nu = 1e-1;
c = 1;
kap = 1e-2; %1e-1;1e-2;

L = 1; 
hx = 2^-5;
x = 0:hx:L; 
Nx = length(x) - 1;

Pe = c*L/kap %Peclet number

A = A1dAdv(c, kap, hx, Nx-1);

ht = hx;
Twl = 2^-1; 
Ntw = 2.^(1:1:9); 

Nit = 20;  

filename = sprintf('AdvDiff1dWSdata2-512_nu_1e%d_c_%d_kap_1e%d_L_%d_hxht_2^%d_Twl_2^%d_Nit_%d.mat',log10(nu), c, log10(kap), L, log2(hx), log2(Twl), Nit);

if isfile(filename)
  load(filename)
  PlotAdvDiff1dWS
  disp('Data exists and script stopped.');
  return;
end

erry = ones(length(Ntw), Nit); errp = erry; 

Mm = BuildCNMatrix(A, Nx, ht, Twl/ht, nu, speye(Nx-1), sparse(Nx-1, Nx-1), sparse(Nx-1, Nx-1), speye(Nx-1)); 
dMm = decomposition(Mm, 'lu');

rng(0);

for k = 1:length(Ntw)
  Nt = Ntw(k)*Twl/ht

  %time parallel Schwarz iteration
  g = rand(2*(Nx-1)*(Ntw(k)-1),1);
  for nit = 1:Nit
    [g, ytp, ptp] = TPSsolve(g, Ntw(k), Twl, dMm, Nx, x, ht, Nt, zeros(Nt+1, Nx-1));
    erry(k, nit) = norm(ht*full(ytp));
    errp(k, nit) = norm(ht*full(ptp));  
  end
end

save(filename, 'nu', 'c', 'kap', 'L', 'hx', 'x', 'Nx', 'ht', 'Twl', 'Ntw', 'Nit', 'erry', 'errp', 'A');
fprintf("Save completed. \n");
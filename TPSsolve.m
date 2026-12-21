function [gtp, ytp, ptp] = TPSsolve(g, Ntw, Twl, Mm, Nx, x, ht, Nt, F)
% One iteration of time parallel Schwarz solve
% and returns both interface data and volume
% solution.
% Interface unknowns g = [gy(:); gp(:)] with 
% gy, gp of size (Nx-1)x(Ntw-1). 
% gy(:, m) = y(T_m) from window m to window m+1,  
% gp(:, m) = p(T_m) from window m+1 to window m. 
% The fixed point (I-R)g=b with b=TPSsub(0,...,F),
% and can be solved by GMRES with the operator 
% g->g-TPSsub(g,...,0).

Nw = Nt/Ntw;
xi = x(2:end-1);

g = reshape(g, Nx-1, 2*Ntw-2);
gy = g(:, 1:Ntw-1); gp = g(:, Ntw:end);

gytp = zeros(size(gy)); gptp = gytp;
ytp = []; ptp = [];

for m = 1:Ntw
  %volume data on window m
  Yhat = F((m-1)*Nw+1:m*Nw+1,:);

  %interface data for y and p on window m 
  if m==1, ytc=y0(xi); else ytc=gy(:, m-1); end
  if m==Ntw, ptc=zeros(Nx-1,1); else ptc=gp(:,m); end

  %local forward-backward solve on window m
  Fm = BuildCNRHS(Nx, ht, Nw, Yhat, ytc, ptc);
  Xm = Mm\Fm; Xm = reshape(Xm, Nx-1, 2*Nw+2);

  %keep interface data
  if m < Ntw, gytp(:, m) = Xm(:, Nw+1); end
  if m > 1, gptp(:, m-1) = Xm(:, Nw+2); end

  %keep volume data (can be commented if not need)
  ym = Xm(:, 1:Nw+1); pm = Xm(:, Nw+2:end);
  if m==1, ytp=[ytp ym]; else ytp=[ytp ym(:, 2:end)]; end
  if m==Ntw, ptp=[ptp pm]; else ptp=[ptp pm(:,1:end-1)]; end
end

gtp = [gytp(:); gptp(:)];
end
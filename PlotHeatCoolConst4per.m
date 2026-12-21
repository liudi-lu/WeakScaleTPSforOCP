% --------------------------------------------- %
% Script to plot the solution of the periodic 
% heating-cooling OCP with box constraint on
% the control variable for 4 periods. Figure 9
% in the paper.
% --------------------------------------------- %
clc; clear; close all

nu = 1e-1; 
umin = 1; 
umax = 3; 

L = 1;
Nx = 2^7;
x = linspace(0, L, Nx+1);
hx = x(2) - x(1);

A = A1d(hx, Nx-1);

ht = hx;
Twl = 2^-1;
Ntw = 2^2;
t = 0:ht:Ntw*Twl;
Nt = length(t)-1;
    
[M11, M12, M21, M22] = BuildCNMatrix(A, Nx, ht, Nt, nu, speye(Nx-1), sparse(Nx-1, Nx-1), sparse(Nx-1, Nx-1), speye(Nx-1), true);

[u, y, p] = SemismoothNewton(M11, M12, M21, M22, Nx, ht, Nt, nu, yhathc(x(2:end-1)', t, Twl, Ntw), y0(x(2:end-1)'), zeros(Nx-1, 1), umin, umax, zeros(Nx-1, Nt+1));

figure
contourf(x(2:end-1), t, u', 'linewidth', 2);
set(gca, 'fontSize', 15, 'linewidth', 1.5);
xlabel('$x$', 'interpret', 'latex', 'fontsize', 20);
ylabel('$t$', 'interpret', 'latex', 'fontsize', 20);
colorbar()
 
figure
contourf(x(2:end-1), t, y', 'linewidth', 2)
set(gca, 'fontSize', 15, 'linewidth', 1.5);
xlabel('$x$', 'interpret', 'latex', 'fontsize', 20);
ylabel('$t$', 'interpret', 'latex', 'fontsize', 20);
colorbar()
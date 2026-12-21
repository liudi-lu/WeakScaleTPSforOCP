% --------------------------------------------- %
% Script to plot the solution of the periodic 
% heating-cooling OCP for 4 periods. Figure 7
% in the paper.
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
Ntw = 2^2;
t = 0:ht:Ntw*Twl; 
Nt = length(t)-1;

%get one domain solutions
M = BuildCNMatrix(A, Nx, ht, Nt, nu, speye(Nx-1), sparse(Nx-1, Nx-1), sparse(Nx-1, Nx-1), speye(Nx-1));
F = BuildCNRHS(Nx, ht, Nt, yhathc(x(2:end-1), t', Twl, Ntw), y0(x(2:end-1)), sparse(Nx-1, 1));
X = M\F; X = reshape(X, Nx-1, 2*Nt+2);
y = X(:, 1:Nt+1); p = X(:, Nt+2:end);

figure
contourf(x(2:end-1), t, yhathc(x(2:end-1), t', Twl, Ntw), 'lineWidth', 2);
set(gca, 'fontSize', 15, 'linewidth', 1.5);
xlabel('$x$', 'interpret', 'latex', 'fontSize', 20);
ylabel('$t$', 'interpret', 'latex', 'fontSize', 20);
colorbar()

figure
contourf(x(2:end-1), t, y', 'lineWidth', 2);
set(gca, 'fontSize', 15, 'linewidth', 1.5);
xlabel('$x$', 'interpret', 'latex', 'fontSize', 20);
ylabel('$t$', 'interpret', 'latex', 'fontSize', 20);
colorbar()

figure
contourf(x(2:end-1), t, p'/nu, 'lineWidth', 2);
set(gca, 'fontSize', 15, 'linewidth', 1.5);
xlabel('$x$', 'interpret', 'latex', 'fontSize', 20);
ylabel('$t$', 'interpret', 'latex', 'fontSize', 20);
colorbar()
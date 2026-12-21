% --------------------------------------------- %
% Script to generate the figure for 
% \widetilde \rho w.r.t. \lambda_m for four
% \nu and four \Delta t. Figure 4 in the paper. 
% --------------------------------------------- %
clc; clear; close all

%Problem settings 
Nh = 2^7; 
hx = 1/Nh; 
dT = hx;
nu = 10^-2;

%Create Laplacian and compute eigendecomposition
ve = ones(Nh,1);
Dxx = -spdiags([ve -2*ve ve], [-1 0 1], Nh, Nh); % Laplacian in x;
dvec = eig(Dxx/hx^2);


figure
nuvec=[1e-1,1e-3,1e-5,1e-7];
lineStyles = {'o-', '-x', '-s', '-+'};
for j=1:length(nuvec)
  nu=nuvec(j);

  for i=1:length(dvec)
    d = dvec(i);
    sgm = sqrt(d^2 + 1/nu);
        
    %Define hyperbolic functions
    sh = @(tj) sinh(sgm * tj);
    ch = @(tj) cosh(sgm * tj);

    %Define C_1 and C_2 for only \Delta t
    C1dt = @(dt) -(1/nu)*sh(dt)/(sgm*ch(dt) + d*sh(dt));
    C2dt = @(dt) sgm/(sgm*ch(dt) + d*sh(dt));
    bound(i)=sqrt(nu*C1dt(dT)^2+C2dt(dT)^2);
  end
  plot(1:length(dvec), bound, lineStyles{j}, 'linewidth', 2,'markersize',10);
  hold on
end
hold off
set(gca,'linewidth',1.5,'fontsize',15);
grid on;
xlim([1 length(dvec)]);
xlabel('$m$','interpret','latex','fontsize',21);
ylabel('$$\widetilde \rho(\lambda_m)$','interpret','latex','fontsize',21);
legend('$$\nu=10^{-1}$$','$$\nu=10^{-3}$$','$$\nu=10^{-5}$$','$$\nu=10^{-7}$$','interpreter','latex','fontsize',21,'location','northeast');


%saveas(gca,'rhotilde_vs_nu','epsc');


figure
nu=1e-2;
htvec=[1e-1,1e-2,1e-3,1e-4];
lineStyles = {'o-', '-x', '-s', '-+'};
for j=1:length(htvec)
  dT=htvec(j);

  for i=1:length(dvec)
    d = dvec(i);
    sgm = sqrt(d^2 + 1/nu);

    %Define hyperbolic functions
    sh = @(tj) sinh(sgm * tj);
    ch = @(tj) cosh(sgm * tj);

    %Define C_1 and C_2 for only \Delta t
    C1dt = @(dt) -(1/nu)*sh(dt)/(sgm*ch(dt) + d*sh(dt));
    C2dt = @(dt) sgm/(sgm*ch(dt) + d*sh(dt));
    bound(i)=sqrt(nu*C1dt(dT)^2+C2dt(dT)^2);
  end
  plot(1:length(dvec), bound, lineStyles{j},'linewidth', 2,'markersize',10);
  hold on
end
hold off
set(gca,'linewidth',1.5,'fontsize',15);
grid on
xlim([1 length(dvec)]);
legend('$$\Delta t=10^{-1}$$','$$\Delta t=10^{-2}$$','$$\Delta t=10^{-3}$$','$$\Delta t=10^{-4}$$','interpreter','latex','fontsize',21,'location','northeast');
xlabel('$m$','interpret','latex','fontsize',21);
ylabel('$$\widetilde \rho(\lambda_m)$', 'interpreter','latex','fontsize',21);


%saveas(gca,'rhotilde_vs_deltat','epsc');
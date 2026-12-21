% --------------------------------------------- %
% Script to generate the figure to compare two
% norms with the spectral radius. Figures 2 and
% 3 in the paper. 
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
d = dvec(end); %% Set eigenvalue! d(1), d(end), d(round(length(d)/2))
sgm = sqrt(d^2 + 1/nu);

%Define hyperbolic functions
sh = @(tj) sinh(sgm*tj);
ch = @(tj) cosh(sgm*tj);

%Define C_1 and C_2 for only \Delta t
C1dt = @(dt) -(1/nu)*sh(dt) / (sgm*ch(dt) + d*sh(dt));
C2dt = @(dt) sgm/(sgm*ch(dt) + d*sh(dt));

%block matrices
T0 = [0,-nu*C1dt(dT);C1dt(dT),0];
Tl = [C2dt(dT),0;0,0];
Tr = [0,0;0,C2dt(dT)];

Nvec = [5:5:30];
rhovec = zeros(length(Nvec),1);
normvec = zeros(length(Nvec),1);
bound = sqrt(nu*C1dt(dT)^2+C2dt(dT)^2);

for i = 1:length(Nvec) %Loop over subdomains
  N=Nvec(i);

  Tn=kron(eye(N),T0)+kron(diag(ones(N-1,1),1),Tr)+kron(diag(ones(N-1,1),-1),Tl);
  lambda=eig(Tn);

  rhovec(i)=abs(max(abs(lambda)));
  normvec(i)=norm(Tn,'inf');
end

figure
plot(Nvec,rhovec,'k-o',Nvec,normvec,'k--s','markersize',15,'linewidth',2);
set(gca,'fontsize',16);
set(gca,'linewidth',1.5);
grid on
xlabel('$N$', 'interpret','latex','fontsize',21);
legend('$$\rho(T_{N,m}^{PS})$$','$$\|T_{N,m}^{PS}\|_{\infty}$$','fontsize',21,'interpreter','latex','location','southeast'); 


%saveas(gca, 'low_frequency_rhovsinf','epsc');


figure
plot(Nvec,rhovec,'k-o',Nvec,normvec,'k--s',Nvec,bound*ones(1,length(Nvec)),'k-.^','markersize',15,'linewidth',2);
set(gca,'fontsize',16);
set(gca,'linewidth',1.5)
grid on
xlabel('$N$', 'interpret','latex','fontsize',21);
legend('$$\rho(T_{N,m}^{PS})$$','$$\|T_{N,m}^{PS}\|_{\infty}$$','$$\widetilde \rho(\lambda_m)$$','fontsize',21,'interpreter','latex','location','southeast');


%saveas(gca,'low_frequency','epsc');
%saveas(gca,'high_frequency','epsc');
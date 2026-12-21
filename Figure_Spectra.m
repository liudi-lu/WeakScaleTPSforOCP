% --------------------------------------------- %
% Script to generate the figure for the clustering
% of the eigenvalues of the iteration matrix.
% Figure 5 in the paper.  
% --------------------------------------------- %
clc; clear; close all
                            
%Problem settings  
Nh = 2^7; 
hx = 1/Nh; 
ht = hx;
      

      
%First picture m=1, nu=1e-2.
nu = 10^-2;

%Create Laplacian and compute eigendecomposition
ve = ones(Nh,1);
Dxx = -spdiags([ve -2*ve ve], [-1 0 1], Nh, Nh); % Laplacian in x;
dvec = eig(Dxx/hx^2);
d = dvec(1);
sgm = sqrt(d^2 + 1/nu);

%Define hyperbolic functions
sh = @(tj) sinh(sgm*tj);
ch = @(tj) cosh(sgm*tj);

%Define C_1 and C_2 for only \Delta t
C1dt = @(dt) -(1/nu)*sh(dt)/(sgm*ch(dt) + d*sh(dt));
C2dt = @(dt) sgm/(sgm*ch(dt) + d*sh(dt));

%block matrices
T0 = [0,-nu*C1dt(ht);C1dt(ht),0];
Tl = [C2dt(ht),0;0,0];
Tr = [0,0;0,C2dt(ht)];

%Test 100 subdomains
thetavec=linspace(-pi,pi,10000);
mum=C2dt(ht)*cos(thetavec)-sqrt(-nu*C1dt(ht)^2-C2dt(ht)^2*sin(thetavec).^2);
mup=C2dt(ht)*cos(thetavec)+sqrt(-nu*C1dt(ht)^2-C2dt(ht)^2*sin(thetavec).^2);

colors={'bo','rx','m^'};
Nvec=[10,50,100];

figure(1)
plot(real(mum),imag(mum),'k--','linewidth',2);
hold on
h=plot(real(mup),imag(mup),'k--','linewidth',2);
h.Annotation.LegendInformation.IconDisplayStyle = 'off';
for i = 1:length(Nvec)
  N=Nvec(i);
  Tn=kron(eye(N),T0)+kron(diag(ones(N-1,1),1),Tr)+kron(diag(ones(N-1,1),-1),Tl);
    
  d=eig(Tn);
  plot(real(d),imag(d),colors{i});  
end
hold off
set(gca,'fontsize',16);
set(gca,'linewidth',1.5);
grid on
xlabel('$\Re z$', 'interpret','latex','fontsize',21);
ylabel('$\Im z$', 'interpret','latex','fontsize',21);
legend('$\sigma(T)$', '$\sigma(T_{10,1})$', '$\sigma(T_{50,1})$', '$\sigma(T_{100,1})$','fontsize',21,'interpreter','latex'); 


%saveas(gca, 'spectrum1', 'epsc');
                                    



%Second picture m=1, nu=1e-4
nu = 10^-4;

%Create Laplacian and compute eigendecomposition
ve = ones(Nh,1);
Dxx = -spdiags([ve -2*ve ve], [-1 0 1], Nh, Nh); % Laplacian in x;
dvec = eig(Dxx/hx^2);
d = dvec(1);
sgm = sqrt(d^2 + 1/nu);

%Define hyperbolic functions
sh = @(tj) sinh(sgm*tj);
ch = @(tj) cosh(sgm*tj);

%Define C_1 and C_2 for only \Delta t
C1dt = @(dt) -(1/nu)*sh(dt)/(sgm*ch(dt) + d*sh(dt));
C2dt = @(dt) sgm/(sgm*ch(dt) + d*sh(dt));

%block matrices
T0=[0,-nu*C1dt(ht);C1dt(ht),0];
Tl=[C2dt(ht),0;0,0];
Tr=[0,0;0,C2dt(ht)];

%Test 100 subdomains
thetavec=linspace(-pi,pi,10000);
mum=C2dt(ht)*cos(thetavec)-sqrt(-nu*C1dt(ht)^2-C2dt(ht)^2*sin(thetavec).^2);
mup=C2dt(ht)*cos(thetavec)+sqrt(-nu*C1dt(ht)^2-C2dt(ht)^2*sin(thetavec).^2);

colors={'bo','rx','m^'};
Nvec=[10,50,100];

figure(2)
if norm(real(mum))>1e-5
  plot(real(mum), imag(mum), 'k--', 'linewidth', 2);
  hold on
  h=plot(real(mup), imag(mup), 'k--', 'linewidth', 2);
  h.Annotation.LegendInformation.IconDisplayStyle = 'off';
else
  plot(real(mum), imag(mum), 'k-o', 'linewidth', 2);
  hold on
  h=plot(real(mup), imag(mup), 'k-o', 'linewidth', 2);
  h.Annotation.LegendInformation.IconDisplayStyle = 'off';
end
xlim([-1.1,1.1]);
ylim([-1.1,1.1]);

for i = 1:length(Nvec)
  N=Nvec(i);
  Tn=kron(eye(N),T0)+kron(diag(ones(N-1,1),1),Tr)+kron(diag(ones(N-1,1),-1),Tl);
    
  d=eig(Tn);
  plot(real(d),imag(d),colors{i});  
end
hold off
set(gca,'fontsize',16);
set(gca,'linewidth',1.5);
grid on
xlabel('$\Re z$', 'interpret','latex','fontsize',21);
ylabel('$\Im z$', 'interpret','latex','fontsize',21);
legend('$\sigma(T)$', '$\sigma(T_{10,1})$', '$\sigma(T_{50,1})$', '$\sigma(T_{100,1})$','fontsize',21,'interpreter','latex'); 

%saveas(gca, 'spectrum2', 'epsc');



                                
%Third picture m=M, nu=1e-2
nu = 10^-2;

%Create Laplacian and compute eigendecomposition
ve = ones(Nh,1);
Dxx = -spdiags([ve -2*ve ve], [-1 0 1], Nh, Nh); % Laplacian in x;
dvec = eig(Dxx/hx^2);
d = dvec(end);
sgm = sqrt(d^2 + 1/nu);

%Define hyperbolic functions
sh = @(tj) sinh(sgm*tj);
ch = @(tj) cosh(sgm*tj);

%Define C_1 and C_2 for only \Delta t
C1dt = @(dt) -(1/nu)*sh(dt)/(sgm*ch(dt) + d*sh(dt));
C2dt = @(dt) sgm/(sgm*ch(dt) + d*sh(dt));

%block matrices
T0=[0,-nu*C1dt(ht);C1dt(ht),0];
Tl=[C2dt(ht),0;0,0];
Tr=[0,0;0,C2dt(ht)];

%Test 100 subdomains
thetavec=linspace(-pi,pi,10000);
mum=C2dt(ht)*cos(thetavec)-sqrt(-nu*C1dt(ht)^2-C2dt(ht)^2*sin(thetavec).^2);
mup=C2dt(ht)*cos(thetavec)+sqrt(-nu*C1dt(ht)^2-C2dt(ht)^2*sin(thetavec).^2);

colors={'bo','rx','m^'};
Nvec=[10,50,100];

figure(3)
if norm(real(mum))>1e-5
  plot(real(mum), imag(mum), 'k--', 'linewidth', 2, 'markersize', 15);
  hold on
  h=plot(real(mup), imag(mup), 'k--', 'linewidth', 2, 'markersize', 15);
  h.Annotation.LegendInformation.IconDisplayStyle = 'off';
else
  plot(real(mum), imag(mum), 'k-o', 'linewidth', 2, 'markersize', 15);
  hold on
  h=plot(real(mup), imag(mup), 'k-o', 'linewidth', 2, 'markersize', 15);
  h.Annotation.LegendInformation.IconDisplayStyle = 'off';
end

for i = 1:length(Nvec)
  N=Nvec(i);
  Tn=kron(eye(N),T0)+kron(diag(ones(N-1,1),1),Tr)+kron(diag(ones(N-1,1),-1),Tl);

  d=eig(Tn);
  plot(real(d),imag(d),colors{i}, 'linewidth', 1.5, 'markersize', 10);  
end
hold off
set(gca,'fontsize',16);
set(gca,'linewidth',1.5);
grid on
xlim([-1 1]);
ylim([1.1*min(imag(mum)),1.1*max(imag(mup))]);
xlabel('$\Re z$', 'interpret','latex','fontsize',21);
ylabel('$\Im z$', 'interpret','latex','fontsize',21);
legend('$\sigma(T)$', '$\sigma(T_{10,M})$', '$\sigma(T_{50,M})$', '$\sigma(T_{100,M})$','fontsize',21,'interpreter','latex'); 


%saveas(gca, 'spectrum3', 'epsc');




%Fourth picture m=M, nu=1e-4
nu = 10^-4;

%Create Laplacian and compute eigendecomposition
ve = ones(Nh,1);
Dxx = -spdiags([ve -2*ve ve], [-1 0 1], Nh, Nh); % Laplacian in x;
dvec = eig(Dxx/hx^2);
d = dvec(end);
sgm = sqrt(d^2 + 1/nu);

%Define hyperbolic functions
sh = @(tj) sinh(sgm*tj);
ch = @(tj) cosh(sgm*tj);

%Define C_1 and C_2 for only \Delta t
C1dt = @(dt) -(1/nu)*sh(dt)/(sgm*ch(dt) + d*sh(dt));
C2dt = @(dt) sgm/(sgm*ch(dt) + d*sh(dt));

%block matrices
T0=[0,-nu*C1dt(ht);C1dt(ht),0];
Tl=[C2dt(ht),0;0,0];
Tr=[0,0;0,C2dt(ht)];

%Test 100 subdomains
thetavec=linspace(-pi,pi,10000);
mum=C2dt(ht)*cos(thetavec)-sqrt(-nu*C1dt(ht)^2-C2dt(ht)^2*sin(thetavec).^2);
mup=C2dt(ht)*cos(thetavec)+sqrt(-nu*C1dt(ht)^2-C2dt(ht)^2*sin(thetavec).^2);

colors={'bo','rx','m^'};
Nvec=[10,50,100];

figure(4)
if norm(real(mum))>1e-5
  plot(real(mum), imag(mum), 'k--', 'linewidth', 2, 'markersize', 15);
  hold on
  h=plot(real(mup), imag(mup), 'k--', 'linewidth', 2, 'markersize', 15);
  h.Annotation.LegendInformation.IconDisplayStyle = 'off';
else
  plot(real(mum), imag(mum), 'k-o', 'linewidth', 2, 'markersize', 15);
  hold on
  h=plot(real(mup), imag(mup), 'k-o', 'linewidth', 2, 'markersize', 15);
  h.Annotation.LegendInformation.IconDisplayStyle = 'off';
end

for i = 1:length(Nvec)
  N=Nvec(i);
  Tn=kron(eye(N),T0)+kron(diag(ones(N-1,1),1),Tr)+kron(diag(ones(N-1,1),-1),Tl);
    
  d=eig(Tn);
  plot(real(d),imag(d),colors{i}, 'linewidth', 1.5, 'markersize', 10);
end
hold off
set(gca,'fontsize',16);
set(gca,'linewidth',1.5);
grid on;
xlim([-1 1]);
ylim([1.1*min(imag(mum)),1.1*max(imag(mup))]);
xlabel('$\Re z$', 'interpret','latex','fontsize',21);
ylabel('$\Im z$', 'interpret','latex','fontsize',21);
legend('$\sigma(T)$', '$\sigma(T_{10,M})$', '$\sigma(T_{50,M})$', '$\sigma(T_{100,M})$','fontsize',21,'interpreter','latex'); 

%saveas(gca, 'spectrum4', 'epsc');
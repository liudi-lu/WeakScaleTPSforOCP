% --------------------------------------------- %
% Script to generate data of the weak scalability
% test for the 1D heating-cooling OCP with 
% control constraints using the strategy 1, i.e.,
% first semi-smooth Newtwon and then TPS for each 
% local linear correction system.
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

filename = sprintf('HeatCoolConstdata2-512_nu_1e%d_L_%d_hxht_2^%d_Twl_2^%d_umin_%d_umax_%d.mat',log10(nu), L, log2(hx), log2(Twl), umin, umax);

if isfile(filename)
  load(filename);
  IterSN  
  IterSum
  IterMean
  disp('Data exists and script stopped.');
  return;
end 

IterSum = zeros(length(Ntw), 1);
IterMean = IterSum; IterSN = IterSum;

%same local block matrices for each subdomain
[Mm11, Mm12, Mm21, Mm22] = BuildCNMatrix(A, Nx, ht, Twl/ht, nu, speye(Nx-1), sparse(Nx-1, Nx-1), sparse(Nx-1, Nx-1), speye(Nx-1), true);

for k = 1:length(Ntw)
  Ntw(k)
  t = 0:ht:Ntw(k)*Twl; Nt = length(t)-1;

  %generate global space time block matrices
  [M11, M12, M21, M22] = BuildCNMatrix(A, Nx, ht, Nt, nu, speye(Nx-1), sparse(Nx-1, Nx-1), sparse(Nx-1, Nx-1), speye(Nx-1), true);

  %initial guess
  u = zeros(Nx-1, Nt+1);
  %projection onto the feasible set                       
  u = max(umin, min(u, umax)); 
                   
  %define forward rhs
  fy = ht*(u(:,1:end-1) + u(:,2:end))/2;
  %add IC        
  fy = [y0(x(2:end-1)'); fy(:)]; 
  %solve forward                 
  y = M11\fy; y = reshape(y, Nx-1, Nt+1);         

  %define backward rhs
  fp = ht*(y(:,1:end-1) + y(:,2:end) - yhathc(x(2:end-1)', t(1:end-1), Twl, Ntw(k)) - yhathc(x(2:end-1)', t(:,2:end), Twl, Ntw(k)))/2;
  %add FC 
  fp = [fp(:); zeros(Nx-1, 1)];   
  %solve backward                
  p = M22\fp; 
  %compute pointwise projection derivative                                    
  H = spdiags((p/nu<=umax).*(p/nu>=umin), 0, length(p), length(p));                                                  
  p = reshape(p, Nx-1, Nt+1);

  %compute F(u^0)
  Fu = u - max(umin, min(p/nu, umax)); 

  %compute initial residual           
  ResRel = norm(Fu);                              
                   
  %iter count inside SSN
  IterPerSN=[]; 

  %semismooth Newton
  while ResRel(end)/ResRel(1) > 1e-9                   
    %global matrix for linsys correction
    GlobalMatrix = [M11, M12*H; M21, M22];
    %global linsys rhs
    RhsLin = ht*(Fu(:, 1:end-1)+Fu(:, 2:end))/2;

    ResLin = norm(RhsLin(:),'inf');

    %time parallel Schwarz iteration
    gy = zeros(Nx-1, Ntw(k)-1); gp = gy;
    ItCount=1; %inner TPS count
    while ResLin(end) > 1e-12
      gytp = zeros(size(gy)); gptp = gytp;
      dy = []; dp = []; 

      for m = 1:Ntw(k)
        if m==1, ytc=zeros(Nx-1,1); else ytc=gy(:,m-1); end
        if m==Ntw(k), ptc=zeros(Nx-1,1); else ptc=gp(:,m); end

        Hm = H((m-1)*Twl/ht*(Nx-1)+1:(m*Twl/ht+1)*(Nx-1), (m-1)*Twl/ht*(Nx-1)+1:(m*Twl/ht+1)*(Nx-1));
        [dym, dpm] = LinSolConst(Nx, Twl/ht, [Mm11, Mm12*Hm; Mm21, Mm22], RhsLin(:, (m-1)*Twl/ht+1:m*Twl/ht), ytc, ptc);

        %keep volume data
        if m==1, dy=[dy dym]; else dy=[dy dym(:,2:end)]; end
        if m==Ntw(k), dp=[dp dpm]; else dp=[dp dpm(:,1:end-1)]; end

        %keep interface data
        if m<Ntw(k), gytp(:,m)=dym(:,end); end
        if m>1, gptp(:,m-1)=dpm(:,1); end
      end

      %compute residual for TPS linsys solve 
      InnerRes = GlobalMatrix*[dy(:);dp(:)] + [zeros(Nx-1,1); RhsLin(:); zeros(length(dp(:)),1)];
      ResLin = [ResLin norm(InnerRes,'inf')];

      %update interface data and TPS count
      gy = gytp; gp = gptp;
      ItCount = ItCount+1; 
    end

    IterPerSN = [IterPerSN, ItCount-1];

    %compute delta u                     
    du = H*dp(:)/nu - Fu(:);                                
    du = reshape(du, Nx-1, Nt+1);

    %update solutions and indicator matrix
    u = u+du; y = y+dy; p = p+dp; 
    H = spdiags((p(:)/nu<=umax).*(p(:)/nu>=umin), 0, length(p(:)), length(p(:)));

    %compute F(u^k) and relative residual
    Fu = u - max(umin, min(p/nu, umax));                    
    ResRel = [ResRel norm(Fu)];
  end

  IterSum(k) = sum(IterPerSN);
  IterMean(k) = mean(IterPerSN);
  IterSN(k) = length(ResRel)-1;
  fprintf("SMNewton It.: %d | PSM It. (T): %d | PSM It. (A): %.1f  \n", IterSN(k), IterSum(k), IterMean(k));
end

save(filename, 'nu', 'umin', 'umax', 'L', 'hx', 'Nx', 'ht', 'Twl', 'Ntw', 'y', 'p', 'u', 'IterSum', 'IterMean', 'IterSN');
fprintf("Save completed. \n");

figure
plot(Ntw, IterMean, '-*', 'linewidth', 2, 'MarkerSize', 15);
set(gca, 'fontSize', 15, 'linewidth', 1.5);
xlim([Ntw(1) Ntw(end)]); 
ylim([10 max(IterMean)]);
grid on
xlabel('Nb of time windows', 'interpret', 'latex', 'fontSize', 15);
ylabel('Nb of PSM It. (A)', 'interpret', 'latex', 'fontSize', 15);
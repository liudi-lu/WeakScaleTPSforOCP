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

ht = hx;

Twl = 2^-1; 
Ntw = 2.^(1:1:9);

A = A1d(hx, Nx-1);
dvec = eig(A);                
d = min(abs(dvec));
[rhoT, normT, boundT] = Computebound(d, nu, Twl, Ntw(end));

filename = sprintf('HeatCooldata2-512_nu_1e%d_L_%d_hxht_2^%d_Twl_2^%d_Nit_%d.mat',log10(nu), L, log2(hx), log2(Twl), Nit);

if isfile(filename)
  disp('Data exists and script stopped.');
  return;
end 

Nit = 10;
erry = ones(length(Ntw), Nit); errp = erry;  

for k = 1:length(Ntw)
  n = Ntw(k) 
  t = 0:ht:n*Twl; 
  Nt = length(t)-1;

  %get one domain solutions
  M = BuildCNMatrix(A, Nx, ht, Nt, nu, speye(Nx-1), sparse(Nx-1, Nx-1), sparse(Nx-1, Nx-1), speye(Nx-1));
  F = BuildCNRHS(Nx, ht, Nt, yhathc(x(2:end-1), t', Twl, n), y0(x(2:end-1)), sparse(Nx-1, 1));
  U = M\F; U = reshape(U, Nx-1, 2*Nt+2);
  y = U(:, 1:Nt+1); p = U(:, Nt+2:end);

  %same space time matrix for each subdomain
  Mm = BuildCNMatrix(A, Nx, ht, Twl/ht, nu, speye(Nx-1), sparse(Nx-1, Nx-1), sparse(Nx-1, Nx-1), speye(Nx-1));
  dMm = decomposition(Mm, 'lu'); 
    
  gl = zeros(Nx-1, n-1); gr = gl; 
  for nit = 1:Nit
    %temperal variables
    gltp = zeros(size(gl)); grtp = gltp;
    ytp = [];ptp = [];                      

    for m = 1:n
      if m == 1
        %build and solve subsystem
        F1 = BuildCNRHS(Nx, ht, Twl/ht, yhathc(x(2:end-1), t(1:Nt/n+1)', Twl, n), y0(x(2:end-1)), gr(:, 1));                
        U1 = dMm\F1; U1 = reshape(U1, Nx-1, 2*Twl/ht+2);
        y1 = U1(:, 1:Twl/ht+1); p1 = U1(:, Twl/ht+2:end);                
                
        %save part solutions and tc
        ytp = [ytp y1]; ptp = [ptp p1(:, 1:end-1)];
        gltp(:, 1) = y1(:, end); 

      elseif m == n
        %build and solve subsystem
        Fn = BuildCNRHS(Nx, ht, Twl/ht, yhathc(x(2:end-1), t((n-1)*Twl/ht+1:end)', Twl, n), gl(:, end), zeros(Nx-1, 1));
        Un = dMm\Fn; Un = reshape(Un, Nx-1, 2*Twl/ht+2);
        yn = Un(:, 1:Twl/ht+1); pn = Un(:, Twl/ht+2:end);

        %save part solutions and tc
        ytp = [ytp yn(:, 2:end)]; ptp = [ptp pn];
        grtp(:, end) = pn(:, 1);
            
      else
        %build and solve subsystem                
        Fm = BuildCNRHS(Nx, ht, Twl/ht, yhathc(x(2:end-1), t((m-1)*Twl/ht+1:m*Twl/ht+1)', Twl, n), gl(:, m-1), gr(:, m)); 
        Um = dMm\Fm; Um = reshape(Um, Nx-1, 2*Twl/ht+2);
        ym = Um(:, 1:Nt/n+1); pm = Um(:, Twl/ht+2:end);

        %save part solutions and tc
        ytp = [ytp ym(:, 2:end)]; ptp = [ptp pm(:, 1:end-1)];
        gltp(:, m) = ym(:, end); grtp(:, m-1) = pm(:, 1);   
      end
    end

    %update tc
    gl = gltp; gr = grtp;                   
    %compute error  
    erry(k,nit) = norm(ht*(full(y)-ytp));
    errp(k,nit) = norm(ht*(full(p)-ptp));
  end
end

save(filename, 'nu', 'L', 'hx', 'Nx', 'ht', 'Twl', 'Ntw', 'Nit', 'erry', 'errp', 'A', 'rhoT', 'normT', 'boundT');
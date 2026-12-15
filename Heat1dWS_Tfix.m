% --------------------------------------------- %
% Script to generate the figure of the strong
% scalability test for a 1D heat OCP with 
% manufactured solutions for a fixed time 
% length T. The number of time windows is    
% increased while the time step size decreases 
% accordingly to keep the same problem size 
% within each time window. 
% --------------------------------------------- %
clc; clear; close all

nu = 1e-1;

L = 1; 
hx = 2^-5;
x = 0:hx:L;
Nx = length(x) - 1;

T = 1;
Ntw = 2.^(1:1:4);
Ht = 2.^(-5:-1:-8);
Twl = 1./Ntw;

A = A1d(hx, Nx-1);
dvec = eig(A);                
d = min(abs(dvec));

Nit = 10;                   
erry = ones(length(Ntw), Nit); errp = erry;

for k = 1:length(Ntw)
  t = 0:Ht(k):T;
  Nt = T/Ht(k);

  %solve for one domain reference solutions
  M = BuildCNMatrix(A, Nx, Ht(k), Nt, nu, speye(Nx-1), sparse(Nx-1, Nx-1), sparse(Nx-1, Nx-1), speye(Nx-1));
  F = BuildCNRHS(Nx, Ht(k), Nt, yhat(x(2:end-1), t', t(end), nu), y0(x(2:end-1)), sparse(Nx-1, 1));
  U = M\F; U = reshape(U, Nx-1, 2*Nt+2);
  y = U(:, 1:Nt+1); p = U(:, Nt+2:end);

  %same space time matrix for each subdomain
  Mm = BuildCNMatrix(A, Nx, Ht(k), Twl(k)/Ht(k), nu, speye(Nx-1), sparse(Nx-1, Nx-1), sparse(Nx-1, Nx-1), speye(Nx-1)); 
  dMm = decomposition(Mm, 'lu');

  %transmission conditions (tc)
  gl = zeros(Nx-1, Ntw(k)-1); gr = gl; 

  for nit = 1:Nit
    %temporal tc and sol
    gltp = zeros(size(gl)); grtp = gltp;
    ytp = [];ptp = [];

    for m = 1:Ntw(k)
      if m == 1
        %build rhs and solve in Q1
        F1 = BuildCNRHS(Nx, Ht(k), Twl(k)/Ht(k), yhat(x(2:end-1), t(1:Twl(k)/Ht(k)+1)', t(end), nu), y0(x(2:end-1)), gr(:, 1));               
        U1 = Mm\F1; U1 = reshape(U1, Nx-1, 2*Twl(k)/Ht(k)+2);
        y1 = U1(:, 1:Twl(k)/Ht(k)+1); p1 = U1(:, Twl(k)/Ht(k)+2:end);
            
        %assemble solutions and tc in Q1
        ytp = [ytp y1]; ptp = [ptp p1(:, 1:end-1)];
        gltp(:, 1) = y1(:, end);

      elseif m == Ntw(k)
        %build rhs and solve in Qn
        Fn = BuildCNRHS(Nx, Ht(k), Twl(k)/Ht(k), yhat(x(2:end-1), t((Ntw(k)-1)*Twl(k)/Ht(k)+1:end)', t(end), nu), gl(:, end), sparse(Nx-1, 1));        
        Un = Mm\Fn; Un = reshape(Un, Nx-1, 2*Twl(k)/Ht(k)+2);
        yn = Un(:, 1:Twl(k)/Ht(k)+1); pn = Un(:, Twl(k)/Ht(k)+2:end);

        %assemble solutions and tc in Qn
        ytp = [ytp yn(:, 2:end)]; ptp = [ptp pn];
        grtp(:, end) = pn(:, 1);

      else
        %build rhs and solve in Qm               
        Fm = BuildCNRHS(Nx, Ht(k), Twl(k)/Ht(k), yhat(x(2:end-1), t((m-1)*Twl(k)/Ht(k)+1:m*Twl(k)/Ht(k)+1)', t(end), nu), gl(:, m-1), gr(:, m));
        Um = Mm\Fm; Um = reshape(Um, Nx-1, 2*Twl(k)/Ht(k)+2);
        ym = Um(:, 1:Twl(k)/Ht(k)+1); pm = Um(:, Twl(k)/Ht(k)+2:end);

        %assemble solutions and tc in Qm
        ytp = [ytp ym(:, 2:end)]; ptp = [ptp pm(:, 1:end-1)];
        gltp(:, m) = ym(:, end); grtp(:, m-1) = pm(:, 1);   
      end
    end

    %update tc and compute L^2 error
    gl = gltp; gr = grtp;                   
    erry(k,nit) = norm(Ht(k)*(full(y)-ytp));
    errp(k,nit) = norm(Ht(k)*(full(p)-ptp));   
  end
end

markers = {'*','s','+','o'};
nMarkers = length(markers);
boundT = zeros(1, length(Ntw));

figure
for k = 1:length(Ntw)
  semilogy(1:Nit, (erry(k, :)+errp(k, :))/(erry(k, 1)+errp(k, 1)), '--', 'Marker', markers{mod(k-1,length(markers))+1}, 'DisplayName', sprintf('$$N = $$ %d', Ntw(k)), 'linewidth', 2, 'MarkerSize', 15);
  hold on
  [~, ~, boundT(k)] = Computebound(d, nu, Twl(k), Ntw(k));
end
semilogy(6:8, 2.5e-4*boundT(1).^(1:3), 'DisplayName', sprintf('$$N = $$ %d Theo. Pred.', Ntw(1)), 'linewidth', 2);
semilogy(6:8, 2e-3*boundT(2).^(1:3), 'DisplayName', sprintf('$$N = $$ %d Theo. Pred.', Ntw(2)), 'linewidth', 2);
semilogy(6:8, 2e-2*boundT(3).^(1:3), 'DisplayName', sprintf('$$N = $$ %d Theo. Pred.', Ntw(3)), 'linewidth', 2);
semilogy(6:8, 1.5e-1*boundT(4).^(1:3), 'DisplayName', sprintf('$$N = $$ %d Theo. Pred.', Ntw(4)), 'linewidth', 2);
hold off
set(gca, 'FontSize', 15); 
set(gca, 'linewidth', 1.5);
grid on
ax = gca;
ax.YMinorGrid = 'off';
xlim([1 Nit]); ylim([1e-10 1e0]);
xlabel('Iteration', 'interpreter', 'latex', 'FontSize', 20);
ylabel('$$L^2$$ error', 'interpreter', 'latex', 'FontSize', 20);
legend('interpreter', 'latex', 'location', 'southwest', 'FontSize', 20);


%saveas(gca, 'HeatSS1d_nu_1e-1_L_1_hx_2^-5_T_1_Ntw_2^1-4_Ht_2^-5-8_Nit_10_Ntw_2-16', 'epsc');
function [u, y, p, iter] = SemismoothNewton(M11, M12, M21, M22, Nx, ht, Nt, nu, yd, y0, pT, umin, umax, u)
% Semi-smooth Newton solve for box constraint on
% the control variable. The matrix H is to check
% pointwise whether the control is within the 
% feasible set, thus only contains 0 and 1.

maxit = 10; tol = 1e-12;

%projection onto the feasible set
u=max(umin, min(u, umax));
    
%define forward rhs
fy = ht*(u(:, 1:end-1) + u(:, 2:end))/2;
%add IC
fy = [y0; fy(:)];
%solve forward
y = M11\fy; y = reshape(y, Nx-1, Nt+1);

%define backward rhs
fp = ht*(y(:, 1:end-1) + y(:, 2:end) - yd(:, 1:end-1) - yd(:, 2:end))/2;
%add FC
fp = [fp(:); pT]; 
%solve backward                             
p = M22\fp;  
%compute pointwise projection derivative                                 
H = spdiags((p/nu<=umax).*(p/nu>=umin), 0, length(p), length(p));

%compute initial residual
p = reshape(p, Nx-1, Nt+1);
Fu = u - max(umin, min(p/nu, umax));            
resrel(1)=norm(Fu);
ell=1;

while ell <= maxit && resrel(ell)>tol
  %space-time matrix 
  M = [M11, M12*H; M21, M22]; 

  %rhs for delta y                    
  Fdy = -ht*(Fu(:, 1:end-1) + Fu(:, 2:end))/2;
  %add IC    
  Fdy = [zeros(Nx-1, 1); Fdy(:)];
  %rhs for delta p                 
  Fdp = zeros((Nx-1)*(Nt+1), 1); 
  %concatenate rhs                 
  Rhs = [Fdy; Fdp];                               

  %solve full system
  dX = M\Rhs; dX = reshape(dX, Nx-1, 2*Nt+2);     
  dy = dX(:, 1:Nt+1); dp = dX(:, Nt+2:end);

  %compute delta u
  du = H*dp(:)/nu - Fu(:);                        
  du = reshape(du, Nx-1, Nt+1);

  %update
  u = u+du; y = y+dy; p = p+dp;                  
    
  %compute pointwise projection derivative
  pvec=p(:);
  H = spdiags((pvec/nu<=umax).*(pvec/nu>=umin), 0, length(pvec), length(pvec)); 
  
  %compute residual    
  Fu = u - max(umin, min(p/nu, umax));            
  resrel(ell+1)=norm(Fu)/resrel(1);
  ell=ell+1;
end 

iter=ell-1;
if ell==maxit+1
  fprintf("Semismooth Newton did not converged in %d iterations\n",maxit);
end

end
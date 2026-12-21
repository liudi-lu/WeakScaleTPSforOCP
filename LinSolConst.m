function [dy, dp] = LinSolConst(Nx, Nt, M, Rhsy, y0, pT) 
% Function to solve linear correction system in
% the control box constraint case within the 
% semi-smooth Newton iteration.

%assemble rhs, ic, fc
F = [y0; -Rhsy(:); zeros((Nx-1)*Nt, 1); pT]; 

X = M\F; X = reshape(X, Nx-1, 2*Nt+2);
dy = X(:, 1:Nt+1); dp = X(:, Nt+2:end);
end
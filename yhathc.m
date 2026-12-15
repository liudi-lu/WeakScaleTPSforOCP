function g = yhathc(x, t, Twl, N)
% Heating-cooling target function
tc = (0:N-1)*Twl + Twl/2;   %time centers 
g = 0; 
for n = 1:N
    g = g + 10*exp( -50*((x-0.5).^2 + (t-tc(n)).^2) );
end
end
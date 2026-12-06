function [F,Fp] = CALCfun(x)
% Delivery 1: F = f', Fp = f''.
    u=x-1; F=2*u+.4*u^3; Fp=2+1.2*u^2;
end

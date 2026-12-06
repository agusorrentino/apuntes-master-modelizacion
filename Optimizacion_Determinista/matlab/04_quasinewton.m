%% Broyden: ejemplo de la diapositiva corregido
clear;clc;close all;
F=@(x)[x(1)^2+x(2)-3;x(1)+x(2)^2-3]; x=[1;1]; B=2*eye(2);P=eye(2)/2;
for k=1:20
    q0=F(x);if norm(q0)<1e-10,break;end
    s=-P*q0;xn=x+s;q=F(xn)-q0;
    den=s'*P*q;
    if norm(s)==0 || abs(den)<=eps*norm(s)*norm(P*q),error('Actualizacion singular o estancada');end
    B=B+(q-B*s)*s'/(s'*s);P=P+(s-P*q)*(s'*P)/den;
    assert(norm(B*s-q)<1e-9 && norm(B*P-eye(2))<1e-8);
    x=xn;fprintf('Broyden %d, ||F|| %.3e\n',k,norm(F(x)));
    if k==1,disp(B);disp(P);end
end
disp(x);
%% BFGS: ejemplo de actualización
B=eye(2);P=B;s=[1;1];y=[5;3];rho=1/(y'*s);
Bn=B+y*y'/(y'*s)-(B*s)*(B*s)'/(s'*B*s);
V=eye(2)-rho*s*y';Pn=V*P*V'+rho*s*s';
assert(norm(Bn*s-y)<1e-12 && norm(Bn*Pn-eye(2))<1e-12);
disp(Bn);disp(Pn);
%% BFGS con Armijo en Rosenbrock; saltar actualización sin curvatura positiva
x=[-1;0];P=eye(2); hist=[];
for k=0:1000
    [f,g]=rosen(x);hist(end+1)=f; %#ok<SAGROW>
    if norm(g)<1e-6 || k==1000,break;end
    d=-P*g;
    if ~all(isfinite(d)) || g'*d>=0,P=eye(2);d=-g;end
    t=1;ok=false;
    for j=1:40
        xn=x+t*d;[fn,gn]=rosen(xn);
        if all(isfinite([fn;gn])) && fn<=f+.25*t*g'*d,ok=true;break;end
        t=.5*t;
    end
    if ~ok,warning('Armijo failed');break;end
    s=xn-x;y=gn-g;ys=y'*s;
    if ys>max(0,1e-12*norm(y)*norm(s))
        % Expanded rank-two update: O(n^2), no dense matrix-matrix product.
        Py=P*y;P=P+((ys+y'*Py)/(ys^2))*(s*s')-(Py*s'+s*Py')/ys;
        P=(P+P')/2;
    end
    x=xn;
end
fprintf('BFGS: k %d, f %.4e, ||g|| %.4e\n',k,f,norm(g));
figure;semilogy(0:numel(hist)-1,max(hist,realmin));xlabel('k');ylabel('f');grid on;
function [f,g]=rosen(z)
    x=z(1);y=z(2);r=y-x*x;f=100*r*r+(1-x)^2;g=[-400*x*r+2*(x-1);200*r];
end

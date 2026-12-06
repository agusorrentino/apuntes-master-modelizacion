%% Delivery 1: tareas obligatorias y dos retos, con registros de convergencia
clear; close all; clc;
%% Tarea 1
figure; hold on; set(gca,'YScale','log');
for x0=[1.5,4]
    [sol,h,Fsol,n,v,status]=Newton(x0,50,1e-8,1e-8);
    fprintf('x0 %.1f, sol %.16g, pasos %d, residuo %.3e, %s\n',x0,sol,n,abs(Fsol),status);
    semilogy(1:n,max(abs(diff(v)),realmin),'o-','DisplayName',num2str(x0));
end
legend; grid on; xlabel('k');ylabel('|x_{k+1}-x_k|');
%% Tarea 2
figure; hold on; set(gca,'YScale','log');
for x0=[1.5 4;-.5 2]
    x=x0; hist=[]; n=0; msg='maximum iterations';
    for k=0:50
        [f,g,H]=quartic(x);hist(end+1)=norm(g); %#ok<SAGROW>
        if ~all(isfinite([f;g;H(:)])),msg='nonfinite value';break;end
        if norm(g)<1e-8,msg='gradient tolerance';break;end
        if k==50,break;end
        if rcond(H)<1e-14,msg='ill-conditioned Hessian';break;end
        d=-H\g; z=x+d;
        if any(~isfinite(z)),msg='nonfinite step';break;end
        x=z;n=n+1;
        if norm(d)<1e-8
            [f,g]=quartic(x);hist(end+1)=norm(g); %#ok<SAGROW>
            if norm(g)<1e-8,msg='gradient tolerance';else,msg='small step';end
            break;
        end
    end
    fprintf('2D: pasos %d, f %.3e, ||g|| %.3e, %s\n',n,f,norm(g),msg); disp(x);
    semilogy(0:numel(hist)-1,max(hist,realmin),'o-','DisplayName',mat2str(x0'));
end
legend; grid on; xlabel('k');ylabel('||g_k||');
%% Reto 1
x=-3; f=@(x) exp(x)-x; T=[]; E=[]; msg='maximum iterations';
for k=0:50
    g=exp(x)-1; H=exp(x); E(end+1)=abs(f(x)-1); %#ok<SAGROW>
    if abs(g)<1e-8,msg='gradient tolerance';break;end
    if k==50,break;end
    if ~isfinite(H) || H<realmin,msg='invalid Hessian';break;end
    d=-g/H;t=1;ok=false;
    for j=1:50
        ft=f(x+t*d);
        if isfinite(ft) && ft<=f(x)+.25*t*g*d,ok=true;break;end
        t=.5*t;
    end
    if ~ok,msg='line search failed';break;end
    T(end+1)=t;x=x+t*d; %#ok<SAGROW>
end
fprintf('Reto 1: x %.16g, %s\n',x,msg);
figure; stairs(0:numel(T)-1,T);xlabel('k');ylabel('t_k');grid on;
figure;idx=find(E>0);semilogy(idx-1,E(idx),'o-');xlabel('k');ylabel('|f-1|');grid on;
%% Reto 2
x0=[-1;0];[xN,fN,flagN,oN]=my_newton(x0);
fun=@(z)100*(z(2)-z(1)^2)^2+(1-z(1))^2;
[xS,fS,flagS,oS]=fminsearch(fun,x0,optimset('Display','off','TolX',1e-8,'TolFun',1e-10));
gS=[-400*xS(1)*(xS(2)-xS(1)^2)+2*(xS(1)-1);200*(xS(2)-xS(1)^2)];
Solver={'my_newton';'fminsearch'}; Iter=[oN.iterations;oS.iterations]; F=[fN;fS];
Grad=[oN.gradientNorm;norm(gS)]; Eval=[oN.funcCount;oS.funcCount]; Flag=[flagN;flagS];
Msg={oN.message;oS.message}; disp(table(Solver,Iter,F,Grad,Eval,Flag,Msg));
fprintf('Fallbacks: %d\n',oN.fallbacks);disp([xN xS]);
function [f,g,H]=quartic(z)
    u=z(1)-1;v=z(2)+1; f=u^2+2*v^2+.1*u^4+.1*v^4;
    g=[2*u+.4*u^3;4*v+.4*v^3];H=diag([2+1.2*u^2,4+1.2*v^2]);
end

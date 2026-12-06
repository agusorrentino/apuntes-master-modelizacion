%% Solvers de MATLAB: prácticas y Rosenbrock
clear; close all; clc;
opt0=optimset('Display','off','TolX',1e-8,'TolFun',1e-10,'MaxIter',1000,'MaxFunEvals',5000);
optQ=optimoptions('fminunc','Algorithm','quasi-newton','Display','off',...
    'OptimalityTolerance',1e-8,'StepTolerance',1e-8,'MaxIterations',1000,'MaxFunctionEvaluations',5000);
%% Práctica 1
f=@(x)10-5*exp(-(x-.5).^2)+x.^2;
[xB,fB,b,oB]=fminbnd(f,-2,2,opt0);[xS,fS,s,oS]=fminsearch(f,-2,opt0);[xQ,fQ,q,oQ]=fminunc(f,-2,optQ);
report('fminbnd',xB,fB,b,oB);report('fminsearch',xS,fS,s,oS);report('fminunc',xQ,fQ,q,oQ);
x=linspace(-2,2,500);figure;plot(x,f(x));hold on;plot([xB xS xQ],[fB fS fQ],'o');grid on;
%% Práctica 2: Symbolic Math Toolbox opcional; evaluación exacta alternativa
if license('test','Symbolic_Toolbox')
    syms xs ys real
    fs=xs^3+ys^3+3*xs^2-3*ys^2-8; gs=gradient(fs,[xs,ys]); Hs=hessian(fs,[xs,ys]);
    S=solve(gs==0,[xs,ys],'Real',true); pts=double([S.x(:) S.y(:)]);disp(gs);disp(Hs);
else
    pts=[0 0;0 2;-2 0;-2 2];
end
f2=@(x,y)x.^3+y.^3+3*x.^2-3*y.^2-8;
[X,Y]=meshgrid(linspace(-3,2,200),linspace(-2,3,200)); Z=f2(X,Y);
figure;surf(X,Y,Z,'EdgeColor','none');hold on;plot3(pts(:,1),pts(:,2),f2(pts(:,1),pts(:,2)),'ro');
figure;contour(X,Y,Z,30);hold on;plot(pts(:,1),pts(:,2),'ro');
for k=1:size(pts,1)
    p=pts(k,:);ev=[6*p(1)+6;6*p(2)-6];
    if all(ev>0),label='min local';elseif all(ev<0),label='max local';else,label='silla';end
    fprintf('(%g,%g) %s, det %.3g\n',p(1),p(2),label,prod(ev));text(p(1),p(2),label);
end
%% Práctica 3: reinicios
for x0=[20 10 12 6 8 13 10;50 10 12 6 11 9 14]
    [x,fval,flag,out]=fminunc(@param,x0,optQ);[~,g,H]=param(x);
    report('param',x,fval,flag,out);disp([norm(g);eig(H)]);
end
%% Rosenbrock: mismo inicio, tolerancias comparables (no idénticos criterios)
x0=[-1;2.5];
optG=optimoptions(optQ,'SpecifyObjectiveGradient',true);
optT=optimoptions('fminunc','Algorithm','trust-region','SpecifyObjectiveGradient',true,...
    'Display','off','OptimalityTolerance',1e-8,'StepTolerance',1e-8,'MaxIterations',1000,'MaxFunctionEvaluations',5000);
[x,fval,flag,out]=fminunc(@rosen,x0,optQ);report('BFGS FD',x,fval,flag,out);
[x,fval,flag,out]=fminunc(@rosen,x0,optG);report('BFGS grad',x,fval,flag,out);
[x,fval,flag,out]=fminunc(@rosen,x0,optT);report('Trust region',x,fval,flag,out);
[x,fval,flag,out]=fminsearch(@rosen,x0,opt0);report('Nelder Mead',x,fval,flag,out);
function report(name,x,f,flag,o)
    fprintf('\n%s: f %.12g, flag %d, x = ',name,f,flag);disp(x(:)');
    for key={'iterations','funcCount','algorithm','message'}
        if isfield(o,key{1}),fprintf('%s: ',key{1});disp(o.(key{1}));end
    end
end
function [f,g,H]=param(z)
    x=z(1);y=z(2);f=(x-10)^2+(y-10)^2+10*cos(x)*sin(y);
    g=[2*(x-10)-10*sin(x)*sin(y);2*(y-10)+10*cos(x)*cos(y)];
    a=2-10*cos(x)*sin(y);b=-10*sin(x)*cos(y);H=[a b;b a];
end
function [f,g]=rosen(z)
    x=z(1);y=z(2);r=y-x^2;f=100*r^2+(1-x)^2;g=[-400*x*r+2*(x-1);200*r];
end

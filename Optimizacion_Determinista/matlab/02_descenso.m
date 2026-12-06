%% Comparación: cuadrática SPD, mismo inicio y tolerancia
clear; close all; clc;
Q=diag([1,12]); f=@(x) .5*x'*Q*x; grad=@(x)Q*x;
x0=[2;1]; names={'Constante','Exacta','Armijo','BB2'};
figure; hold on; set(gca,'YScale','log');
for mode=1:4
    x=x0; xp=[]; gp=[]; hist=f(x); iter=0;
    for k=1:1000
        g=grad(x); if norm(g)<1e-8, break; end
        switch mode
            case 1, t=.1;
            case 2, t=(g'*g)/(g'*Q*g);
            case 3, t=armijo(f,x,g,-g);
            case 4
                t=.1;
                if ~isempty(xp)
                    s=x-xp; y=g-gp;
                    if y'*s>0 && y'*y>0
                        t=max(1e-8,min(10,(s'*y)/(y'*y)));
                    else
                        t=armijo(f,x,g,-g);
                    end
                end
        end
        xp=x; gp=g; x=x-t*g; hist(end+1)=f(x); iter=iter+1; %#ok<SAGROW>
    end
    semilogy(0:iter,max(hist,realmin),'DisplayName',names{mode});
    fprintf('%s: %d pasos, f %.4e, ||g|| %.4e\n',names{mode},iter,f(x),norm(grad(x)));
end
legend; xlabel('k'); ylabel('f(x_k)'); grid on;
%% Trust region escalar: x^4, modelo cuadrático exacto
x=1; delta=.15; hist=[];
for k=1:50
    g=4*x^3; H=12*x^2; if abs(g)<1e-8,break;end
    d=max(-delta,min(delta,-g/H)); pred=-(g*d+.5*H*d*d);
    if pred<=0,error('Prediccion no positiva');end
    rho=(x^4-(x+d)^4)/pred;
    hist(end+1,:)=[k x delta d rho]; %#ok<SAGROW>
    if rho<.25, delta=.25*delta;
    elseif rho>.75 && abs(d)>=.99*delta,delta=min(2*delta,2);end
    if rho>.1,x=x+d;end
end
disp(array2table(hist,'VariableNames',{'k','x','delta','d','rho'}));
function t=armijo(f,x,g,d)
    t=1; f0=f(x); slope=g'*d;
    assert(slope<0);
    for j=1:30
        v=f(x+t*d);
        if isfinite(v) && v<=f0+.25*t*slope,return;end
        t=.5*t;
    end
    error('Armijo no encontro paso');
end

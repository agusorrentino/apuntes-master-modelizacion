function [x,fval,exitflag,output] = my_newton(x0)
% Delivery 1, optional challenge 2. Counts objective evaluations explicitly.
    x=x0(:); [fval,g,H]=rosen(x); count=1; iter=0; fallback=0;
    hist=x; gnorm=norm(g); steps=[]; exitflag=0; message='maximum iterations';
    for k=0:1000
        if ~all(isfinite([fval;g;H(:)])),exitflag=-2;message='nonfinite value';break;end
        if norm(g)<1e-6,exitflag=1;message='gradient tolerance';break;end
        if k==1000,break;end
        d=NaN(size(g));
        if rcond(H)>1e-12,d=-H\g;end
        if any(~isfinite(d)) || g'*d>=0,d=-g;fallback=fallback+1;end
        t=1; accepted=false;
        for j=1:30
            trial=x+t*d; [ft,gt,Ht]=rosen(trial);count=count+1;
            if all(isfinite([ft;gt;Ht(:)])) && ft<=fval+.25*t*(g'*d)
                accepted=true;break;
            end
            t=.5*t;
        end
        if ~accepted,exitflag=-1;message='line search failed';break;end
        x=trial;fval=ft;g=gt;H=Ht;iter=iter+1;
        hist(:,end+1)=x;gnorm(end+1)=norm(g);steps(end+1)=t; %#ok<AGROW>
    end
    output=struct('iterations',iter,'funcCount',count,'message',message,...
        'gradientNorm',norm(g),'fallbacks',fallback,'history',hist,...
        'gradientHistory',gnorm,'steps',steps);
end
function [f,g,H]=rosen(z)
    x=z(1);y=z(2);r=y-x*x;f=100*r*r+(1-x)^2;
    g=[-400*x*r+2*(x-1);200*r];
    H=[1200*x*x-400*y+2,-400*x;-400*x,200];
end

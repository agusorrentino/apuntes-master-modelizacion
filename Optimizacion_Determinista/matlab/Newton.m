function [sol,h,Fsol,NTiter,v,status] = Newton(x0,MAXit,tol1,tol2)
% Interface of Delivery 1 + optional status. NTiter counts accepted updates.
    sol=x0; h=NaN; v=x0; NTiter=0; status='maximum iterations';
    for k=0:MAXit
        [Fsol,Fp]=CALCfun(sol);
        if ~all(isfinite([sol,Fsol,Fp])),status='nonfinite value';break;end
        if abs(Fsol)<tol2,status='residual tolerance';break;end
        if k==MAXit,break;end
        if abs(Fp)<1e-14,status='small derivative';break;end
        candidate=sol-Fsol/Fp;
        if ~isfinite(candidate),status='nonfinite candidate';break;end
        h=abs(candidate-sol);sol=candidate;v(end+1)=sol;NTiter=NTiter+1; %#ok<AGROW>
        [Fsol,~]=CALCfun(sol);
        if ~isfinite(Fsol),status='nonfinite residual';break;end
        if abs(Fsol)<tol2,status='residual tolerance';break;end
        if h<tol1,status='small step before residual tolerance';break;end
    end
end

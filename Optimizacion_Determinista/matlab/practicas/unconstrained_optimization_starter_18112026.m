%% UNCONSTRAINED OPTIMIZATION - STUDENT MATLAB REPORT
% Optimization | Modelling for Science and Engineering | MATLAB
%
% This starter script can  be explored section by section (once completed).
% It can be exported as a MATLAB-generated report with code, numerical
% output, and figures.
%
% Required: Optimization Toolbox and Symbolic Math Toolbox.
%
% RECOMMENDED WORKFLOW
% 1. Open this .m file in MATLAB.
% 2. Modify the sections and run them (use Run Section).
% 3. To generate an HTML report with code, output and figures, run
%    publish('unconstrained_optimization_starter.m', ...
%        struct('format','html','showCode',true,'evalCode',true));
%    The report is saved in the html subfolder and can be printed to PDF.
%    Alternatively, open in Live Editor, save as .mlx, run, and Export > PDF.
% 4. Iteration counts and convergence messages come from YOUR MATLAB.
%
% ORGANIZATION
% Problem -> Method -> Code -> Results -> Interpretation.
%


%% EXERCISE 1 - One-dimensional optimization: Problem and method
% PROBLEM
% Minimize f(x) = 10 - 5*exp(-(x-0.5)^2) + x^2.
% Compare bounded search, unconstrained zero-order search and quasi-Newton.
%
% METHOD
% fminbnd searches within [-2,2].
% fminsearch uses derivative-free Nelder-Mead.
% fminunc with 'quasi-newton' uses approximate curvature information.
% Both unconstrained methods start from x0 = -2.
%
% 
% Before running the solvers, predict where the minimum lies.

clear; clc; close all;
f = @(x) 10 - 5*exp(-(x-0.5).^2) + x.^2;

%Uncomment and complete:
%x0 = ;
%interval ;
%xgrid =  %to visualize
figure('Name','Exercise 1 - Objective');
%plot(,'LineWidth',1.6); grid on;
xlabel('x'); ylabel('f(x)'); title('Exercise 1:One-dimensional objective');

%% EXERCISE 1 - Run the three solvers
% Inspect each output structure, especially iterations and funcCount.
% NOTE: fminbnd and fminsearch do not require Optimization Toolbox.
% fminunc does.
%complete if you want to add tolerances
optsB = optimset('Display','off'); 
optsQ = optimoptions('fminunc','Algorithm','quasi-newton','Display','off'); 
%Please refer to the statements of Exercises 1(b), 1(c), and 1(d), and complete them in the corresponding order.
[xQ,fQ,flagQ,outQ] = fminunc(f,x0,optsQ);
[xB,fB,flagB,outB] = fminbnd(f,interval(1),interval(2),optsB);
[xS,fS,flagS,outS] = fminsearch(f,x0,optsB);
%Uncomment and complete:
%To save the different solutions:
methods = {'fminbnd';'fminsearch';'fminunc (quasi-newton)'};
%complete
%solution = [;;];
%objective = [;;];
%iterations = [.iterations;.iterations;.iterations];
%functionEvaluations = [.funcCount;.funcCount;.funcCount];
%exitflag = [flag;flag;flag];
%results = table(methods,solution,objective,iterations,functionEvaluations,exitflag);
%Complete :Please display results

%Complete
figure('Name','Exercise 1 - Comparison');
plot(xgrid,f(xgrid),'LineWidth',1.4); hold on;
%plot( ,'ro','MarkerSize',9,'LineWidth',1.6);
%plot( ,'bs','MarkerSize',9,'LineWidth',1.6);
%plot( ,'g^','MarkerSize',9,'LineWidth',1.6);
grid on; xlabel('x'); ylabel('f(x)');
legend('f(x)','Solver solutions','Location','best');

% Compare iteration counts and function evaluations.
% Explain why equal final solutions do not imply equal efficiency.


%% EXERCISE 2 - Critical points
% PROBLEM
% f(x,y) = x^3 + y^3 + 3*x^2 - 3*y^2 - 8.
% Find all critical points and classify them using the Hessian.
%
% METHOD
% Compute the symbolic gradient, solve grad(f)=0, and Hessian

% Uncomment the following lines.
% syms x y real
% F = x^3 + y^3 + 3*x^2 - 3*y^2 - 8;
% gradF = gradient(F,[x,y]);
% H = hessian(F,[x,y]);
% S = solve(gradF == 0,[x,y]);
%S = solve(gradF == 0,[x,y],'Real',true);
%Uncomment and complete
%disp('EXERCISE 2: symbolic gradient'); disp();
%disp('EXERCISE 2: symbolic Hessian'); disp();
%Now complete: Second derivative and Hessian determinant
% fxx=
%detH
% Extract critical points
criticalPoints = double([S.x, S.y]);
%% Evaluate at each critical point
for k = 1:size(criticalPoints,1)

    xk = criticalPoints(k,1);
    yk = criticalPoints(k,2);

    fxx_k = double(subs(fxx,[x,y],[xk,yk]));
    detH_k = double(subs(detH,[x,y],[xk,yk]));

    % Classification using the second derivative test
    if detH_k < 0
        classification = ''; %complete
    elseif detH_k > 0 && %complete
        classification = 'Local minimum';
    elseif detH_k > 0 && %complete
        classification = 'Local maximum';
    else
        classification = 'Inconclusive';
    end

    fprintf('Point (%.0f, %.0f): fxx = %.0f, det(H) = %.0f --> %s\n', ...
        xk, yk, fxx_k, detH_k, classification);
end

% Plot surf and contour over a region containing all critical points.
% Mark each critical point and justify its classification.

%% EXERCISE 3 - Two-variable numerical minimization
% PROBLEM
% f(x,y) = (x-a)^2 + (y-b)^2 + P*cos(x)*sin(y).
% Use a=b=P=10 and start from [20,50].
%
% METHOD
% fminunc minimizes an unconstrained objective. Use its output structure
% and plot the solution on a surface with hold on.
%
% Complete the following lines.
% a = 10; b = 10; P = 10;
% fun = @(XY) 
% start = ;
% options = optimset('Display','iter');
% [XYmin,fmin,exitflag,output] = (fun,start,options);
%
% Make a surface plot and overlay the computed minimum.

% Record output.iterations, output.funcCount and exitflag.



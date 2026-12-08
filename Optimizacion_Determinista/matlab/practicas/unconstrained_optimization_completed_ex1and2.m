%% UNCONSTRAINED OPTIMIZATION - COMPLETED MATLAB REPORT
% Optimization | Modelling for Science and Engineering | MATLAB
%
% This is a worked MATLAB script corresponding to PracticalUnconstrainedProblems.pdf.
% Run sections in order, or run the whole file to generate numerical outputs
% and figures. Requires Optimization Toolbox and Symbolic Math Toolbox.
%
% To publish an HTML report from the MATLAB Command Window:
% publish('unconstrained_optimization_completed.m', ...
%     struct('format','html','showCode',true,'evalCode',true));
% Alternatively, open as a Live Script (.mlx), Run All and Export > PDF.
% Actual iteration counts, messages and numerical values are computed by MATLAB.
%
% REPORT ORGANIZATION: Problem -> Method -> Code -> Results -> Interpretation.

%% EXERCISE 1 - Problem and objective visualization
% PROBLEM: f(x) = 10 - 5 exp(-(x-0.5)^2) + x^2.
% METHOD: Compare a bounded search, Nelder-Mead and quasi-Newton.
% All methods should be interpreted using the returned output structures.
clear; clc; close all;
f = @(x) 10 - 5*exp(-(x-0.5).^2) + x.^2;
x0 = -2;
interval = [-2,2];
xgrid = linspace(interval(1)-1,interval(2)+1,600);
figure('Name','Exercise 1 - Objective');
plot(xgrid,f(xgrid),'LineWidth',1.6); grid on;
xlabel('x'); ylabel('f(x)'); title('Exercise 1: one-dimensional objective');
% Inspect the shape and predict the minimizer.

%% EXERCISE 1 - Three methods, output diagnostics and graphical verification
% fminbnd is constrained to [-2,2]; fminsearch and fminunc are not.
% The quasi-Newton run does not supply an analytic derivative: MATLAB
% approximates gradient information numerically.
optsB = optimset('Display','off','TolX',1e-8,'TolFun',1e-10);
%1(b) 
[xB,fB,flagB,outB] = fminbnd(f,interval(1),interval(2),optsB);
%1(c)
[xS,fS,flagS,outS] = fminsearch(f,x0,optsB);
%1(d)
optsQ = optimoptions('fminunc','Algorithm','quasi-newton', ...
    'Display','off','StepTolerance',1e-8,'OptimalityTolerance',1e-8);
[xQ,fQ,flagQ,outQ] = fminunc(f,x0,optsQ);
%To save the different solutions:
methods = {'fminbnd';'fminsearch';'fminunc quasi-Newton'};
%completed:
solution = [xB;xS;xQ]; objective = [fB;fS;fQ];
iterations = [outB.iterations;outS.iterations;outQ.iterations];
functionEvaluations = [outB.funcCount;outS.funcCount;outQ.funcCount];
exitflag = [flagB;flagS;flagQ];
%Results table and display
T1 = table(methods,solution,objective,iterations,functionEvaluations,exitflag);
disp('EXERCISE 1: solver comparison'); disp(T1);

% Examine the exit flags, algorithms, and stopping messages
% returned by the three solvers:
outputs1 = {outB,outS,outQ};
for k = 1:numel(outputs1)
    o = outputs1{k};
    fprintf('\n%s: exitflag %d\n',methods{k},exitflag(k));
    if isfield(o,'algorithm'), fprintf('Algorithm: %s\n',string(o.algorithm)); end
    if isfield(o,'message'), fprintf('Stopping message: %s\n',string(o.message)); end
end
figure('Name','Exercise 1 - Comparison');
plot(xgrid,f(xgrid),'k-','LineWidth',1.4); hold on;
plot(xB,fB,'ro','MarkerSize',9,'LineWidth',1.6);
plot(xS,fS,'bs','MarkerSize',9,'LineWidth',1.6);
plot(xQ,fQ,'g^','MarkerSize',9,'LineWidth',1.6);
grid on; xlabel('x'); ylabel('f(x)');
legend('Objective','fminbnd','fminsearch','fminunc','Location','best');
title('Exercise 1: solver solutions');
% RESULTS/INTERPRETATION: Compare iterations, evaluations and exit flags.
% Equal final values do not imply equal computational costs .
% One initial point does not in general guarantee a global solution.

%% EXERCISE 2 - Symbolic gradient, Hessian and critical points
% PROBLEM: F(x,y) = x^3+y^3+3x^2-3y^2-8.
% METHOD: Solve grad(F)=0 and classify with Hessian eigenvalues.
%% EXERCISE 2 - Symbolic gradient, Hessian and critical points
% PROBLEM: F(x,y) = x^3 + y^3 + 3*x^2 - 3*y^2 - 8.
% METHOD: Solve grad(F) = 0 and classify using the Hessian determinant.

% Uncomment the following lines.
syms x y real
F = x^3 + y^3 + 3*x^2 - 3*y^2 - 8;
gradF = gradient(F,[x,y]);
H = hessian(F,[x,y]);
S = solve(gradF == 0,[x,y],'Real',true);

% Display the symbolic gradient and Hessian
disp('EXERCISE 2: symbolic gradient'); disp(gradF);
disp('EXERCISE 2: symbolic Hessian'); disp(H);

% Second derivative and Hessian determinant
fxx = H(1,1);
detH = det(H);

% Extract critical points
criticalPoints = double([S.x(:), S.y(:)]);

%% Evaluate at each critical point
for k = 1:size(criticalPoints,1)

    xk = criticalPoints(k,1);
    yk = criticalPoints(k,2);

    fxx_k = double(subs(fxx,[x,y],[xk,yk]));
    detH_k = double(subs(detH,[x,y],[xk,yk]));

    % Classification using the second derivative test
    if detH_k < 0
        classification = 'Saddle point';
    elseif detH_k > 0 && fxx_k > 0
        classification = 'Local minimum';
    elseif detH_k > 0 && fxx_k < 0
        classification = 'Local maximum';
    else
        classification = 'Inconclusive';
    end

    fprintf('Point (%.0f, %.0f): fxx = %.0f, det(H) = %.0f --> %s\n', ...
        xk, yk, fxx_k, detH_k, classification);
end
%% Plot surf and contour over a region containing all critical points.
% Mark each critical point and justify its classification.
%% Surface plot
 %Define the plotting region
[xGrid,yGrid] = meshgrid(linspace(-3,2,150), ...
                         linspace(-2,3,150));

% Evaluate the objective function on the grid
zGrid = double(subs(F,{x,y},{xGrid,yGrid}));
% Evaluate F at each critical point
fAtPoint = double(subs(F,{x,y}, ...
    {criticalPoints(:,1),criticalPoints(:,2)}));
% Store the classification of each critical point
pointLabels = cell(size(criticalPoints,1),1);

figure('Name','Exercise 2 - Surface');

surf(xGrid,yGrid,zGrid,'EdgeColor','none');
hold on;

plot3(criticalPoints(:,1),criticalPoints(:,2),fAtPoint, ...
    'ro','MarkerFaceColor','r','MarkerSize',7);

for k = 1:size(criticalPoints,1)
    text(criticalPoints(k,1), ...
         criticalPoints(k,2), ...
         fAtPoint(k)+1, ...
         sprintf('P%d: %s',k,pointLabels{k}), ...
         'FontSize',9);
end

xlabel('x');
ylabel('y');
zlabel('F(x,y)');
title('Exercise 2 - Surface and critical points');

colorbar;
grid on;
view(40,25);
hold off;

%% Contour plot
figure('Name','Exercise 2 - Contours');

contour(xGrid,yGrid,zGrid,25);
hold on;

plot(criticalPoints(:,1),criticalPoints(:,2), ...
    'ro','MarkerFaceColor','r','MarkerSize',7);

for k = 1:size(criticalPoints,1)
    text(criticalPoints(k,1)+0.1, ...
         criticalPoints(k,2)+0.1, ...
         sprintf('P%d: %s',k,pointLabels{k}), ...
         'FontSize',9);
end

xlabel('x');
ylabel('y');
title('Exercise 2 - Contours and critical points');

axis equal;
grid on;
colorbar;
hold off;

% JUSTIFICATION:
% det(H) < 0: Saddle point.
% det(H) > 0 and fxx > 0: Local minimum.
% det(H) > 0 and fxx < 0: Local maximum.
% det(H) = 0: The second derivative test is inconclusive.
%
% The plots illustrate the critical points, but the
% mathematical classification is based on the Hessian.
%% Mínimos cuadrados, regularización y programación lineal
clear; close all; clc;
A=[1 0;1 1;1 2]; b=[1;2;2];
x=A\b; r=A*x-b;
assert(norm(A'*r)<1e-10); disp([x; r'*r]);
w=[1;1;.1]; xw=(sqrt(w).*A)\(sqrt(w).*b); disp(xw);
lam=1; xr=[A;sqrt(lam)*eye(2)]\[b;zeros(2,1)]; disp(xr);
%% LP de las diapositivas
G=[1 1;1 0;0 1]; g=[4;3;3];
[x,fval,flag,out]=linprog([-3;-2],G,g,[],[],zeros(2,1),[]);
fprintf('LP clase: Z = %.12g, flag = %d\n',-fval,flag); disp(x); disp(out);
%% LP ejercicio 1
[x,fval,flag,out]=linprog([-5;-4],[1 1;10 6],[5;45],[],[],zeros(2,1),[]);
fprintf('LP ejercicio: Z = %.12g, flag = %d\n',-fval,flag); disp(x); disp(out);
%% Transporte: vectorización por columnas
C=[3 5 4 7 8;8 7 9 1 2;3 1 2 6 5]; a=[600;50;100]; b=[30;50;40;30;40];
G=kron(ones(1,5),eye(3)); E=kron(eye(5),ones(1,3));
[z,cost,flag,out]=linprog(C(:),G,a,E,b,zeros(15,1),[]);
X=reshape(z,3,5); disp(X); fprintf('Coste = %.12g, flag = %d\n',cost,flag);
assert(all(sum(X,2)<=a+1e-7) && norm(sum(X,1)'-b)<1e-7);
%% No lineal con restricciones
[z,cost,flag]=fmincon(@(z)sum(z.^2),[2;2],[-1 -1],-2,[],[],zeros(2,1),[],[]);
disp([z;cost;flag]);
[z,cost,flag]=fmincon(@(z)-sum(z),[0;0],[],[],[],[],[],[],@disk);
disp([z;cost;flag]);
function [c,ceq]=disk(z)
    c=sum(z.^2)-1; ceq=[];
end

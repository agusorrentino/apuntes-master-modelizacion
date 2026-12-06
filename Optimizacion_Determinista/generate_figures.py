"""Figuras reproducibles para los apuntes. Python 3 + NumPy + Matplotlib.
Ejecutar: python generate_figures.py [--preview]
Todos los ejemplos nuevos son ilustrativos, no resultados MATLAB.
"""
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle, Ellipse, Rectangle
from matplotlib.ticker import MaxNLocator

OUT=Path(__file__).resolve().parent/'figures'; OUT.mkdir(exist_ok=True)
PREVIEW='--preview' in sys.argv
if PREVIEW: (OUT/'preview').mkdir(exist_ok=True)
plt.rcParams.update({'font.size':10,'axes.titlesize':12,'axes.labelsize':10,'axes.spines.top':False,'axes.spines.right':False,'legend.fontsize':9,'svg.fonttype':'none','figure.facecolor':'white','axes.facecolor':'white','axes.grid':True,'grid.alpha':.16,'axes.axisbelow':True,'lines.linewidth':2,'savefig.bbox':'tight','savefig.pad_inches':.12})
B='#17648a'; R='#b84c36'; G='#28856c'; P='#76549a'; K='#253341'; GR='#8b98a4'; Y='#e0a33b'
def fig(n=1, size=None):
    f, a=plt.subplots(1,n,figsize=size or ((6.4,3.8) if n==1 else (9,3.6)),layout='constrained'); return f, np.atleast_1d(a)
def save(f,name):
    f.savefig(OUT/(name+'.svg'))
    if PREVIEW: f.savefig(OUT/'preview'/(name+'.png'),dpi=85)
    plt.close(f)
def point(a,x,y,label=None,c=R,offset=(5,7)):
    a.scatter([x],[y],c=c,s=38,zorder=6)
    if label:a.annotate(label,(x,y),xytext=offset,textcoords='offset points',color=c,fontsize=9,zorder=7)
def arrow(a,p,q,c=R,**kw):
    a.annotate('',xy=q,xytext=p,arrowprops=dict(arrowstyle='->',color=c,lw=1.8,**kw),zorder=5)
def xy(a,x='x',y='y'):
    a.set(xlabel=x,ylabel=y)
def equal(a): a.set_aspect('equal',adjustable='box')
def poly(a,v,fc=G,alpha=.16): a.add_patch(Polygon(v,closed=True,facecolor=fc,edgecolor=fc,alpha=alpha,lw=1.8))
def leg(a,**kw): a.legend(frameon=False,**kw)
def contour(a,H,xlim=(-3,3),ylim=(-3,3),levels=None):
    x=np.linspace(*xlim,240); y=np.linspace(*ylim,240); X,Yg=np.meshgrid(x,y); Z=.5*(H[0,0]*X**2+2*H[0,1]*X*Yg+H[1,1]*Yg**2)
    a.contour(X,Yg,Z,levels=levels or [0.25,1,2,4,8,16,32,64],colors=B,linewidths=.85,alpha=.75); a.set(xlim=xlim,ylim=ylim); equal(a); xy(a)
V=np.array([[0,0],[3,0],[3,1],[1,3],[0,3]])
def lp(a):
    poly(a,V); a.plot(*np.vstack([V,V[0]]).T,c=G,lw=2); a.scatter(*V.T,c=G,s=25,zorder=4); a.set(xlim=(-.35,4.35),ylim=(-.35,4.35)); xy(a); equal(a)

def main():
    # 01: domain vs feasibility
    f,(a,)=fig(); a.add_patch(Ellipse((0,0),6,4,fc=B,alpha=.12,ec=B,lw=2)); a.add_patch(Ellipse((.65,-.2),2.7,1.9,fc=G,alpha=.35,ec=G,lw=2)); a.text(-2,1.0,'Dominio D',color=B); a.text(.65,-.2,'Factible M',ha='center',color=K); point(a,-1,.3,'En D, no en M',B,(-65,8)); point(a,2.9,1.6,'Fuera de D',R,(-55,8)); a.set(xlim=(-3.8,4),ylim=(-2.5,2.5)); equal(a); a.set_title('El conjunto factible está contenido en el dominio'); xy(a,'$x_1$','$x_2$'); save(f,'01_dominio')
    # 02-03: sublevel and epigraph, same function
    x=np.linspace(-2,2,1000); z=(x*x-1)**2; alpha=.6
    f,(a,)=fig(); a.plot(x,z,c=B,label='$f(x)=(x^2-1)^2$'); a.axhline(alpha,c=R,ls='--',label=r'$\alpha=0.6$'); a.fill_between(x,0,alpha,where=z<=alpha,color=G,alpha=.22); a.plot(x,np.where(z<=alpha,0,np.nan),c=G,lw=5,label=r'$S_\alpha$'); a.set(ylim=(-.18,2.6),title='Un subnivel puede ser disconexo'); xy(a,'x','f(x)'); leg(a); save(f,'02_subnivel')
    f,(a,)=fig(); a.plot(x,z,c=B); a.fill_between(x,z,3,where=z<=3,color=B,alpha=.18); a.text(0,2.3,r'$\mathrm{epi}\,f$',ha='center',color=B); point(a,1,1.5,'Factible en epígrafo',G); point(a,0,.4,'Por debajo',R); a.set(ylim=(-.1,3),title='Epígrafo: región por encima de la gráfica'); xy(a,'x','t'); save(f,'03_epigrafo')
    # 04: local global
    f,(a,)=fig(); x=np.linspace(-1.65,1.65,800); fun=lambda x:(x*x-1)**2+.35*x; a.plot(x,fun(x),c=B); roots=np.sort(np.roots([4,0,-4,.35])); point(a,roots[0],fun(roots[0]),'Mínimo global',G); point(a,roots[2],fun(roots[2]),'Mínimo local',R); point(a,roots[1],fun(roots[1]),'Máximo local',P); a.set(title='En una función no convexa pueden coexistir varios mínimos'); xy(a,'x','f(x)'); save(f,'04_minimos')
    f,aa=fig(3,(10,3.15)); xx=np.linspace(-3,3,300)
    for a,z,title in zip(aa,[xx**2,np.exp(xx),xx],['Mínimo alcanzado','Ínfimo no alcanzado','No acotado inferiormente']): a.plot(xx,z,c=B); a.set_title(title); xy(a,'x','f(x)')
    point(aa[0],0,0,'mínimo',G); aa[1].axhline(0,c=G,ls='--'); aa[1].set_ylim(-.3,6); arrow(aa[2],(-1,-1),(-2.8,-2.8),R); save(f,'05_existencia')
    # 06 active
    f,(a,)=fig(); lp(a); xx=np.linspace(0,4.2,100); a.plot(xx,4-xx,c=R,ls='--'); a.axvline(3,c=R,ls='--'); a.axhline(3,c=GR,ls='--'); a.axvline(4,c=GR,ls=':'); point(a,3,1,'$x^*=(3,1)$',R,(-90,-17)); a.text(.25,1.1,'M',color=G,fontsize=16); a.set_title(r'Activas en rojo; inactiva en gris; $x\leq4$ redundante'); save(f,'06_restricciones')
    f,(a,)=fig(); lp(a); xx=np.linspace(0,4,100); a.plot(xx,4-xx,c=R,ls='--',label='$x+y=4$'); point(a,1,1,'(1,1)',B); arrow(a,(1,1),(1,3),P); a.text(1.12,1.9,'$s=4-x-y=2$',color=P); leg(a); a.set_title('La holgura mide el margen de la desigualdad'); save(f,'07_holgura')
    f,(a,)=fig(); xx=np.linspace(-2.5,3.5,300); z=(xx-1)**2+.5; a.plot(xx,z,c=B); a.fill_between(xx,z,5,where=z<=5,alpha=.15,color=B); a.axhline(.5,c=G,ls='--'); point(a,1,.5,'$(x^*,t^*)=(1,0.5)$',G); arrow(a,(1,4),(1,.65),R); a.text(1.1,3.3,'Minimizar t',color=R); a.set(ylim=(0,5),title='Reformulación: bajar t hasta tocar el epígrafo'); xy(a,'x','t'); save(f,'08_reformulacion')
    # 09 convex sets
    f,aa=fig(2); th=np.linspace(0,2*np.pi,400); vv=np.c_[np.cos(th),np.sin(th)]; poly(aa[0],vv); p=np.array([-.65,.4]); q=np.array([.65,-.35]); aa[0].plot(*np.array([p,q]).T,c=R); point(aa[0],*p,'x'); point(aa[0],*q,'y'); aa[0].set_title('Convexo: el segmento permanece dentro'); v=[(-1,-1),(1,-1),(1,-.3),(-.3,-.3),(-.3,1),(-1,1)]; poly(aa[1],v); p=(-.7,.7); q=(.7,-.7); aa[1].plot(*np.array([p,q]).T,c=R); point(aa[1],*p,'x'); point(aa[1],*q,'y'); aa[1].set_title('No convexo: parte del segmento sale');
    for a in aa:a.set(xlim=(-1.2,1.2),ylim=(-1.2,1.2)); equal(a); xy(a)
    save(f,'09_conjuntos_convexos')
    f,aa=fig(2); xx=np.linspace(-1.5,1.5,300)
    for a,fun,title in [(aa[0],lambda x:x*x,'Convexa: gráfica bajo la cuerda'),(aa[1],lambda x:-x*x,'No convexa: gráfica sobre la cuerda')]:
        a.plot(xx,fun(xx),c=B); p,q=-1,1; a.plot([p,q],[fun(p),fun(q)],c=R,ls='--',label='Cuerda'); point(a,p,fun(p),'x',R); point(a,q,fun(q),'y',R); point(a,0,fun(0),'Punto medio',G); a.set_title(title); xy(a,'x','f(x)'); leg(a)
    save(f,'10_funciones_convexas')
    f,(a,)=fig(); xx=np.linspace(-2,2,300); a.plot(xx,xx**2,c=B,label='$f(x)=x^2$'); a.plot(xx,2*xx-1,c=R,ls='--',label='Tangente en x=1'); point(a,1,1,'x=1',R); a.set(ylim=(-4,5),title='La tangente de una función convexa es una cota inferior'); xy(a,'x','f(x)'); leg(a); save(f,'11_tangente')
    f,aa=fig(3,(10,3.5)); th=np.linspace(0,2*np.pi,400)
    for a,p,title in zip(aa,[1,2,np.inf],['Norma 1','Norma 2','Norma infinito']):
        r=(np.abs(np.cos(th))**p+np.abs(np.sin(th))**p)**(-1/p) if np.isfinite(p) else 1/np.maximum(np.abs(np.cos(th)),np.abs(np.sin(th))); v=np.c_[r*np.cos(th),r*np.sin(th)]; poly(a,v); a.plot(*v.T,c=G); a.set(xlim=(-1.25,1.25),ylim=(-1.25,1.25),title=title); xy(a); equal(a)
    save(f,'12_bolas_norma')
    f,(a,)=fig(); xx=np.linspace(-1.6,1.6,400); yy=np.sqrt(np.maximum(0,1-xx*xx)); a.add_patch(Circle((0,0),1,fc=B,alpha=.14,ec=B)); a.axvspan(0,1.5,color=Y,alpha=.13); a.fill_between(xx,-yy,yy,where=(xx>=0)&(xx<=1),color=G,alpha=.4); a.axvline(0,c=Y); a.text(.4,0,'Intersección',color=K,ha='center'); a.set(xlim=(-1.4,1.4),ylim=(-1.25,1.25),title='Intersección de disco y semiespacio: conjunto convexo'); equal(a); xy(a); save(f,'13_interseccion')
    f,(a,)=fig(); xx=np.linspace(-.2,2.2,300); fun=lambda x:(x-2)**2; a.plot(xx,fun(xx),c=B); a.plot([0,2],[4,0],c=R,ls='--'); point(a,0,4,'$x^*$ hipotético',R); point(a,2,0,r'$\bar{x}$',G); point(a,.23,fun(.23),'$x_t$',P); a.axvspan(-.15,.35,color=Y,alpha=.15); a.set_title('Prueba: si existe un punto mejor, también lo hay cerca'); xy(a,'x','f(x)'); save(f,'14_prueba_convexa')
    # 15 surfaces (3 panels)
    f=plt.figure(figsize=(10.5,3.8),layout='constrained'); xx=np.linspace(-1,1,65); X,Yg=np.meshgrid(xx,xx)
    for i,(z,title) in enumerate([(X*X+Yg*Yg,'Mínimo: H ≻ 0'),(-X*X-Yg*Yg,'Máximo: H ≺ 0'),(X*X-Yg*Yg,'Silla: H indefinida')],1):
        a=f.add_subplot(1,3,i,projection='3d'); a.plot_surface(X,Yg,z,cmap='viridis',alpha=.83,linewidth=0); a.scatter(0,0,0,c=R,s=35); a.set(title=title,xlabel='x',ylabel='y',zlabel='f'); a.view_init(27,-55)
    save(f,'15_hessiana')
    f,(a,)=fig(); xx=np.linspace(-3,1,300); yy=np.linspace(-1,3,300); X,Yg=np.meshgrid(xx,yy); Z=X**3+Yg**3+3*X**2-3*Yg**2-8; a.contour(X,Yg,Z,levels=np.arange(-23,9,2),colors=B,linewidths=.9); point(a,0,0,'Silla',P); point(a,0,2,'Mínimo local',G); point(a,-2,0,'Máximo local',R); point(a,-2,2,'Silla',P); equal(a); xy(a); a.set_title('Ejercicio de clase: cuatro puntos estacionarios'); save(f,'16_puntos_criticos')
    # 17 least squares projection
    f,(a,)=fig(); v=np.array([1.,.55]); b=np.array([1.7,2.8]); p=v*(v@b)/(v@v); a.plot(*np.array([-v,3.7*v]).T,c=B,label='Espacio columna (ejemplo 1D)'); arrow(a,(0,0),b,R); arrow(a,(0,0),p,G); a.plot(*np.array([p,b]).T,c=P,ls='--',label='Residuo ortogonal'); point(a,*b,'b',R); point(a,*p,'$Ax^*$',G,(-37,-16)); u=v/np.linalg.norm(v); w=(b-p)/np.linalg.norm(b-p); sq=np.array([p-.15*u,p-.15*u+.15*w,p+.15*w]); a.plot(*sq.T,c=K,lw=1); a.set(xlim=(-.4,3.6),ylim=(-.35,3.3),title='Mínimos cuadrados como proyección ortogonal'); equal(a); xy(a,'$b_1$','$b_2$'); leg(a); save(f,'17_proyeccion')
    rng=np.random.default_rng(42); xx=np.arange(1,9); yy=1.2+.65*xx+rng.normal(0,.55,len(xx)); A=np.c_[np.ones(len(xx)),xx]; c=np.linalg.lstsq(A,yy,rcond=None)[0]; xp=np.linspace(.5,8.5,200)
    f,(a,)=fig(); a.scatter(xx,yy,c=B,label='Observaciones'); a.plot(xp,c[0]+c[1]*xp,c=G,label='Ajuste LS'); a.vlines(xx,np.minimum(yy,A@c),np.maximum(yy,A@c),color=R,ls='--',label='Residuos'); xy(a,'Variable explicativa','Respuesta'); a.set_title('El ajuste minimiza la suma de residuos al cuadrado'); leg(a); save(f,'18_ajuste')
    f,(a,)=fig(); yy2=yy.copy(); yy2[-1]+=3; w=np.ones(8); w[-1]=.05; c0=np.linalg.lstsq(A,yy2,rcond=None)[0]; cw=np.linalg.lstsq(A*np.sqrt(w[:,None]),yy2*np.sqrt(w),rcond=None)[0]; a.scatter(xx,yy2,c=B,s=45); a.scatter(xx[-1],yy2[-1],facecolors='none',edgecolors=R,s=140,label='Observación de peso 0.05'); a.plot(xp,c0[0]+c0[1]*xp,c=R,label='LS sin ponderar'); a.plot(xp,cw[0]+cw[1]*xp,c=G,label='LS ponderado'); xy(a,'Variable explicativa','Respuesta'); a.set_title('Ponderación: reducir la influencia de una observación'); leg(a); save(f,'19_ponderacion')
    f,(a,)=fig(); x=np.linspace(-.5,2.5,300); y=np.linspace(-.5,2.5,300); X,Yg=np.meshgrid(x,y); a.contour(X,Yg,(X+Yg-2)**2,levels=[.03,.15,.6,1.5],colors=B,linewidths=1); a.plot(x,2-x,c=B,ls='--',label='Soluciones exactas $x_1+x_2=2$'); th=np.linspace(0,2*np.pi,300); a.plot(np.sqrt(2)*np.cos(th),np.sqrt(2)*np.sin(th),c=P,ls=':',label='Norma mínima'); point(a,1,1,'LS de norma mínima',B); point(a,2/3,2/3,r'$\lambda=1$',G,(-68,-17)); a.set(xlim=(-.4,2.4),ylim=(-.4,2.4),title='Regularización selecciona y reduce la norma'); equal(a); xy(a,'$x_1$','$x_2$'); leg(a,loc='upper right'); save(f,'20_regularizacion')
    # 21-24 LP
    f,(a,)=fig(); lp(a); xx=np.linspace(0,4.2,200); a.plot(xx,4-xx,c=R,ls='--',label='$x+y=4$'); a.axvline(3,c=P,ls='--',label='$x=3$'); a.axhline(3,c=B,ls='--',label='$y=3$'); a.text(1.2,1.3,'Región\nfactible',ha='center',color=G); a.set_title('Intersección de semiespacios'); leg(a,loc='upper right'); save(f,'21_poliedro')
    f,(a,)=fig(); lp(a); w=np.array([.2,.15,.2,.3,.15]); p=w@V; point(a,*p,r'$x=\sum\alpha_i v_i$',B); 
    for i,v in enumerate(V): a.plot([p[0],v[0]],[p[1],v[1]],c=GR,ls=':',lw=1); a.annotate(f'$v_{i+1}$',v,xytext=(4,6),textcoords='offset points',color=G)
    a.set_title('Todo punto del politopo es combinación de vértices'); save(f,'22_vertices')
    f,aa=fig(2); xx=np.linspace(0,4.2,200)
    for a in aa:lp(a)
    for k in [3,6,9,11]:aa[0].plot(xx,(k-3*xx)/2,c=R if k==11 else GR,ls='-' if k==11 else '--',lw=1.6)
    point(aa[0],3,1,'Z=11',R); aa[0].set_title('max 3x+2y: vértice óptimo'); aa[1].plot([3,1],[1,3],c=R,lw=4); aa[1].set_title('max x+y: arista óptima'); save(f,'23_caras_optimas')
    f,(a,)=fig(); lp(a); arrow(a,(0,0),(3,0)); arrow(a,(3,0),(3,1)); point(a,0,0,'A: Z=0',R); point(a,3,0,'B: Z=9',R,(-55,-20)); point(a,3,1,'C: Z=11',R); a.set_title('Simplex: pivotes entre bases factibles'); save(f,'24_simplex')
    # 25 descent sublevels
    f,(a,)=fig(); H=np.diag([1.,4.]); contour(a,H,(-3,3),(-2,2),[.25,1,2,4,7.625,12]); x=np.array([2.5,1.5]); path=[x.copy()];
    for _ in range(9): x=x-.36*(H@x); path.append(x.copy())
    path=np.array(path); a.plot(*path.T,'o-',color=R,ms=3); point(a,*path[0],'$x_0$',R); point(a,0,0,'$x^*$',G); a.set_title('Iterados de descenso dentro del subnivel inicial'); save(f,'25_iterados')
    f,(a,)=fig(); k=np.arange(5); a.semilogy(k,.1/(1+k),'-o',c=GR,label='Sublineal: 0.1/(k+1)'); a.semilogy(k,.1*.1**k,'-o',c=B,label='Lineal: $e_{k+1}=0.1e_k$'); a.semilogy(k,10.**(-1.5**k),'-o',c=P,label='Superlineal: $e_{k+1}=e_k^{1.5}$'); a.semilogy(k,10.**(-2.**k),'-o',c=G,label='Cuadrática: $e_{k+1}=e_k^2$'); a.set(ylim=(1e-17,1),xlabel='Iteración k',ylabel='Error teórico',title='Comparación de tasas de convergencia'); leg(a); save(f,'26_convergencia')
    f,(a,)=fig(); H=np.diag([1.,2.]); contour(a,H,(-3,3),(-3,3)); p=np.array([1.5,1.]); g=H@p; point(a,*p,'$x_k$',K); arrow(a,p,p+.55*g,R); arrow(a,p,p-.55*g,G); a.text(2.15,2.3,'$g_k$',color=R); a.text(.4,-.1,'$-g_k$',color=G); d=np.array([-1.,.25]); arrow(a,p,p+d,P); a.text(.2,1.42,'$d$ de descenso',color=P); a.set_title('Direcciones de descenso: producto escalar negativo'); save(f,'27_direcciones')
    f,(a,)=fig(); t=np.linspace(0,1.7,400); z=(t-.7)**2+1; a.plot(t,z,c=B,label=r'$\phi(t)=f(x_k+td_k)$'); point(a,0,z[0],'Inicio',R); point(a,.7,1,'$t^*=0.7$',G); a.axvline(.7,c=G,ls=':'); a.set_title('Exact line search: mínimo sobre el rayo'); xy(a,'t',r'$\phi(t)$'); leg(a); save(f,'28_exact_line_search')
    f,(a,)=fig(); t=np.linspace(0,1.05,400); fun=lambda t:(1-2*t)**2; line=lambda t:1-t; a.plot(t,fun(t),c=B,label=r'$\phi(t)=(1-2t)^2$'); a.plot(t,line(t),c=R,ls='--',label='Recta Armijo, α=0.25'); a.fill_between(t,fun(t),line(t),where=fun(t)<=line(t),color=G,alpha=.18); point(a,1,1,'t=1 rechazado',R,(-90,12)); point(a,.5,0,'t=0.5 aceptado',G); a.set(title='Backtracking: aceptar solo descenso suficiente',ylim=(-.08,1.15)); xy(a,'t',r'$\phi(t)$'); leg(a); save(f,'29_armijo')
    # 30 trust region exact slide example
    f,(a,)=fig(); d=np.linspace(-1.1,1.1,300); a.plot(d,(1+d)**4,c=B,label='Real: $(1+d)^4$'); a.plot(d,1+4*d+6*d*d,c=P,ls='--',label='Modelo cuadrático'); a.axvspan(-1,1,color=G,alpha=.08); a.axvline(-1,c=GR,ls=':'); a.axvline(1,c=GR,ls=':'); point(a,-1/3,1/3,'Modelo: 1/3',P,(-100,15)); point(a,-1/3,(2/3)**4,'Real: 16/81',G,(8,-14)); a.set(ylim=(-.2,7),title='Trust region: ejemplo de clase, δ=1'); xy(a,'Paso d','Valor'); leg(a); save(f,'30_trust_modelo')
    f,(a,)=fig(); H=np.diag([1.,3.]); contour(a,H,(-3,3),(-2.5,2.5)); p=np.array([2.,1.]); a.add_patch(Circle(p,.95,ec=G,fc=G,alpha=.18,lw=2)); point(a,*p,'$x_k$',B); q=p-.95*(H@p)/np.linalg.norm(H@p); arrow(a,p,q,G); point(a,*q,'Paso acotado',G,(-100,-18)); point(a,0,0,'Mínimo del modelo',R); a.set_title('Trust region: el candidato debe respetar el radio'); save(f,'31_trust_region')
    # 32-34 gradient
    f,aa=fig(3,(10,3.15)); k=np.arange(10)
    for a,t,title in zip(aa,[.05,.8,2.1],['Paso pequeño','Paso adecuado','Paso divergente']):
        a.plot(k,(1-t)**k,'o-',c=R if t>2 else B); a.axhline(0,c=G,ls='--'); a.set(title=f'{title}\nt={t}',xlabel='k',ylabel='$x_k$'); a.xaxis.set_major_locator(MaxNLocator(integer=True))
    save(f,'32_paso_gradiente')
    H=np.diag([1.,12.]); p=np.array([2.8,1.]);
    def gd_path(p,H,n,bb=False):
        q=p.copy(); out=[q.copy()]; steps=[]; prev=None; pg=None
        for k in range(n):
            g=H@q
            if np.linalg.norm(g)<1e-12:break
            if bb and prev is not None:
                s=q-prev; y=g-pg; t=(s@y)/(y@y)
            else:t=(g@g)/(g@H@g)
            prev=q.copy(); pg=g.copy(); q=q-t*g; out.append(q.copy()); steps.append(t)
        return np.array(out),np.array(steps)
    f,(a,)=fig(); contour(a,H,(-3.2,3.2),(-1.5,1.5)); path,_=gd_path(p,H,14); a.plot(*path.T,'o-',c=R,ms=3); point(a,*p,'$x_0$',R); point(a,0,0,'Óptimo',G); a.set_title('Gradient descent con búsqueda exacta: zigzag en un valle'); save(f,'33_zigzag')
    f,aa=fig(2); paths=[gd_path(p,H,15),gd_path(p,H,15,True)]
    for a,(path,ts),title in zip(aa,paths,['Búsqueda exacta','BB2 (primer paso exacto)']):
        contour(a,H,(-3.2,3.2),(-1.5,1.5)); a.plot(*path.T,'o-',c=R,ms=3); a.set_title(title); point(a,0,0,None,G)
    save(f,'34_bb2')
    # 35-36 root finding
    F=lambda x:x*x-2; x=np.linspace(.3,2.7,400); x0=2.4; x1=x0-F(x0)/(2*x0)
    f,(a,)=fig(); a.plot(x,F(x),c=B,label='$F(x)=x^2-2$'); a.axhline(0,c=K,lw=1); a.plot(x,F(x0)+2*x0*(x-x0),c=R,ls='--',label='Tangente'); point(a,x0,F(x0),'$(x_k,F(x_k))$',R); point(a,x1,0,'$x_{k+1}$',G); point(a,np.sqrt(2),0,'Raíz',B,(-45,-20)); a.set(ylim=(-2.5,5),title='Newton para raíces: intersección de la tangente con el eje'); xy(a,'x','F(x)'); leg(a); save(f,'35_newton_raiz')
    p,q=1.,2.4; slope=(F(q)-F(p))/(q-p); r=q-F(q)/slope
    f,(a,)=fig(); a.plot(x,F(x),c=B,label='$F(x)=x^2-2$'); a.axhline(0,c=K,lw=1); a.plot(x,F(q)+slope*(x-q),c=R,ls='--',label='Recta secante'); point(a,p,F(p),'$x_{k-1}$',R); point(a,q,F(q),'$x_k$',R); point(a,r,0,'$x_{k+1}$',G,(-75,12)); a.set(ylim=(-2.5,5),title='Secante: aproximar la derivada con dos evaluaciones'); xy(a,'x','F(x)'); leg(a); save(f,'36_secante')
    f,(a,)=fig(); contour(a,H,(-3.2,3.2),(-1.6,1.6)); path,_=gd_path(p=np.array([2.8,1.]),H=H,n=9); a.plot(*path.T,'o-',c=R,ms=3,label='Gradiente'); arrow(a,(2.8,1),(0,0),G); a.plot([],[],c=G,label='Newton (un paso)'); point(a,0,0,'$x^*$',G); a.set_title('Newton compensa la curvatura en una cuadrática'); leg(a); save(f,'37_newton_2d')
    f,aa=fig(2); fun=lambda x:np.exp(x)-x; x0=-3.; d=np.exp(3)-1; t=1.;
    while fun(x0+t*d)>fun(x0)+.25*t*(np.exp(x0)-1)*d:t*=.5
    x1=x0+t*d; xx=np.linspace(-3.5,17,350); aa[0].semilogy(xx,fun(xx),c=B); point(aa[0],x0,fun(x0),'Inicio',G); point(aa[0],x0+d,fun(x0+d),'Paso completo',R,(-85,8)); aa[0].set_title('Newton completo: gran sobrepaso'); xy(aa[0],'x','f(x) (log)'); xx=np.linspace(-3.5,3,350); aa[1].plot(xx,fun(xx),c=B); point(aa[1],x0,fun(x0),'Inicio',R); point(aa[1],x1,fun(x1),f'Armijo t={t:g}',G); point(aa[1],0,1,'Mínimo',P); aa[1].set(ylim=(0,8),title='Newton amortiguado: paso aceptado'); xy(aa[1],'x','f(x)'); save(f,'38_damped_newton')
    f,(a,)=fig(); d=np.linspace(-3,3,400); a.plot(d,-.5*d*d,c=R,ls='--',label='Modelo cuadrático no acotado'); a.plot(d,-.5*d*d+np.abs(d)**3/3,c=G,label='Modelo con penalización cúbica'); a.axvline(0,c=GR,ls=':'); a.set_title('Regularización cúbica: penalizar pasos grandes'); xy(a,'d','Modelo'); leg(a); save(f,'39_regularizacion_cubica')
    # 40 Broyden numerical example
    f,aa=fig(2); xx=np.linspace(.6,1.9,300); aa[0].plot(xx,3-xx**2,c=B,label='$F_1=0$'); aa[0].plot(xx,np.sqrt(3-xx),c=P,label='$F_2=0$'); arrow(aa[0],(1,1),(1.5,1.5),R); point(aa[0],1,1,'$x_0$',R); point(aa[0],1.5,1.5,'$x_1$',R); root=(-1+np.sqrt(13))/2; point(aa[0],root,root,'Raíz',G,(-45,-20)); aa[0].set(xlim=(.65,1.85),ylim=(.65,1.85),title='Sistema no lineal de la diapositiva 42'); equal(aa[0]); xy(aa[0]); leg(aa[0]); t=np.linspace(0,.75,150); aa[1].plot(t,(1+t)**2+(1+t)-3,c=B,label='$F_1(1+t,1+t)$'); aa[1].plot(t,-1+2*t,c=GR,ls='--',label='Modelo inicial'); aa[1].plot(t,-1+3.5*t,c=G,ls='--',label='Secante actualizada'); point(aa[1],0,-1,'$F_1(x_0)$',R); point(aa[1],.5,.75,'$F_1(x_1)$',R); aa[1].set_title('La actualización reproduce el cambio real'); xy(aa[1],'t','Componente 1'); leg(aa[1]); save(f,'40_broyden')
    f,aa=fig(2); H=np.array([[4.,1.],[1.,2.]]); s=np.array([1.,.6]); y=H@s; I=np.eye(2); Bs=I@s; B1=I+np.outer(y,y)/(y@s)-np.outer(Bs,Bs)/(s@Bs)
    for a,M,title in zip(aa,[I,B1],['Antes: $B_0=I$','Después: $B_1$ satisface secante']):
        contour(a,H,(-2,2),(-2,2),[.5,1,2,4,6]); xx=np.linspace(-2,2,180); X,Yg=np.meshgrid(xx,xx); Z=.5*(M[0,0]*X*X+2*M[0,1]*X*Yg+M[1,1]*Yg*Yg); a.contour(X,Yg,Z,levels=[.5,1,2,4,6],colors=R,linestyles='--',linewidths=1); arrow(a,(0,0),s,G); a.set_title(title)
    aa[0].plot([],[],c=B,label='Curvatura real'); aa[0].plot([],[],c=R,ls='--',label='Aproximación'); leg(aa[0],loc='upper right'); save(f,'41_bfgs')
    # 42–43 duality
    f,(a,)=fig(); xx=np.linspace(-.7,2.8,350); a.axvspan(1,2.8,color=G,alpha=.1,label='Factible: x≥1'); a.plot(xx,xx*xx,c=B,label='$f_0(x)=x^2$');
    for lam,c in [(0.8,GR),(2,G),(3,P)]:
        a.plot(xx,xx*xx+lam*(1-xx),c=c,ls='--',label=f'L(x, λ={lam:g})'); point(a,lam/2,lam-lam*lam/4,None,c)
    point(a,1,1,'Primal óptimo',R); a.set(ylim=(-.15,5),title='Lagrangiana: mínimos globales que acotan el primal'); xy(a,'x','Valor'); leg(a,ncol=2); save(f,'42_lagrangiana')
    f,(a,)=fig(); lam=np.linspace(0,4.8,300); a.plot(lam,lam-lam*lam/4,c=B,label=r'$g(\lambda)=\lambda-\lambda^2/4$'); a.axhline(1,c=G,ls='--',label='$p^*=1$'); point(a,2,1,'$d^*=p^*$',G); point(a,.7,.7-.7**2/4,'Cota dual',P); arrow(a,(.7,.7-.7**2/4),(.7,1),R); a.set(ylim=(-1,1.3),title='Maximizar g: encontrar la mejor cota inferior'); xy(a,r'$\lambda$',r'$g(\lambda)$'); leg(a); save(f,'43_dual')
    # 44 Nelder Mead four operations
    f,aa=fig(4,(12,3.2)); best=np.array([0.,0.]); mid=np.array([1.2,.3]); worst=np.array([.5,1.5]); c=(best+mid)/2; refl=2*c-worst; exp=c+2*(refl-c); contract=c+.5*(worst-c); base=np.array([best,mid,worst]);
    for a,q,title in zip(aa,[refl,exp,contract,None],['Reflexión','Expansión','Contracción interior','Reducción']):
        a.plot(*np.vstack([base,base[0]]).T,c=GR,ls='--',lw=1.3); point(a,*best,'Mejor',G); point(a,*worst,'Peor',R); point(a,*c,None,GR)
        nv=np.array([best,mid,q]) if q is not None else best+.5*(base-best); a.plot(*np.vstack([nv,nv[0]]).T,c=B); poly(a,nv,B,.1)
        if q is not None:arrow(a,worst,q,P)
        else:
            for i in [1,2]:arrow(a,base[i],nv[i],P)
        a.set(xlim=(-.3,1.65),ylim=(-2.55,1.9),title=title); equal(a); a.set_xticks([]); a.set_yticks([])
    save(f,'44_nelder_mead')
    f,(a,)=fig(); xx=np.linspace(-1.8,1.8,400); yy=np.linspace(-.5,3,400); X,Yg=np.meshgrid(xx,yy); Z=100*(Yg-X*X)**2+(1-X)**2; a.contour(X,Yg,Z,levels=[.05,.2,1,2,5,10,25,50,100,250,500],cmap='viridis',linewidths=1.1); a.plot(xx,xx*xx,c=GR,ls='--',label='$y=x^2$'); point(a,1,1,'Mínimo global',G); point(a,-1,0,'Inicio de la entrega',R); a.set(xlim=(-1.8,1.8),ylim=(-.5,3),title='Rosenbrock: valle curvo y estrecho'); xy(a); equal(a); leg(a); save(f,'45_rosenbrock')

if __name__=='__main__':main()

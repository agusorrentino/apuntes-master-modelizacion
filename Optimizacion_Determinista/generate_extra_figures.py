"""Extra figures for edition 2. All plots computed from explicit formulas.
Run: python generate_extra_figures.py [--preview]
"""
from generate_figures import *

def main():
    # 46: equality elimination
    f,(a,)=fig(); x=np.linspace(-1,3,200); a.plot(x,2-x,c=G,label='$x+y=2$'); a.plot([0,2],[2,0],c=G,lw=5,alpha=.5,label='segmento factible'); a.contour(*np.meshgrid(x,x),np.add.outer(x*x,x*x),levels=[2,4,6,8],colors=B,alpha=.65); point(a,1,1,'$(1,1)$'); a.set(xlim=(-.5,2.5),ylim=(-.5,2.5),title='Eliminar una igualdad: $y=2-x$'); equal(a);xy(a);leg(a);save(f,'46_eliminar_igualdad')
    f,aa=fig(2); x=np.linspace(-2,2,200); X,T=np.meshgrid(x,np.linspace(-1,4,200));
    for a,z,title in zip(aa,[X**2,(X**2-1)**2],['Epígrafo convexo','Epígrafo no convexo']):
        a.contourf(X,T,T>=z,levels=[.5,1.5],colors=[G],alpha=.22);a.plot(x,z[0],c=B);a.set(ylim=(-.2,3.5),title=title);xy(a,'x','t')
    aa[0].plot([-1,1],[1,1],c=R);aa[1].plot([-1,1],[0,0],c=R);save(f,'47_convexidad_epigrafo')
    f,(a,)=fig();x=np.linspace(-2.5,2.5,300); a.plot(x,x**4,c=B,label='$x^4$');a.plot(x,-x**4,c=R,label='$-x^4$');a.plot(x,x**3,c=P,label='$x^3$');point(a,0,0,'$f\'(0)=f\'\'(0)=0$',K);a.set(ylim=(-7,7),title='Hessiana nula: tres clasificaciones distintas');xy(a,'x','f(x)');leg(a);save(f,'48_hessiana_nula')
    f,(a,)=fig(); x=np.linspace(-.2,2.2,150); X,Yy=np.meshgrid(x,x); Z=(X+Yy-2)**2+1*(X**2+Yy**2); a.contour(X,Yy,Z,levels=[1.4,1.6,2,3,5,7],colors=B);a.plot(x,2-x,ls='--',c=G,label='$x+y=2$'); ll=np.logspace(-3,2,100);a.plot(2/(2+ll),2/(2+ll),c=R,lw=2,label='Trayectoria al aumentar $\\lambda$');point(a,2/3,2/3,'$\\lambda=1$',R);point(a,1,1,'$\\lambda\\to0$',G);a.set(title='Regularización: trayectoria de soluciones',xlim=(-.2,2.2),ylim=(-.2,2.2));xy(a);equal(a);leg(a);save(f,'49_trayectoria_ridge')
    f,(a,)=fig(); v=np.array([[0,0],[4.5,0],[3.75,1.25],[0,5]]);poly(a,v);a.plot(*np.vstack([v,v[0]]).T,c=G);xx=np.linspace(0,5.2,200);a.plot(xx,5-xx,c=B,ls='--',label='$x_1+x_2=5$');a.plot(xx,(45-10*xx)/6,c=P,ls='--',label='$10x_1+6x_2=45$');a.plot(xx,(23.75-5*xx)/4,c=R,label='$5x_1+4x_2=23.75$');point(a,3.75,1.25,'Óptimo',R,(-70,10));a.set(xlim=(-.2,5.5),ylim=(-.2,6),title='LPExampleStatements, ejercicio 1');xy(a,'$x_1$','$x_2$');equal(a);leg(a);save(f,'50_lp_ejercicio')
    f,(a,)=fig(size=(8.5,4.4)); q=np.array([[30,0,10,0,0],[0,0,0,30,20],[0,50,30,0,20]]); yp=[3,1.5,0]; yb=np.linspace(3.4,-.4,5)
    for i,y in enumerate(yp):point(a,0,y,f'D{i+1}',B,(-35,0))
    for j,y in enumerate(yb):point(a,4,y,f'B{j+1}',G,(8,0))
    for i,j in zip(*np.where(q>0)):
        a.plot([0,4],[yp[i],yb[j]],c=[B,P,G][i],lw=.8+q[i,j]/20,alpha=.85);a.text(1.1+.5*i,(1-(1.1+.5*i)/4)*yp[i]+((1.1+.5*i)/4)*yb[j]+.09,str(q[i,j]),fontsize=9,bbox=dict(fc='white',ec='none',alpha=.9,pad=1))
    a.set(xlim=(-.6,4.6),ylim=(-.8,3.8),title='Una solución óptima de transporte: flujo por ruta');a.axis('off');save(f,'51_transporte')
    f,(a,)=fig();t=np.linspace(0,1.15,300);phi=(1-2*t)**2;a.plot(t,phi,c=B,label='$\\phi(t)$');
    for al,c in zip([.1,.5,.9],[G,P,R]):a.plot(t,1-4*al*t,c=c,ls='--',label=f'α={al}');a.axhline(0,c=GR,lw=.5)
    a.set(ylim=(-1.6,2),title='Armijo: aumentar α exige más descenso');xy(a,'t','$\\phi(t)$');leg(a);save(f,'52_armijo_alpha')
    f,aa=fig(2);d=np.linspace(-1,1,400);m=1+4*d+6*d*d;z=(1+d)**4
    for a,r in zip(aa,[.15,1]):
        a.plot(d,m,c=P,label='modelo');a.plot(d,z,c=B,label='función real');a.axvspan(-r,r,alpha=.12,color=G);s=max(-r,-1/3);point(a,s,1+4*s+6*s*s,'paso');a.set(xlim=(-.6,.65),ylim=(-.1,2.7),title=f'Radio δ={r}');xy(a,'d','valor');leg(a)
    save(f,'53_trust_radio')
    f,(a,)=fig(); x=np.linspace(-2.5,2.5,200); X,Yy=np.meshgrid(x,x); Z=.5*(X**2+12*Yy**2);a.contour(X,Yy,Z,levels=[.2,.5,1,2,4,8,16,32],colors=GR); p=np.array([2.,1.]); H=np.diag([1.,12.]);g=H@p;t=(g@g)/(g@H@g);q=p-t*g;g2=H@q;arrow(a,p,q,R);arrow(a,q,q-.08*g2,G);point(a,*p,'$x_k$');point(a,*q,'$x_{k+1}$',G);a.set(title='Búsqueda exacta: gradientes consecutivos ortogonales');xy(a);equal(a);save(f,'54_gradientes_ortogonales')
    f,(a,)=fig();x=np.linspace(-2,2,350);fn=lambda x: x*x+.1*x**4;xx=np.array([.5]); hist=[.5];
    for _ in range(3):u=hist[-1];hist.append(u-(2*u+.4*u**3)/(2+1.2*u*u))
    a.plot(x,fn(x),c=B,label='función');u=.5;d=x-u; a.plot(x,fn(u)+(2*u+.4*u**3)*d+.5*(2+1.2*u*u)*d*d,c=P,ls='--',label='modelo cuadrático');point(a,.5,fn(.5),'inicio');point(a,hist[1],fn(hist[1]),'Newton',G);a.set(xlim=(-.7,1),ylim=(-.05,1.1),title='Newton: minimizar el modelo local');xy(a,'$x-1$','f');leg(a);save(f,'55_newton_modelo')
    f,aa=fig(2); results=[]
    for start in [1.5,4]:
        x=start;steps=[];res=[abs(2*(x-1)+.4*(x-1)**3)]
        while res[-1]>=1e-8:
            u=x-1;d=-(2*u+.4*u**3)/(2+1.2*u*u);x+=d;steps.append(abs(d));res.append(abs(2*(x-1)+.4*(x-1)**3))
        aa[0].semilogy(range(1,len(steps)+1),steps,'o-',label=f'$x_0={start}$');aa[1].semilogy(range(len(res)),np.maximum(res,1e-17),'o-',label=f'$x_0={start}$')
    for a,t in zip(aa,['Tamaño del paso','Residuo del gradiente']):a.set(title=t,xlabel='iteración');leg(a)
    save(f,'56_newton_escalar_entrega')
    f,(a,)=fig(); x=np.linspace(-.2,4.3,200); y=np.linspace(-1.5,2.3,200); X,Yy=np.meshgrid(x,y);Z=(X-1)**2+2*(Yy+1)**2+.1*(X-1)**4+.1*(Yy+1)**4;a.contour(X,Yy,Z,levels=[.02,.1,.5,1,2,4,8,16,32,64],colors=GR)
    for start,c in [(np.array([1.5,-.5]),G),(np.array([4.,2.]),R)]:
        p=start.copy(); hist=[p.copy()]
        for _ in range(12):
            u=p-[1,-1];g=np.array([2*u[0]+.4*u[0]**3,4*u[1]+.4*u[1]**3]);
            if np.linalg.norm(g)<1e-8:break
            p=p-g/np.array([2+1.2*u[0]**2,4+1.2*u[1]**2]);hist.append(p.copy())
        a.plot(*np.array(hist).T,'o-',c=c,label=str(start))
    a.set(title='Newton 2D: dos inicializaciones de Delivery 1');xy(a);leg(a);save(f,'57_newton_vectorial_entrega')
    f,aa=fig(2);x=-3.;ts=[];err=[]
    for k in range(50):
        fun=lambda x:np.exp(x)-x;g=np.exp(x)-1;err.append(max(0,fun(x)-1));
        if abs(g)<1e-8:break
        d=-g/np.exp(x);t=1.
        while fun(x+t*d)>fun(x)+.25*t*g*d:t*=.5
        ts.append(t);x+=t*d
    aa[0].step(range(len(ts)),ts,where='mid',c=B);aa[0].set(title='Pasos aceptados',xlabel='k',ylabel='$t_k$',ylim=(0,1.1));e=np.array(err);ii=np.where(e>0)[0];aa[1].semilogy(ii,e[ii],'o-',c=G);aa[1].set(title='Error del objetivo',xlabel='k',ylabel='$f(x_k)-1$');save(f,'58_damped_entrega')
    f,aa=fig(2);s=np.array([1.,1.]);H=np.array([[4.,1.],[1.,2.]]);y=H@s;B0=np.eye(2);B1=B0+np.outer(y,y)/(y@s)-np.outer(s,s)/(s@s)
    for a,M,title in zip(aa,[B0,B1],['Antes: $B_0=I$','Después: $B_1s=y$']):
        contour(a,M,(-2,2),(-2,2),[.5,1,2,4,8]);arrow(a,(0,0),s,G);arrow(a,(0,0),M@s/3,R);a.set_title(title+' (flecha roja: Bs/3)')
    save(f,'59_bfgs_secante')
    f,(a,)=fig();x=np.linspace(-1,3,400);a.plot(x,x*x,c=B,label='$f(x)=x^2$');a.axvspan(1,3,color=G,alpha=.1,label='factible $x\\geq1$');
    for lam,c in [(0,GR),(1,P),(2,R)]:
        a.plot(x,x*x+lam*(1-x),c=c,ls='--',label=f'$L(x,{lam})$');point(a,lam/2,lam-lam*lam/4,None,c)
    a.set(ylim=(-.4,5),title='La función dual es el mínimo de cada lagrangiana');xy(a,'x','valor');leg(a);save(f,'60_lagrangianas')
    f,(a,)=fig(); lam=np.linspace(0,4,250);a.plot(lam,lam-lam**2/4,c=B,label='$g(\\lambda)$');
    for x,c in [(0,GR),(.5,P),(1,G),(1.5,R)]:a.plot(lam,x*x+lam*(1-x),ls='--',c=c,label=f'$L({x},\\lambda)$')
    a.set(ylim=(-.6,3.5),title='Dual: envolvente inferior de funciones afines');xy(a,'$\\lambda$','valor');leg(a);save(f,'61_dual_envolvente')
    f,(a,)=fig();x=np.linspace(-2,2,350);fun=lambda x:10-5*np.exp(-(x-.5)**2)+x*x;a.plot(x,fun(x),c=B);point(a,.41617693,fun(.41617693),'mínimo ≈ 0.416',G);point(a,-2,fun(-2),'inicio',R);a.set(title='Práctica 1: objetivo escalar');xy(a,'x','f(x)');save(f,'62_practica_1')
    f,(a,)=fig();x=np.linspace(5,15,350);X,Yy=np.meshgrid(x,x);Z=(X-10)**2+(Yy-10)**2+10*np.cos(X)*np.sin(Yy);cs=a.contour(X,Yy,Z,levels=[-5,-2,0,3,6,10,20,35,50],cmap='viridis');a.clabel(cs,fontsize=7);point(a,9.52639195,8.21995195,'-5.90',R);point(a,12.12055828,10.81411827,'-3.71',R);point(a,6.9544384,10.79190551,'2.23',R);point(a,9.54860472,13.38607183,'4.42',R);a.set(title='Práctica 3: pozos locales por término oscilatorio');xy(a);equal(a);save(f,'63_practica_3')
    f,(a,)=fig();x=np.linspace(-1.7,1.7,340);y=np.linspace(-.5,2.8,340);X,Yy=np.meshgrid(x,y);Z=100*(Yy-X*X)**2+(1-X)**2;a.contour(X,Yy,Z,levels=[.05,.2,1,2,5,10,25,50,100,250,500],colors=GR,linewidths=.8);p=np.array([-1.,0.]); hist=[p.copy()]
    for k in range(1000):
        x,y=p;g=np.array([-400*x*(y-x*x)+2*(x-1),200*(y-x*x)]);H=np.array([[1200*x*x-400*y+2,-400*x],[-400*x,200.]])
        if np.linalg.norm(g)<1e-6:break
        d=np.linalg.solve(H,-g)
        if g@d>=0:d=-g
        fun=lambda p:100*(p[1]-p[0]**2)**2+(1-p[0])**2;t=1.
        while fun(p+t*d)>fun(p)+.25*t*(g@d):t*=.5
        p=p+t*d;hist.append(p.copy())
    a.plot(*np.array(hist).T,'o-',c=B,ms=3,label=f'{len(hist)-1} pasos (Python)');point(a,1,1,'óptimo',G);a.set(title='Rosenbrock: Newton protegido + Armijo');xy(a);leg(a);save(f,'64_rosenbrock_trayectoria')
    f,(a,)=fig();x=np.linspace(-1.8,1.8,90);y=np.linspace(-.5,3,90);X,Yy=np.meshgrid(x,y);Z=100*(Yy-X*X)**2+(1-X)**2;plt.close(f);f=plt.figure(figsize=(7,4.7));a=f.add_subplot(111,projection='3d');a.plot_surface(X,Yy,np.log1p(Z),cmap='viridis',alpha=.85,linewidth=0);a.scatter([1],[1],[0],c=R,s=50);a.set(xlabel='x',ylabel='y',zlabel='$\\log(1+f)$',title='Superficie de Rosenbrock (altura logarítmica)');save(f,'65_rosenbrock_superficie')

if __name__=='__main__':main()

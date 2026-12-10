from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
out=Path(__file__).resolve().parent/'figures'
plt.rcParams.update({'font.size':11,'svg.fonttype':'none','font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(figsize=(8.6,2.7)); ax.set_xlim(-.35,6.35); ax.set_ylim(-.9,1.55); ax.axis('off')
xs=[0,1.65,3.55,6]; labs=[r'$g(\lambda,\nu)$',r'$d^*$',r'$p^*$',r'$f_0(x)$']; sub=['Cota dual','Óptimo dual','Óptimo primal','Coste factible']; cols=['#277c55','#277c55','#315d98','#315d98']
ax.annotate('',xy=(6.3,0),xytext=(-.2,0),arrowprops={'arrowstyle':'->','color':'#6b7280','lw':1.4})
for x,l,t,c in zip(xs,labs,sub,cols):
 ax.scatter(x,0,s=55,c=c,zorder=3); ax.text(x,-.20,l,ha='center',va='top',color=c,fontsize=13); ax.text(x,-.53,t,ha='center',va='top',fontsize=10)
for a,b,y,label,col in [(1.65,3.55,.47,'Brecha óptima', '#b86b16'),(0,6,1.04,'Brecha del par factible','#4b5563')]:
 ax.add_patch(FancyArrowPatch((a,y),(b,y),arrowstyle='<->',mutation_scale=12,color=col,lw=1.5)); ax.text((a+b)/2,y+.10,label,ha='center',va='bottom',color=col)
 for x in (a,b): ax.plot([x,x],[.06,y],ls=':',color=col,lw=.9)
fig.tight_layout(); fig.savefig(out/'67_brecha_dual.svg',bbox_inches='tight'); plt.close(fig)
fig,ax=plt.subplots(figsize=(7.8,4.0)); x=np.linspace(-.25,2.45,500); ax.plot(x,x*x,color='#315d98',lw=2,label=r'$f_0(x)=x^2$'); ax.axvspan(1,2,color='#d1ead9',alpha=.8,label='Región factible');
for xx,c in [(1,'#277c55'),(1.5,'#b86b16'),(2,'#b84c43')]: ax.scatter(xx,xx**2,s=65,color=c,zorder=4)
ax.annotate(r'$x=1$: $\lambda_2=0$',(1,1),xytext=(.02,2.35),arrowprops={'arrowstyle':'->','color':'#277c55'},color='#277c55')
ax.annotate(r'$1<x<2$: $\lambda_1=\lambda_2=0$',(1.5,2.25),xytext=(.15,4.65),arrowprops={'arrowstyle':'->','color':'#b86b16'},color='#915b15')
ax.annotate(r'$x=2$: $\lambda_1=0$',(2,4),xytext=(2.12,3.1),arrowprops={'arrowstyle':'->','color':'#b84c43'},color='#b84c43',ha='left')
ax.set(xlim=(-.25,2.95),ylim=(-.15,5.55),xlabel='$x$',ylabel='$f_0(x)$'); ax.set_xticks([0,1,1.5,2]); ax.grid(alpha=.18); ax.legend(loc='upper right',frameon=False,fontsize=9); fig.tight_layout(); fig.savefig(out/'66_kkt_intervalo.svg',bbox_inches='tight'); plt.close(fig)

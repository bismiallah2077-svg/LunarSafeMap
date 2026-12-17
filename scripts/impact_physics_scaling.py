"""McGetchin conditional scaling. SI internally. Run from repository root."""
from pathlib import Path
import itertools
import numpy as np
import pandas as pd
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
out=Path('outputs/geometry/impact_physics_scaling_v1')
out.mkdir(exist_ok=True)
g=1.62
# Warren et al. 2019 Table 3 benchmark sets; independent scenarios, not site measurements.
materials={'Soil':(2000,.41,65000,.132,.26),'Rock':(3200,.55,6900000,.095,.257)}
def mass(d,rho):return rho*np.pi*d**3/6
def forward(d,v,rho,angle,kind,gamma=1.25,yscale=1,nu=1/3):
    rt,mu,Y,k1,k2=materials[kind.split()[0]]
    si=np.sin(np.radians(angle))
    if kind.endswith('gravity'):
        return gamma*1.161*(rho/rt)**(1/3)*d**.78*v**.44*g**(-.22)*si**(1/3)
    # Singer et al. S1. Normal component as an explicit obliquity approximation.
    u=v*si
    h=rt/rho
    gravity=g*d/(2*u**2)*h**((6*nu-2-mu)/(3*mu))
    strength=(k2*Y*yscale/(rt*u**2)*h**((6*nu-2)/(3*mu)))**((2+mu)/2)
    vol=k1*mass(d,rho)/rt*(gravity+strength)**(-3*mu/(2+mu))
    return gamma*2*1.1*vol**(1/3)
def solve(kind,D=222,v=15000,rho=3000,angle=45,gamma=1.25,yscale=1,nu=1/3):
    fun=lambda d:forward(d,v,rho,angle,kind,gamma,yscale,nu)-D
    d=brentq(fun,.01,1000,xtol=1e-12)
    m=mass(d,rho)
    return dict(model=kind,rim_m=D,speed_kms=v/1000,rho_kgm3=rho,angle_deg=angle,gamma=gamma,Y_factor=yscale,nu=nu,
                projectile_m=d,mass_t=m/1000,energy_TJ=.5*m*v*v/1e12,closure_m=abs(fun(d)))
kinds=['Soil','Rock','Soil gravity','Rock gravity']
grid=pd.DataFrame(solve(*args) for args in itertools.product(kinds,[213,222,231],[10000,15000,20000,25000],[1500,3000,4500],[30,45,60,90]))
base=pd.DataFrame([solve(k) for k in kinds])
sweep=[]
for kind in kinds[:2]:
 for arg,vals in dict(D=[213,231],v=[10000,25000],rho=[1500,4500],angle=[30,90],gamma=[1.2,1.3],yscale=[0,.1,10],nu=[.4]).items():
  for value in vals:sweep.append(dict(variable=arg,value=value,**solve(kind,**{arg:value})))
sens=pd.DataFrame(sweep)
# Kept entirely outside the inverse solver
reference=6.5e10*1000
mref=2*reference/15000**2
dref=(6*mref/(np.pi*3000))**(1/3)
base['energy_over_paper']=base.energy_TJ*1e12/reference
base['rim_at_paper_energy_m']=[forward(dref,15000,3000,45,k) for k in kinds]
assert abs(mass(dref,3000)*15000**2/2/reference-1)<1e-12
assert len(grid)==576 and grid.closure_m.max()<1e-8 and sens.closure_m.max()<1e-8
assert grid.groupby(['model','speed_kms','rho_kgm3','angle_deg']).energy_TJ.apply(lambda a:a.is_monotonic_increasing).all()
for k in kinds[:2]:
 assert solve(k,yscale=0)['energy_TJ']<solve(k)['energy_TJ']<solve(k,yscale=10)['energy_TJ']
for k in kinds[2:]:
 rt=materials[k.split()[0]][0]
 check=(222/1.25/1.161/(3000/rt)**(1/3)/15000**.44*g**.22/(.5**(1/6)))**(1/.78)
 assert abs(check-solve(k)['projectile_m'])<1e-9
for df,key in [(grid,'scenarios'),(base,'baseline'),(sens,'sensitivity')]:df.to_csv(out/(key+'.csv'),index=False)
print('paper',mref,dref,'closure',grid.closure_m.max())
print(base[['model','projectile_m','mass_t','energy_TJ','energy_over_paper','rim_at_paper_energy_m']].round(4).to_string(index=False))
print(grid[grid.rim_m==222].groupby('model')[['projectile_m','mass_t','energy_TJ']].agg(['min','max']).round(3))
print(sens.pivot(index=['variable','value'],columns='model',values='energy_TJ').round(3))
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#9baab9','text.color':'#142e46','pdf.fonttype':42})
fig,axs=plt.subplots(2,2,figsize=(10.5,6.3),layout='constrained')
a,b,c,e=axs.ravel()
colors=['#007869','#b4431c','#4174a6','#76548e']
for i,k in enumerate(kinds):
 col=colors[i]
 curve=pd.DataFrame(solve(k,v=v) for v in np.linspace(10000,25000,61))
 a.plot(curve.speed_kms,curve.projectile_m,c=col,lw=2,label=k)
 a.scatter(15,base.projectile_m[i],c=col,s=20)
 ang=pd.DataFrame(solve(k,angle=q) for q in np.linspace(30,90,61))
 b.plot(ang.angle_deg,ang.energy_TJ,c=col,lw=2)
 val=base.energy_TJ[i]
 c.barh(i,val,color=col,height=.62)
 c.text(val+1,i,f'{val:.1f}',va='center')
a.set(xlabel='Speed (km/s)',ylabel='Projectile diameter (m)',xticks=[10,15,20,25])
a.legend(frameon=False,ncol=2,fontsize=8)
b.axhline(65,ls='--',color='#354758',lw=1)
b.set(xlabel='Angle above horizontal (degrees)',ylabel='Energy (TJ)',xticks=[30,45,60,75,90])
c.axvline(65,ls='--',color='#354758',lw=1)
c.set(yticks=range(4),yticklabels=kinds,xlabel='Energy (TJ)',xlim=(0,max(74,base.energy_TJ.max()*1.18)))
c.invert_yaxis()
for i,k in enumerate(kinds[:2]):
 x=np.geomspace(.1,10,60)
 e.plot(x,[solve(k,yscale=h)['energy_TJ'] for h in x],lw=2,color=colors[i],label=k)
 e.scatter(1,base.energy_TJ[i],s=25,color=colors[i])
e.set(xscale='log',xlabel='Strength multiplier',ylabel='Energy (TJ)',xticks=[.1,1,10],xticklabels=['0.1','1','10'])
e.legend(frameon=False)
for ax,t in zip(axs.ravel(),['A   Size at 45°','B   Energy at 15 km/s','C   Reference scenario at 45° and 15 km/s','D   Target strength at 45° and 15 km/s']):
 ax.set_title(t,loc='left',weight='bold',fontsize=10.5)
 ax.grid(axis='y' if ax!=c else 'x',alpha=.22);ax.set_axisbelow(True)
fig.supxlabel('Rim diameter 222 m   |   Projectile density 3000 kg/m³   |   Dashed line: published estimate (65 TJ)',fontsize=9)
for ext in ['png','pdf']:fig.savefig(out/('scaling.'+ext),dpi=320)
im=Image.open(out/'scaling.png');im.thumbnail((990,630));im.save(out/'preview.png')

# A compatibility curve, calibrated to published energy only here.
matches=[]
for angle in [30,45,60,75,90]:
 fun=lambda y:forward(dref,15000,3000,angle,'Rock',yscale=y)-222
 if fun(0)<0:continue
 y=brentq(fun,0,100)
 assert abs(fun(y))<1e-7
 matches.append([angle,y,y*6.9,solve('Rock',angle=angle,yscale=y)['energy_TJ']])
pd.DataFrame(matches,columns=['angle_deg','Y_factor','strength_MPa','check_TJ']).to_csv(out/'compatibility.csv',index=False)
print('compatible',matches)
print('reference angle',brentq(lambda a:forward(dref,15000,3000,a,'Rock')-222,30,90))

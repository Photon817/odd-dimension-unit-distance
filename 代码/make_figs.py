import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from mpl_toolkits.mplot3d import Axes3D

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '图')
os.makedirs(OUT, exist_ok=True)
plt.rcParams['font.sans-serif']=['Arial Unicode MS','Songti SC']
plt.rcParams['axes.unicode_minus']=False

# ---------- Fig 1: phase transition ----------
ds=np.arange(2,15)
p=ds//2
c=np.where(ds>=4,(p-1)/(2*p),0.0)
fig,ax=plt.subplots(figsize=(8,4.2))
for d,cc in zip(ds,c):
    if d in (2,3):
        col='#9aa0a6'; lab='次二次区（未解）' if d==2 else None
    elif d%2==0:
        col='#1a73e8'; lab='偶数 d：精确（大 n）' if d==4 else None
    else:
        col='#e8710a'; lab='奇数 d：Θ(n^{4/3})，常数开放' if d==5 else None
    ax.bar(d,cc,width=0.7,color=col,label=lab,edgecolor='white')
    if d>=4:
        ax.text(d,cc+0.012,f'{cc:.3f}',ha='center',fontsize=8)
ax.text(2,0.02,'0',ha='center',fontsize=10,color='#5f6368')
ax.text(3,0.02,'0',ha='center',fontsize=10,color='#5f6368')
ax.annotate('d=4 相变',xy=(4,0.25),xytext=(4.6,0.42),fontsize=9,
            arrowprops=dict(arrowstyle='->',color='0.4',lw=0.8))
ax.set_xlabel('维数 d')
ax.set_ylabel('首项常数  (p−1)/(2p),  p=⌊d/2⌋')
ax.set_title('单位距离问题：d=4 处的相变（首项从 0 跳到 1/4）')
ax.set_xticks(ds); ax.set_ylim(0,0.55)
ax.legend(loc='upper left',fontsize=9)
ax.grid(axis='y',alpha=0.3)
plt.tight_layout(); plt.savefig(os.path.join(OUT, 'fig_phase.png'),dpi=200); plt.close()

# ---------- Fig 2: EHP constants ----------
cube_data=[(289,1326),(865,5502),(2017,16458),(3745,37038),(6337,73626),(10081,135882),(14689,222474),(20737,350382),(28513,534558)]
ball_data=[(109,354),(385,1848),(877,5388),(1729,13146),(2965,26832),(4801,50202),(7117,84906),(10141,135192),(13909,205158)]
mc=np.array([x[0] for x in cube_data]); rc=np.array([x[1] for x in cube_data])/mc**(4/3)
mb=np.array([x[0] for x in ball_data]); rb=np.array([x[1] for x in ball_data])/mb**(4/3)
ms=2*mb; rs=2**(2/3)*rb
fig,ax=plt.subplots(figsize=(7.8,4.6))
ax.semilogx(mc,rc,'o-',color='#1a73e8',label='立方体：射影方向版本')
ax.semilogx(mb,rb,'s-',color='#188038',label='球：射影方向版本')
ax.semilogx(ms,rs,'^-',color='#a81f9c',label='球：对径倍增球面点集版本')
ax.axhline(0.5951888450924668,color='#188038',ls='--',lw=1,label='球射影严格值 0.5951888451')
ax.axhline(0.9448033988195195,color='#a81f9c',ls='--',lw=1,label='球面严格值 0.9448033988')
ax.axhline(0.5886668702935754,color='#e8710a',ls=':',lw=1,label='立方体严格值 0.5886668703')
for mi,ri,Li in zip(ms,rs,[4,6,8,10,12,14,16,18,20]):
    if Li in (4,10,20): ax.annotate(f'L={Li}',(mi,ri),textcoords='offset points',xytext=(0,8),fontsize=8,ha='center')
ax.set_xlabel('射影方向数 r 或球面点数 m')
ax.set_ylabel('正交对数或单位距离数 / 点数^(4/3)')
ax.set_title('EHP 构造：射影方向与对径倍增球面点集版本')
ax.set_ylim(0.55,1.13); ax.grid(alpha=0.3); ax.legend(fontsize=7.5,ncol=2)
plt.tight_layout(); plt.savefig(os.path.join(OUT, 'fig_ehp.png'),dpi=200); plt.close()

# ---------- Fig 3: Lenz schematic ----------
fig=plt.figure(figsize=(9,4.2))
ax=fig.add_subplot(121,projection='3d')
t=np.linspace(0,2*np.pi,200); r=1/np.sqrt(2)
x=r*np.cos(t); y=r*np.sin(t); z=0*t
ax.plot(x,y,z,color='#1a73e8',lw=2)
ax.plot(0*t,x,y,color='#e8710a',lw=2)
# a few points and cross edges
k=6; idx=np.linspace(0,199,k).astype(int)
A=np.c_[x[idx],y[idx],z[idx]]; B=np.c_[0*x[idx],x[idx],y[idx]]
for a in A:
    for b in B:
        ax.plot([a[0],b[0]],[a[1],b[1]],[a[2],b[2]],color='0.75',lw=0.4)
ax.scatter(*A.T,color='#1a73e8',s=20); ax.scatter(*B.T,color='#e8710a',s=20)
ax.set_title('d=4：两个正交圆\n任意跨圆距离 = 1',fontsize=10)
ax.set_box_aspect((1,1,0.7)); ax.set_axis_off()

ax2=fig.add_subplot(122,projection='3d')
u=np.linspace(0,2*np.pi,40); v=np.linspace(0,np.pi,20)
U,V=np.meshgrid(u,v)
X=r*np.sin(V)*np.cos(U); Y=r*np.sin(V)*np.sin(U); Z=r*np.cos(V)
ax2.plot_surface(X,Y,Z,color='#e8710a',alpha=0.25,linewidth=0)
ax2.plot(x,y,z,color='#1a73e8',lw=2)
ax2.set_title('d=5：一个球面 + 一个正交圆\n球面内部贡献 Θ(n^{4/3})',fontsize=10)
ax2.set_box_aspect((1,1,0.7)); ax2.set_axis_off()
plt.tight_layout(); plt.savefig(os.path.join(OUT, 'fig_lenz.png'),dpi=200); plt.close()
print('done')

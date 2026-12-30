from pathlib import Path
import sys, math
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import cm
from matplotlib import font_manager
from mpl_toolkits.mplot3d import Axes3D  # noqa
sys.path.insert(0,str(Path(__file__).parent))
from helix import Case, fit, score, sample

OUT=Path(__file__).parents[1]/"assets/images"
OUT.mkdir(parents=True,exist_ok=True)
font_manager.fontManager.addfont("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc")
cnfont=font_manager.FontProperties(fname="/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc")
plt.rcParams.update({
    "font.family":"sans-serif",
    "font.sans-serif":[cnfont.get_name(),"DejaVu Sans"],
    "axes.unicode_minus":False,
    "figure.dpi":160,
    "savefig.dpi":220,
})

# Figure 1. Geometry and radius
c=Case(10,3,10,3,1)
t=np.linspace(0,3,1800)
p=c.exact(t)
fig=plt.figure(figsize=(7.1,4.5))
ax=fig.add_subplot(111,projection="3d")
ax.plot(p[:,0],p[:,1],p[:,2],lw=1.4,color="#1f77b4")
ax.scatter(p[::160,0],p[::160,1],p[::160,2],s=8,color="#d95f02")
ax.set_xlabel("x"); ax.set_ylabel("y"); ax.set_zlabel("z")
ax.set_title("圆锥螺旋的解析轨迹")
ax.view_init(elev=24,azim=-62)
fig.tight_layout()
fig.savefig(OUT/"conical-helix-geometry.png",bbox_inches="tight"); plt.close(fig)

# Figure 2. Prior nonuniform grid
c=Case(10,3,10,3,1)
nodes=c.grid()
m=c.magnitude(nodes[:-1])
h=np.diff(nodes)
fig,ax=plt.subplots(figsize=(7.2,3.8))
cent=(nodes[:-1]+nodes[1:])/2
ax.plot(cent,h,"o-",ms=3.5,lw=1.0,label="区间宽度 $h_i$")
ax.set_xlabel("转数 $t$")
ax.set_ylabel("参数步长")
ax2=ax.twinx()
ax2.plot(cent,m,"--",color="#d95f02",lw=1.0,label="$M_4(I_i)$")
ax2.set_ylabel("$M_4(I_i)$")
ax.set_title(f"先验非均匀分段（{len(h)} 段）")
lines=ax.get_lines()+ax2.get_lines()
ax.legend(lines,[x.get_label() for x in lines],loc="upper right",frameon=False)
fig.tight_layout()
fig.savefig(OUT/"prior-segmentation.png",bbox_inches="tight"); plt.close(fig)

# Figure 3. Counterexample
c=Case(1,245.5158302770365,2.9256093475052616,1.3426966611748554,13.2007251150374)
t=c.grid(); x=np.linspace(t[0],t[-1],8000)
curves=[("全单重",fit(c,t,()),"#555555"),
        ("只升重 $t_4$",fit(c,t,(4,)),"#1b9e77"),
        ("升重 $t_1,t_4$",fit(c,t,(1,4)),"#d95f02")]
fig,ax=plt.subplots(figsize=(7.2,4.1))
for name,b,col in curves:
    y=np.linalg.norm(b(x)-c.exact(x),axis=1)/c.eps
    ax.plot(x,y,color=col,lw=1.15,label=name)
    im=int(np.argmax(y))
    ax.scatter([x[im]],[y[im]],s=20,color=col,zorder=3)
ax.axhline(1,color="black",lw=.8,ls=":")
ax.set_xlabel("转数 $t$")
ax.set_ylabel("同参数误差 / 容差")
ax.set_title("增加一个二重节点后，最大误差可能上升")
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig(OUT/"counterexample-nonmonotone.png",bbox_inches="tight"); plt.close(fig)

# Figure 4. DP scores and selected nodes
c=Case(10,3,10,3,1)
t=c.grid(); b=fit(c,t,()); q=score(c,t,b); D=(1,3,4,6,8)
fig,ax=plt.subplots(figsize=(7.2,3.7))
x=np.arange(len(q))
ax.bar(x,q,color=["#d95f02" if i+1 in D else "#7570b3" for i in x],alpha=.88)
ax.axhline(.9,color="#222222",lw=1,ls="--",label="$\\tau=0.9$")
for j in D:
    ax.axvline(j-.5,color="#1b9e77",lw=.8,alpha=.65)
ax.set_xlabel("原始区间编号 $i$")
ax.set_ylabel("三点评分 $q_i$")
ax.set_title("风险评分与一次覆盖规划")
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig(OUT/"dp-risk-score.png",bbox_inches="tight"); plt.close(fig)


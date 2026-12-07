"""fig3_timecourse.py — 그림 3(시간 궤적). 07_timecourse.py 출력(scores_tc_joint.csv.gz, tc_bybin.csv)을 읽는다."""
import pandas as pd, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
U=""
o=pd.read_csv(U+"scores_tc_joint.csv.gz"); R=pd.read_csv(U+"tc_bybin.csv")
C={"none":"#008300","FOLFOX":"#2a78d6","FOLFIRI":"#eb6834"}; INK,INK2,GRID,BG="#0b0b0b","#52514e","#dddcd8","#fcfcfb"
plt.rcParams.update({"font.family":["Malgun Gothic","Noto Sans CJK KR","AppleGothic","DejaVu Sans"],"axes.unicode_minus":False,"font.size":9,"axes.edgecolor":INK2,"axes.linewidth":0.6,
 "xtick.color":INK2,"ytick.color":INK2,"text.color":INK,"axes.labelcolor":INK2,"axes.titlesize":10,"axes.titleweight":"bold",
 "axes.spines.top":False,"axes.spines.right":False,"figure.facecolor":BG,"axes.facecolor":BG,"hatch.color":BG})
fig,ax=plt.subplots(1,2,figsize=(13.5,4.8),gridspec_kw=dict(width_ratios=[1.15,1]))
tps=["8H","16H","LT","DH"]; tx={t:i for i,t in enumerate(tps)}
lab={"8H":"8h","16H":"16h","LT":"LT\n(약물 2주)","DH":"DH\n(휴약 5주)"}
# A
a=ax[0]
mets=[("C3_translation_diff","번역 관련","-"),("C3_p53_diff","p53 표적","--"),("C4_mitotic_diff","세포분열",":")]
sel=R[(R.bin=="4000-8000")&(R.enough)]
for m,nm,ls in mets:
    for stim in ["FOLFOX","FOLFIRI"]:
        for rep,mk in [("rep2","o"),("rep1","s")]:
            d=sel[(sel.stimulus==stim)&(sel.replicate==rep)].set_index("timepoint")
            pts=[(tx[t],d.loc[t,m]) for t in tps if t in d.index]
            xs=[p[0] for p in pts]; ys=[p[1] for p in pts]
            for k in range(len(xs)-1):
                if xs[k+1]-xs[k]==1: a.plot(xs[k:k+2],ys[k:k+2],color=C[stim],linestyle=ls,linewidth=1.3)
            a.plot(xs,ys,color=C[stim],linestyle="none",marker=mk,ms=5,markerfacecolor=C[stim] if rep=="rep2" else BG,markeredgewidth=1.1,zorder=3)
a.axhline(0,color=INK2,linewidth=0.8)
a.set_xticks(range(4)); a.set_xticklabels([lab[t] for t in tps])
a.set_ylabel("처리군 − 같은 시점 대조군 (점수 차)"); a.grid(axis="y",color=GRID,linewidth=0.6); a.set_axisbelow(True)
a.set_title("A. p53 표적은 8h부터 오르고, 번역은 LT에서 낮아진다",loc="left")
h=[Line2D([],[],color=INK2,linestyle=ls,label=nm) for _,nm,ls in mets]+[Line2D([],[],color=C["FOLFOX"],lw=3,label="FOLFOX"),Line2D([],[],color=C["FOLFIRI"],lw=3,label="FOLFIRI"),
   Line2D([],[],marker="o",color=INK2,ls="none",label="rep2"),Line2D([],[],marker="s",color=INK2,ls="none",markerfacecolor=BG,label="rep1")]
a.legend(handles=h,frameon=False,fontsize=7.5,ncol=3,loc="lower left")
a.text(0.99,0.03,"검출 유전자 4,000–8,000개 세포 · 16h rep2는 세포 부족으로 제외",transform=a.transAxes,ha="right",va="bottom",fontsize=7.5,color=INK2)
# B
b=ax[1]; T,M="js_C3_translation","js_C4_mitotic"
G=[("none","rep2"),("none","rep1"),("FOLFOX","rep2"),("FOLFOX","rep1"),("FOLFIRI","rep2"),("FOLFIRI","rep1")]
w=0.13; out=[]
for tp in tps:
    s=o[(o.timepoint==tp)&(o.n_genes_by_counts>=4000)&(o.n_genes_by_counts<8000)]
    ctrl={r:s[(s.stimulus=="none")&(s.replicate==r)] for r in ["rep1","rep2"]}
    for i,(st,rep) in enumerate(G):
        g=s[(s.stimulus==st)&(s.replicate==rep)]
        c=ctrl[rep] if len(ctrl[rep])>=30 else ctrl["rep2"]
        if len(g)<30 or len(c)<30: continue
        th,tm=c[T].quantile(.75),c[M].quantile(.25)
        v=100*((g[T]>=th)&(g[M]<=tm)).mean(); x=tx[tp]+(i-2.5)*w
        b.bar(x,v,w*0.9,color=C[st],hatch="////" if rep=="rep1" else None,linewidth=0)
        b.text(x,v+0.6,f"{v:.0f}",ha="center",fontsize=6.5,color=INK2)
        out.append((tp,st,rep,len(g),len(c),round(v,1)))
b.set_xticks(range(4)); b.set_xticklabels([lab[t] for t in tps]); b.set_ylabel("번역 상위 25% & 분열 하위 25% (%)")
b.grid(axis="y",color=GRID,linewidth=0.6); b.set_axisbelow(True); b.set_ylim(0,55)
b.set_title("B. 동시 충족 비율: LT에서 낮고 DH에서 높다",loc="left")
b.legend(handles=[Patch(color=C["none"],label="미처리"),Patch(color=C["FOLFOX"],label="FOLFOX"),Patch(color=C["FOLFIRI"],label="FOLFIRI"),
   Patch(facecolor=INK2,hatch="////",edgecolor=BG,label="rep1")],frameon=False,fontsize=7.5,loc="upper left")
b.text(0.99,0.90,"4,000–8,000개 세포 · 기준선은 같은 시점·같은 반복 대조군\n(LT·DH rep1은 rep2 대조군)",transform=b.transAxes,ha="right",va="top",fontsize=7.5,color=INK2)
plt.tight_layout(pad=1.3); plt.savefig("fig3_timecourse.png",dpi=190)
for r in out: print(r)

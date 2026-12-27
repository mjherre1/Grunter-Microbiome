"""Figures 1-6 . Usage: python figures.py <output folder> <destination folder>
Every plotted value is read from CSV files written by grunter_reanalysis.R (Fig. 1 uses the pruned host tree)."""
import csv,sys,os,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.path import Path; from matplotlib.lines import Line2D; from matplotlib.patches import Patch
D,O=sys.argv[1],sys.argv[2]; os.makedirs(O,exist_ok=True); rd=lambda f:list(csv.DictReader(open(os.path.join(D,f))))
plt.rcParams.update({'font.family':['Arial','Liberation Sans','DejaVu Sans'],'font.size':8,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'xtick.major.width':.7,'ytick.major.width':.7,'pdf.fonttype':42,'axes.edgecolor':'#333333','xtick.color':'#333333','ytick.color':'#333333'})
SP=['Kuhlia_rupestris','Hephaestus_carbo','Leiopotherapon_unicolor','Hephaestus_fuliginosus','Hephaestus_tulliensis','Scortum_parviceps']; sh=lambda s:s[0]+'. '+s.split('_')[1]
DIET=dict(zip(SP,['Carnivore']*3+['Omnivore']*2+['Herbivore'])); DC={'Carnivore':'#D1495B','Omnivore':'#9A6FB0','Herbivore':'#2F72A8'}; RG=['Foregut','Midgut','Hindgut']; RC={'Foregut':'#E3A535','Midgut':'#2A9D7F','Hindgut':'#3B4F8C'}
def save(f,n): f.savefig(f'{O}/{n}.png',dpi=300,facecolor='white'); f.savefig(f'{O}/{n}.pdf',facecolor='white'); plt.close(f)
def dl(o,**k): return o.legend(handles=[Line2D([],[],marker='o',ls='',ms=6.5,color=DC[d],label=d) for d in DC],frameon=False,handletextpad=.2,**k)
S=rd('fig_samples.csv')
# Fig 1 host tree (branch lengths from the pruned consensus tree)
f,ax=plt.subplots(figsize=(6.5,2.9)); f.subplots_adjust(.03,.17,.99,.97); H=46.09; y=dict(zip([SP[0],SP[1],SP[2],SP[3],SP[5],SP[4]],[5,4,3,2,1,0])); n5=20.21; nc=n5+6.22; nh=n5+15.41; ns=nh+1.54; yc=3.5; ys=.5; yh=1.25; yt=(yc+yh)/2; L=dict(color='#2b2b2b',lw=1.6,solid_capstyle='round')
def h(a,b,yy,t): ax.plot([a,b],[yy,yy],**L); ax.text((a+b)/2,yy+.1,t,ha='center',va='bottom',fontsize=7,color='#555555')
v=lambda x,a,b: ax.plot([x,x],[a,b],**L)
h(0,H,5,'46.09'); v(0,5,yt); h(0,n5,yt,'20.21'); v(n5,yc,yh); h(n5,nc,yc,'6.22'); v(nc,4,3); h(nc,H,4,'19.66'); h(nc,H,3,'19.66'); h(n5,nh,yh,'15.41'); v(nh,2,ys); h(nh,H,2,'10.46'); ax.plot([nh,ns],[ys,ys],**L); ax.text(nh-.35,ys,'1.54',ha='right',va='center',fontsize=7,color='#555555'); v(ns,1,0); h(ns,H,1,'8.93'); h(ns,H,0,'8.93')
for s,yy in y.items(): ax.plot(H+1.3,yy,'o',ms=8,color=DC[DIET[s]],mec='white',mew=.6); ax.text(H+2.7,yy,s.replace('_',' '),style='italic',va='center',fontsize=9.5)
ax.set_xlim(-.5,66); ax.set_ylim(-.5,5.55); ax.spines['left'].set_visible(False); ax.set_yticks([]); tk=[40,30,20,10,0]; ax.set_xticks([H-t for t in tk],tk); ax.spines['bottom'].set_bounds(0,H); ax.set_xlabel('Time before present (million years)',x=.35); dl(ax,loc='lower left',bbox_to_anchor=(0,-.02),title='Diet',alignment='left',fontsize=8); save(f,'Fig1')
# Fig 2 composition
t=np.arange(3)*2*np.pi/3+np.pi/2; A=np.c_[np.cos(t),np.sin(t)]; tri=lambda q:np.r_[q,q[:1]]; star=Path(np.r_[tri(A),tri(-A)],[1,2,2,79]*2)
MK=dict(zip(SP,[('^',1,38),('o',0,30),('D',1,26),('o',1,34),('s',1,30),(star,0,66)]))
f,axs=plt.subplots(1,2,figsize=(7,3.95),sharex=True,sharey=True); f.subplots_adjust(.08,.29,.99,.93,wspace=.12)
stat=['Gut region (within fish)\n$R^2$ = 0.040, $P$ < 0.001','Diet (among species)\n$R^2$ = 0.58, $P$ = 0.033']
for p,(ax,C,k) in enumerate(zip(axs,(RC,DC),('GutRegion','Diet'))):
    ax.axhline(0,color='#dddddd',lw=.6,zorder=0); ax.axvline(0,color='#dddddd',lw=.6,zorder=0)
    for r in S:
        m,fl,sz=MK[r['Species']]; c=C[r[k]]; ax.scatter(float(r['NMDS1']),float(r['NMDS2']),marker=m,s=sz,facecolor=c if fl else 'none',edgecolor='white' if fl else c,lw=.5 if fl else 1.05,alpha=.9,zorder=3)
    ax.margins(.07); ax.set_xlabel('NMDS1'); ax.set_title(['Gut region','Diet'][p],fontsize=9.5); ax.text(-.06,1.03,'AB'[p],transform=ax.transAxes,fontweight='bold',fontsize=12)
    ax.legend(handles=[Line2D([],[],marker='o',ls='',ms=6.5,color=C[d],label=d) for d in C],frameon=False,ncol=3,loc='upper center',bbox_to_anchor=(.5,-.15),handletextpad=.1,columnspacing=1.2)
yl=axs[0].get_ylim(); axs[0].set_ylim(yl[0]-.18*(yl[1]-yl[0]),yl[1])
for ax,s in zip(axs,stat): ax.text(.02,.02,s,transform=ax.transAxes,fontsize=7.5,color='#444444',va='bottom')
axs[1].text(.98,.02,'Stress = 0.19',transform=axs[1].transAxes,fontsize=7.5,color='#444444',ha='right'); axs[0].set_ylabel('NMDS2')
f.legend(handles=[Line2D([],[],marker=MK[s][0],ls='',ms=9 if MK[s][0] is star else 6,mfc='#444444' if MK[s][1] else 'none',mec='#444444',label=sh(s)) for s in SP],frameon=False,ncol=6,loc='lower center',bbox_to_anchor=(.53,.01),handletextpad=.2,columnspacing=1.3,prop=dict(style='italic',size=8)); save(f,'Fig2')
# Fig 3 taxa
f,axs=plt.subplots(2,3,figsize=(7,6.4),sharey=True,gridspec_kw=dict(wspace=.07,hspace=.13)); f.subplots_adjust(.085,.12,.76,.95)
P1={'Bacillota':'#E8B04A','Fusobacteriota':'#4F93C6','Actinomycetota':'#3BA384','Cyanobacteria':'#BACF63','Pseudomonadota':'#7B5EA7','Other':'#C9C9C9'}
G=rd('fig_genera.csv'); order=[]; [order.append(r['taxon']) for r in G if r['taxon'] not in order]; pal=['#E8B04A','#4F93C6','#3BA384','#BACF63','#7B5EA7','#CC5340','#E79AB8','#8FD0C4','#F2CB8C','#26437A']; P2=dict(zip([o for o in order if o!='Other'],pal)); P2['Other']='#C9C9C9'
lab=lambda n:n.replace('_',' ')
for r,(R,P,tt) in enumerate(((rd('fig_phyla.csv'),P1,'Phylum'),(G,P2,'Genus'))):
    V={(q['Species'],q['GutRegion'],q['taxon']):float(q['pct']) for q in R}
    for c,g in enumerate(RG):
        a=axs[r,c]; b=np.full(6,100.)
        for n in P: z=np.array([V[s,g,n] for s in SP]); b-=z; a.bar(range(6),z,bottom=b,color=P[n],width=.86,edgecolor='white',lw=.3)
        assert np.allclose(b,0,atol=1e-6); a.set_ylim(0,100); a.set_xlim(-.55,5.55); a.set_xticks(range(6),[sh(s) for s in SP] if r else ['']*6,rotation=45,ha='right',rotation_mode='anchor',style='italic',fontsize=7)
        if not r: a.set_title(g,fontweight='bold',fontsize=9)
    axs[r,0].set_ylabel('Mean relative abundance (%)'); axs[r,0].text(-.3,1.02,'AB'[r],transform=axs[r,0].transAxes,fontweight='bold',fontsize=12)
    leg=axs[r,2].legend(handles=[Patch(color=P[n],label=lab(n)) for n in P],frameon=False,loc='upper left',bbox_to_anchor=(1.03,1),title=tt,alignment='left',fontsize=7,title_fontproperties=dict(weight='bold',size=8),handlelength=1.1,labelspacing=.45)
save(f,'Fig3')
# Fig 5 alpha diversity, samples of the same fish joined
f,axs=plt.subplots(2,6,figsize=(7,4.9),sharey='row',gridspec_kw=dict(wspace=.08,hspace=.14)); f.subplots_adjust(.08,.12,.995,.89)
for r,(k,lb) in enumerate((('shannon','Shannon index'),('chao1','Chao1 richness'))):
    for c,s in enumerate(SP):
        a=axs[r,c]; col=DC[DIET[s]]; F={}
        for q in S:
            if q['Species']==s: F.setdefault(q['fish'],{})[q['GutRegion']]=float(q[k])
        Y=np.array([[F[i][g] for g in RG] for i in F]); assert Y.shape[1]==3
        for z in Y: a.plot(range(3),z,color=col,lw=.9,alpha=.45,marker='o',ms=4,mec='white',mew=.4)
        a.plot(range(3),Y.mean(0),color=col,lw=0,marker='_',ms=17,mew=2.6,zorder=5); a.yaxis.grid(True,color='#ececec',lw=.6); a.set_axisbelow(True); a.set_xlim(-.55,2.55); a.set_xticks(range(3),RG if r else ['']*3,rotation=45,ha='right',rotation_mode='anchor')
        if c: a.spines['left'].set_visible(False); a.tick_params(axis='y',length=0)
        if not r: a.set_title(sh(s)+f'\n',style='italic',fontsize=9,pad=-4); a.text(.5,1.015,f'n = {len(Y)} fish',transform=a.transAxes,ha='center',fontsize=7,color='#555555')
    axs[r,0].set_ylabel(lb,fontsize=9); axs[r,0].text(-.45,1.02,'AB'[r],transform=axs[r,0].transAxes,fontweight='bold',fontsize=12)
axs[1,0].set_ylim(0,610); dl(f,loc='upper center',ncol=3,bbox_to_anchor=(.53,1.01),fontsize=8.5); save(f,'Fig5')
# Fig 4 genera that changed along the gut
f,a=plt.subplots(figsize=(6.5,3.6)); f.subplots_adjust(.27,.13,.985,.93); g=sorted(rd('fig_genus_change.csv'),key=lambda r:float(r['mean']))
for i,r in enumerate(g):
    m,lo,hi=(float(r[k]) for k in('mean','lo','hi')); c='#2E6F95' if m>0 else '#B5653A'; a.plot([lo,hi],[i,i],color=c,lw=1.6); a.plot(m,i,'o',color=c,ms=5.5)
a.axvline(0,color='#888888',lw=.8,ls='--'); a.set_yticks(range(len(g)),[lab(r['genus']) for r in g],fontsize=7.5)
for t_,r in zip(a.get_yticklabels(),g): t_.set_style('normal' if '(f)' in r['genus'] or r['genus']=='TM7a' else 'italic')
a.set_xlabel('Foregut to hindgut change in CLR abundance (mean and 95% CI, 26 fish)'); a.xaxis.grid(True,color='#eeeeee',lw=.6); a.set_axisbelow(True); a.text(0,1.02,'Lower in hindgut',transform=a.transAxes,fontsize=8,color='#B5653A'); a.text(1,1.02,'Higher in hindgut',transform=a.transAxes,ha='right',fontsize=8,color='#2E6F95'); save(f,'Fig4')
# Fig 6 change in each fish
f,bx=plt.subplots(1,2,figsize=(7,3.3)); f.subplots_adjust(.085,.24,.99,.86,wspace=.27)
C=rd('fig_fish_change.csv'); rng=np.random.default_rng(2)
for k,(col_,l) in enumerate((('ceto_change','Change in $\\it{Cetobacterium}$ (% of reads)'),('chao1_change','Change in Chao1 richness (ASVs)'))):
    b=bx[k]; b.axhline(0,color='#888888',lw=.8,ls='--')
    for i,s in enumerate(SP):
        z=np.array([float(r[col_]) for r in C if r['Species']==s]); j=np.linspace(-.2,.2,len(z)); rng.shuffle(j); c=DC[DIET[s]]; b.plot([i-.3,i+.3],[z.mean()]*2,color=c,lw=2.4); b.scatter(i+j,z,s=22,color=c,alpha=.75,edgecolor='white',lw=.5,zorder=4)
    b.set_xticks(range(6),[sh(s) for s in SP],rotation=35,ha='right',rotation_mode='anchor',style='italic'); b.set_ylabel(l); b.yaxis.grid(True,color='#eeeeee',lw=.6); b.set_axisbelow(True); b.text(-.17,1.03,'AB'[k],transform=b.transAxes,fontweight='bold',fontsize=12)
dl(f,loc='upper center',ncol=3,bbox_to_anchor=(.53,1.0),fontsize=8.5); save(f,'Fig6')

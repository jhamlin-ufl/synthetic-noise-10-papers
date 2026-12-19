"""Figures: APL 2021 (Co-Fe nanoelements) (noise = derivative of Origin random numbers) and J Mater Sci 2019 Figs. 2, 3(b)."""
import sys; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parent)); import new_papers_std as T; from new_papers_std import *
def xw(c): return (8.5,13.469,80.3,-({0:246.65,1:196.42,2:146.19,3:95.96}[c])) if c<4 else (13.5,15.377,187.95,-({4:246.65,5:196.42,6:146.19,7:95.96}[c]))
NAME={0:'D = 15',1:'D = 10',2:'D = 5',3:'D = 0',4:'τ = 50 ms',5:'τ = 10 ms',6:'τ = 2 ms',7:'τ = 0'}; COL={0:'#7a0000',1:'#e00000',2:'#ee9105',3:'#80800a',4:'#800080',5:'#139cb9',6:'#00b400',7:'#80800a'}
def load(c):
    d=np.load(W+f'p71_{c}.npz'); H0,sc,x0,y0=xw(c)
    if c==3: k=2099; pos=np.r_[d['pa'][:k],d['pb'][k-1900:]]; a=np.r_[np.full(k,d['a']),np.full(len(pos)-k,d['b'])]
    else: pos,a=d['pos'],np.full(len(d['pos']),float(d['a']))
    return H0+(d['x']-x0)/sc,(d['y']-y0)/19.34,pos,a/19.34
V_=np.r_[0,S[2:]-S[:-2],0]
dL=lambda H,c,w:-8*(H-c)/w*(1+(2*(H-c)/w)**2)**-2
def crop():
    im=page('p17',3,(50,52,312,302)); fig,ax=plt.subplots(1,2,figsize=(FW,3.5),gridspec_kw=dict(wspace=.12,width_ratios=[1,1.02])); show(ax[0],im,'(a) published Fig. 2'); z=ax[1]; z.axis('off'); z.set_title('(b) curves read from the figure',loc='left')
    for c in range(8):
        H,y,_,_=load(c); q=z.inset_axes([0 if c<4 else .505,.08+.23*(c%4),.495,.215]); q.plot(H,y,c=COL[c],lw=.7); q.set_xlim((8.5,16.5) if c<4 else (13.5,20.5)); q.set_ylim(-1.3,1.3); q.set_yticks([]); q.text(.03,.78,NAME[c],transform=q.transAxes,fontsize=7); [v.set_visible(True) for v in q.spines.values()]; q.set_xticks([10,12,14,16] if c<4 else [14,16,18,20]); 
        if c%4: q.set_xticklabels([])
    z.text(.5,-.06,'magnetic field (kOe)',transform=z.transAxes,ha='center',fontsize=9); save(fig,'c_aplm2021')
def ev():
    T.S=V_; T.LAB='derivative of Origin random numbers'; H,y,pos,a=load(0); H=8.5+.002*(pos-pos[0]); keep=np.abs(h(np.r_[y]))>-1; k=np.ones(len(y),bool)
    i=int(np.searchsorted(H,8.95)); std('p_aplm2021',[],0,H,y,[pos],slice(i,i+46),'magnetic field (kOe)','signal',200000,keep=k)
    B=[(NAME[c],load(c)) for c in (3,2,1,0,7,6,5,4)]; it=[]
    for n,(H,y,pos,a) in B:
        s=slice(0,2000) if n=='D = 0' else slice(0,len(y)); r=[]; g=np.flatnonzero(np.diff(pos[s])!=1); e=np.r_[0,g+1,len(pos[s])]; j=int(np.argmax([v if e[q]>150 else 0 for q,v in enumerate(np.diff(e))])); q=slice(e[j],e[j+1]); it.append((n+(' (low field)' if n=='D = 0' else ''),y[q],[pos[q]]))
    boxes('all_aplm2021',it,4); T.S=S; T.LAB=None
def peaks():
    fig,ax=plt.subplots(3,1,figsize=(FW,6.9),gridspec_kw=dict(hspace=.75,height_ratios=[1,1.25,1.1])); H,y,pos,a=load(2); q=y-a*V_[pos]; F=np.load(W+'p71fit_2.npz'); p=F['p']; f=lambda t:p[0]+p[1]*(t-8.5)+sum(p[2+3*k]*dL(t,p[3+3*k],p[4+3*k]) for k in range((len(p)-2)//3))
    n_=a*V_[pos]; ax[1].remove(); gs=ax[1].get_gridspec(); sub=gs[1].subgridspec(1,2,wspace=.28); zb=fig.add_subplot(sub[0]); zc=fig.add_subplot(sub[1])
    z=ax[0]; z.plot(H,y,'.',ms=1.6,c='k'); z.set_title('(a) as published: ion dose D = 5 pC/µm²',loc='left'); z.set_xlim(8.5,16.5); z.set_ylim(-1.2,1.2)
    for lo,hi,L in ((9.0,9.2,'b'),(12.1,12.4,'c')): z.add_patch(plt.Rectangle((lo,-.15),hi-lo,.3,fill=False,ec='C3',lw=.9)); z.text((lo+hi)/2,.2,L,color='C3',ha='center',fontsize=9)
    z=zb; m=(H>9.0)&(H<9.2); c0=np.median(q[m]); z.plot(H[m],y[m],'.',ms=3,c='k'); z.plot(H[m],n_[m]+c0,c='C3',lw=.8); z.plot(H[m],q[m]-.07,'.',ms=3,c='C0')
    z.text(9.003,.032,'as published (black) and derivative of\nOrigin random numbers (red)',fontsize=7,va='bottom'); z.text(9.003,-.055,'after subtraction',fontsize=7,color='C0',va='bottom'); z.set_xlim(9.0,9.2); z.set_ylim(-.1,.07); z.set_title('(b) enlargement of box b',loc='left')
    z=zc; m=(H>12.1)&(H<12.4); t=np.linspace(12.1,12.4,400); o=.25; z.plot(H[m],y[m],'.',ms=3,c='.45'); z.plot(t,f(t),c='C1',lw=1); z.plot(H[m],q[m]-o,'.',ms=3,c='C0'); z.plot(t,f(t)-o,c='C1',lw=1)
    z.text(12.103,.13,'as published',fontsize=7,color='.35'); z.text(12.103,.13-o,'after subtraction',fontsize=7,color='C0'); z.text(12.4,-.1,'formula',fontsize=7,color='C1',ha='right'); z.set_xlim(12.1,12.4); z.set_ylim(-.36,.2); z.set_title('(c) enlargement of box c',loc='left')
    for z in (ax[0],zb,zc): z.set_xlabel('magnetic field (kOe)')
    for z in (ax[0],zb): z.set_ylabel('signal (a.u.)')
    z=ax[2]
    for c,l,mk,co in ((2,'D = 5','o','C1'),(1,'D = 10','s','C3'),(0,'D = 15','^','C0')):
        p=np.load(W+f'p71fit_{c}.npz')['p']; o=np.argsort(-p[3::3])[:7]; A=p[2::3][o]*p[4::3][o]; z.plot(np.arange(1,8),A/A[0],mk,ms={'o':9,'s':6,'^':3.5}[mk],mfc='none' if mk!='^' else co,c=co,label=l)
    z.set_yscale('log'); z.set_yticks([.06,.1,.15,.2,.3,.45,1]); z.set_yticklabels(['0.06','0.10','0.15','0.20','0.30','0.45','1']); z.minorticks_off(); z.grid(axis='y',lw=.4); z.set_xlabel('peak number n'); z.set_ylabel('height relative\nto the main peak'); z.legend(frameon=False); z.set_title('(d) fitted peak heights in three spectra',loc='left'); save(fig,'q_aplm2021')
def jms2():
    it=[]; pr='P103_2019_last@p03m'; q_={}
    for n,l,p in (('#23','Fig. 2, 90°',2972),('#18','Fig. 2, H = 0',1726),('#126','Fig. 3(b), 90°',2213)): x,y=get(pr+n); it.append((l,y,[p-1+np.arange(len(y))])); q_[l]=(x,y)
    x,y=q_['Fig. 2, 90°']; x=87.5+(x-86)/(x.max()-86)*5.6; std('p2_jms2019',[],0,x,y,[2971+np.arange(len(y))],slice(0,57),'temperature','dρ/dT',50000,ticks=False); boxes('all2_jms2019',[it[0],it[2]],2,60)   # 90 deg curves only; James Dec 18
if __name__=='__main__':
    for f_ in (crop,ev,peaks,jms2): print('==',f_.__name__); f_()

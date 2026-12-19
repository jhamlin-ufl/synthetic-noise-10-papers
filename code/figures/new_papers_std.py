"""Standard four-panel evidence figure (published / zoom / subtraction / sliding test) for JSNM 2015, Nat Commun 2018, J Mater Sci 2019, pss RRL 2023; affected-curve boxes.
Handles every-k-th-number curves and missing rows. Run after new_papers.py."""
import sys; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parent)); from new_papers import *; import new_papers as N4; from matplotlib.patches import Circle; from scipy.signal import fftconvolve; from scipy.ndimage import gaussian_filter
LAB=None
def slide(y,off,a,P,keep=None):
    """scatter of y - a*S[p+off] (7-point residual) for p=0..P-1, over rows whose 7-point window has no missing row; relative to scatter of y"""
    off=np.asarray(off); n=len(y); g=int(np.median(np.diff(off))); ok=np.array([np.all(np.diff(off[i:i+7])==g) for i in range(n-6)]); ok&=True if keep is None else keep[3:-3]; e=h(y)[ok]; ce=off[3:-3][ok]; rs=sum(K7[j]*S[(j)*g:len(S)-(6-j)*g] for j in range(7))  # rs[q] centred on S[q+3g]
    ce=ce-3*g; L=ce.max()+1; w=np.zeros(L); we=np.zeros(L); w[ce]=1; we[ce]=e-e.mean(); rs=rs[:P+L]; n_=len(e)
    f=lambda v,k:fftconvolve(v,k[::-1],mode='valid')[:P]/n_
    m=f(rs,w); v=f(rs*rs,w)-m*m; c=f(rs,we); return np.sqrt(np.maximum(e.var()+a*a*v-2*a*c,0))/e.std(),n_
def fitoff(y,offs):
    e=h(y); X=np.c_[tuple(h(S[o_]) for o_ in offs)]; w=np.ones(len(e),bool)
    for _ in range(5): q=np.linalg.lstsq(X[w],e[w],rcond=None)[0]; r=e-X@q; w=np.abs(r)<4*1.4826*np.median(np.abs(r))+1e-9
    return q,np.corrcoef(X@q,e)[0,1]
def std(name,curves,rep,x,y,offs,win,xl,yl,P,ticks=True,unit=1000,extra='',sty='-',keep=None):
    """offs: list of absolute 0-based index arrays into S (one per stretch); offs[0] is the one that is slid, the others are subtracted first"""
    q,r=fitoff(y,offs); sub=[k*S[o_] for k,o_ in zip(q,offs)]; y1=y-sum(sub[1:]) if len(sub)>1 else y; p0=int(offs[0][0]); sc,n_=slide(y1,offs[0]-p0,q[0],P,keep); oth=np.delete(sc,np.arange(max(0,p0-30),p0+31)); print(name,'r %.4f'%r,'size',np.round(q,4),'slide at match %.3f, lowest elsewhere %.3f, rows used %d'%(sc[p0],oth.min(),n_),'argmin',int(sc.argmin())+1,'expected',p0+1)
    fig=plt.figure(figsize=(FW,4.9)); gs=fig.add_gridspec(2,2,hspace=.5,wspace=.3); ax=[fig.add_subplot(gs[i//2,i%2]) for i in range(4)]
    for i,(cx,cy,c) in enumerate(curves): ax[0].plot(cx,cy,sty,lw=.6,ms=1.5,c=c)
    ax[0].plot(x,y,sty,lw=.9,ms=1.8,c='C0',zorder=3); xw,yw=x[win],y[win]; pad=.15*np.ptp(yw)
    ax[0].set_title('(a) as published',loc='left'); ax[1].plot(xw,yw,'o-',ms=2.8,lw=.6,c='C0'); ax[1].set_title('(b) zoom on the box',loc='left'); zoombox(ax[0],ax[1],xw.min(),xw.max(),yw.min()-pad,yw.max()+pad); ax[1].set_yticks([]); ax[0].set_yticks([]); ax[0].spines['left'].set_visible(False); ax[0].set_ylabel(yl)
    st=sum(sub); st=st-.5*sum(q); g=int(np.median(np.diff(offs[0]))); lab='Origin random numbers' if len(offs)==1 else 'Origin random numbers (sum of two)'; lab=LAB or lab
    decomp(ax[2],xw,yw,st[win],(y-st)[win],lab); ax[2].set_title('(c) what is subtracted',loc='left')
    for z in ax[:3]:
        z.set_xlabel(xl)
        if not ticks: z.set_xticks([])
    z=ax[3]; z.plot(np.arange(P)/1000,sc,lw=.4,c='.35',rasterized=P>60000); z.axhline(1,ls='--',c='k',lw=.8); z.set_xlim(0,P/1000); z.set_ylim(0,max(1.7,np.percentile(sc,99.5)*1.08)); f=p0/P; z.annotate(f'from value {p0+1:,}',xy=(p0/1000,sc[p0]),xytext=((f+.14 if f<.5 else f-.45)*P/1000,.12),fontsize=8.5,arrowprops=dict(arrowstyle='->',lw=.8)); z.set_xlabel('first value subtracted (thousands)'); z.set_ylabel('scatter (relative)'); z.set_title('(d) sliding test'+extra,loc='left'); save(fig,name); return r
def boxes(name,items,ncol,win=45):
    """items: (label, y, offs). Black: noise of the published points. Red: Origin numbers."""
    nr=-(-len(items)//ncol); fig,ax=plt.subplots(nr,ncol,figsize=(FW,1.05*nr+.2),squeeze=False,gridspec_kw=dict(hspace=.35,wspace=.1))
    for z in ax.flat: z.axis('off')
    for z,(l,y,offs) in zip(ax.flat,items):
        q,r=fitoff(y,offs); e=h(y); m=np.c_[tuple(h(S[o_]) for o_ in offs)]@q; W=min(win,len(e)); s=max(range(len(e)-W+1),key=lambda s:np.corrcoef(e[s:s+W],m[s:s+W])[0,1]); print('  ',l,'rows',len(y),'r %.3f'%r,'best section %.3f'%np.corrcoef(e[s:s+W],m[s:s+W])[0,1],np.round(q,4)); z.plot(m[s:s+W],c='C3',lw=1); z.plot(e[s:s+W],'o',c='k',ms=2); z.set_title(l,fontsize=7.5,pad=2)
    save(fig,name)
def jsnm():
    AP=dict(zip(range(11),((25314,),(26709,25307),(28805,25300),(29500,25294),(21769,),(21044,),(20330,),(18227,),(15423,),(11918,),(8414,)))); B=[]; C_=[]
    for T in range(11):
        a=np.load(W+f'js_{T}T.npy'); x,y=a[:,0],a[:,1]; best=None   # phase and missing rows from this paper's own x positions
        step=np.median(np.diff(x)); row=np.round((x-x[0])/step).astype(int) if np.abs((x-x[0])/step-np.round((x-x[0])/step)).max()<.3 else np.arange(len(x))
        for R_ in (row,np.arange(len(x))):
            for d in range(-14,15):
                offs=[p-1+d+7*R_ for p in AP[T]]
                if min(o_.min() for o_ in offs)<0: continue
                q,r=fitoff(y,offs)
                if best is None or r>best[0]: best=(r,d,offs)
        print(T,'T r %.3f shift %d'%best[:2],'missing rows',int((np.diff(best[2][0])!=7).sum())); B.append((f'{T} T',y,best[2])); C_.append((x,y,plt.cm.viridis(T/10*.85)))
    x,y,_=C_[0]; k=int(np.argmax(y)); C_=C_[1:]+C_[:1]; print(std('p_jsnm2015',C_,0,x,y,B[0][2],slice(max(0,k-4),k+16),'temperature','resistance',50000,ticks=False)); boxes('all_jsnm2015',B[:4],4)   # only the clearest curves (0-3 T); James Dec 18
    for l,y_,of in B:
        o1=[of[0]]+of[1:]; q,r=fitoff(y_,of); y1=y_-sum(k_*S[o_] for k_,o_ in zip(q[1:],of[1:])); p0=of[0][0]; sc,n_=slide(y1,of[0]-p0,q[0],50000); oth=np.delete(sc,np.arange(max(0,p0-30),p0+31)); print('   slide',l,'match %.3f lowest elsewhere %.3f'%(sc[p0],oth.min()),'best at',int(sc.argmin())+1,'expected',p0+1)
    im=page('jsnm',4,(315,215,545,378)); fig,ax=plt.subplots(1,2,figsize=(FW,2.7),gridspec_kw=dict(wspace=.1,width_ratios=[1.2,1])); show(ax[0],im,'(a) JSNM 2015, Fig. 4(b)'); z=ax[1]
    for T in range(11): d=np.load(W+f'js_{T}T.npy'); z.plot(d[:,2],d[:,3],'.',c='C1',ms=5,label='APL 2014, every seventh point' if T==0 else None); z.plot(d[:,0],d[:,1],'.',c='k',ms=1.6,label='JSNM 2015' if T==0 else None)
    z.set_xticks([]); z.set_yticks([]); z.set_xlabel('temperature'); z.set_ylabel('resistance'); z.set_ylim(z.get_ylim()[0],z.get_ylim()[1]+.28*np.ptp(z.get_ylim())); z.legend(frameon=False,fontsize=7.5,loc='upper right',markerscale=1.5); z.set_title('(b) points of both papers',loc='left'); save(fig,'c_jsnm2015')
def nc():
    a_=h(S[192192:192192+4*2496:4]); b_=h(S[:1060000:4]); c_=fftconvolve(b_-b_.mean(),(a_-a_.mean())[::-1],mode='valid')/len(a_)/a_.std()/b_.std(); k_=np.argsort(-np.abs(c_))[:6]; print('generator self-correlation at',[(int(4*q+1),round(float(c_[q]),2)) for q in k_])
    i=37; t,y,c,b=D[f'p03l#{i}']; p,g=ST[i]; f=f0(t); off=p-1+g*np.round(t*2495).astype(int); v=y  # noise size falls along the spectrum: test the part 21-29 GHz with no peak, and zoom inside it
    s=slice(0,2496); q=np.arange(1090,1140); P=1060000; std('p2_nc2018',[],0,f,y,[off],slice(1200,1245),'frequency (GHz)','power',P)
def jms():
    sx=lambda x:(x-92.72)/46.03; sy=lambda y:(y+184.71)/36.15; V=(('#17','90°',(3155,3074)),('#2','H = 0',(1313,2487)),('#7','0°',(985,)),('#10','15°',(657,1))); C_=[];B=[]
    for k,(n,l,pp) in enumerate(V): x,y=get('P103_2019_last@p04m'+n); C_.append((sx(x),sy(y),('C0','.2','C1','C2')[k])); B.append((l,sy(y),[p-1+np.arange(len(y)) for p in pp]))
    x,y,_=C_[0]; std('p_jms2019',C_,0,x,y,B[0][2],slice(0,28),r'$(T-T_{c0})/(T_c-T_{c0})$','scaled conductivity',50000,extra=', first stretch'); boxes('all_jms2019',[B[0],B[3]],2,75)   # 90 and 15 deg only; James Dec 18
def pss():
    C=np.load(W+'pss_clean.npz'); v,g,pos=C['v'],C['g'],C['pos']; std('p_pss2023',[],0,v[v<88],g[v<88],[pos[v<88]-1],slice(20,60),r'voltage ($\mu$V)','$dI/dV$',50000,keep=np.min(np.abs(v[v<88][:,None]-14*np.arange(1,7)),axis=1)>2.5)
def fig4():   # both rows as points
    N=np.load(W+'nc4parts.npz'); KY=[str(k) for k in N['keys']]; SA=N['starts']; fig,ax=plt.subplots(2,2,figsize=(FW,4.8),gridspec_kw=dict(hspace=.35,wspace=.12)); col={'(0.0':'C0','(1.0,_0.5':'C1','(1.0,_0.0':'C3'}
    for k,(p,g,r) in zip(KY,SA):
        x,y=N[k]; a=x[0]<300; f=9.9+(x-186.96)/(302.08-186.96)*.3 if a else 19.7+(x-324.94)/(445.83-324.94)*.4; v=(y+178.64)/(178.64-65.33)*2; u=S[int(p)-1:int(p)-1+len(x)]; s=np.polyfit(h(u),h(v),1)[0]; cc=[v_ for q_,v_ in col.items() if q_ in k.split('_part')[0]][0]; j=0 if a else 1; T_={'C3':'3.6 K','C1':'3 K','C0':'1.8 K'}[cc]; ax[0,j].plot(f,v,'o',ms=1.8,mew=0,c=cc,label=T_); ax[1,j].plot(f,v-s*u,'o',ms=1.8,mew=0,c=cc)
    for j in (0,1): ax[0,j].set_title('(%s) as published'%'ab'[j],loc='left'); ax[1,j].set_title('(%s) after subtraction'%'cd'[j],loc='left'); ax[1,j].set_xlabel('frequency (GHz)'); ax[0,j].legend(frameon=False,fontsize=7.5,markerscale=3); [ax[q,j].set_ylim(-.1,2.15) for q in (0,1)]
    for q in (0,1): ax[q,0].set_ylabel('power (a.u.)'); ax[q,1].set_yticklabels([])
    save(fig,'l_nc2018')
if __name__=='__main__':
    for f_ in (jsnm,nc,jms,pss,fig4): print('==',f_.__name__); f_()

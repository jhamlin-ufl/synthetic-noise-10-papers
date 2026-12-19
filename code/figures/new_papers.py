"""Report figures for JSNM 2015, Nat Commun 2018, J Mater Sci 2019, pss RRL 2023, and the shared stretch of Fig. 7 (f7_four).
Inputs: data/figure_inputs/new_papers/ (curves as read and cleaned, positions, fit results) and data/published_panels/."""
import sys,json,csv,numpy as np; from pathlib import Path; sys.path.insert(0,str(Path(__file__).resolve().parent))
from report_style import *; from origin_random import uniform; from PIL import Image; from scipy.optimize import least_squares
S=uniform(1100000); K7=np.array([2,-3,-6,14,-6,-3,2.])/21; h=lambda v:np.convolve(v,K7,'valid'); PD=str(DATA/'papers')+'/'; W=str(DATA/'figure_inputs'/'new_papers')+'/'
PANEL=dict(nc18='nc2018',jms='jms2019',pss='pss2023',jsnm='jsnm2015',p17='apl2021')
def page(k,p,box,dpi=300,out=None):
    """The published figure, cropped from page p of the article (data/published_panels)."""
    return Image.open(DATA/'published_panels'/(PANEL[k]+'.png')).convert('RGB')
def show(a,im,t): a.imshow(im,interpolation='lanczos'); a.axis('off'); a.set_title(t,loc='left')
rd=lambda f:np.genfromtxt(PD+f,delimiter=',',skip_header=1)[:,:2]
Z=np.load(W+'jms_curves.npz')
def get(n): k=n.split('@')[1]; x,y=Z['x|'+k],Z['y|'+k]; return (x[::-1],y[::-1]) if x[0]>x[-1] else (x,y)
# ---- five papers, one stretch
def five():
    import xlrd
    a,b=988,1029; C=[]
    def seg(y,p,sg=1,other=()):
        y=y.astype(float).copy()
        q=np.r_[np.full(3,np.nan),h(y),np.full(3,np.nan)]; i=np.arange(a,b+1)-p; return sg*q[i]
    y=rd('2018_pssRRL_13_1800223/fig2_line_035.csv')[:,1]; w=[np.linalg.lstsq(np.c_[h(S[779:779+len(v)]),h(S[1503:1503+len(v)])],h(v),rcond=None) for v in (y,y[::-1])]; c=[seg(v-q[0][1]*S[1503:1503+len(v)],780) for v,q in zip((y,y[::-1]),w)]; R=h(S[a-4:b+3]); r=[np.corrcoef(v,R)[0,1] for v in c]; k=int(np.argmax(np.abs(r))); C.append(('pss RRL 2018, Fig. 2(e)\n(second stretch removed)',np.sign(r[k])*c[k]))
    A,B=[rd(f'2019_ACSAMI_11_17654/fig2_{s}_1.85_kOe.csv')[:,1] for s in ('plain','groove35nm')]; C.append(('ACS AMI 2019, Fig. 2\n(plain minus groove)',seg(A-B,885)))
    x,y=get('P103_2019_last@p04m#7'); C.append(('J Mater Sci 2019, Fig. 4',seg(y,985)))
    s=xlrd.open_workbook(str(DATA/'deposited'/'41467_2020_16987_MOESM3_ESM.xls')).sheet_by_name('Figure 7'); T=np.array([s.cell_value(r,4) for r in range(4,290)],float); C.append(('Nat Commun 2020, Fig. 7(c)\n(temperature column)',seg(T,803)))
    fig,ax=plt.subplots(5,1,figsize=(FW,5.4),sharex=True,gridspec_kw=dict(hspace=.12)); u=np.arange(a,b+1); R=h(S[a-4:b+3]); 
    for z,(t,e) in zip(ax,[('Origin random numbers',R)]+C):
        e=(e-e.mean())/e.std(); r=np.corrcoef(e,R)[0,1]; z.plot(u,(R-R.mean())/R.std(),c='C3',lw=1.2,alpha=1 if t.startswith('Origin') else .35)
        if not t.startswith('Origin'): z.plot(u,e,'o-',c='k',ms=2.6,lw=.8); print(t.replace('\n',' '),'r %.4f'%r)
        z.set_yticks([]); z.spines['left'].set_visible(False); z.spines['bottom'].set_visible(z is ax[-1]); z.tick_params(bottom=z is ax[-1]); z.set_ylabel(t,rotation=0,ha='right',va='center',fontsize=8.5)
    ax[-1].set_xlabel("position in Origin's random-number sequence"); ax[-1].set_xlim(a-.5,b+.5); save(fig,'f7_four')
# ---- Nat Commun 2018
vel=[0,5,20,50,75,100,120,150]; TT=['1.8 K, 3.15 T','1.8 K, 4.2 T','3.0 K, 3.15 T','3.0 K, 4.2 T','3.6 K, 3.15 T']
D=dict(np.load(W+'nc18_clean.npz')); ST={int(l.split('\t')[0][5:]):(int(l.split('\t')[2]),int(l.split('\t')[3])) for l in open(W+'stride.tsv')}; f0=lambda t:.1+49.9*t; Lz=lambda f,a,c,w:a/(1+(2*(f-c)/w)**2)
def nc18():
    im=page('nc18',3,(84,350,515,655),out=None)
    fig,a=plt.subplots(figsize=(FW,4.7)); show(a,im,''); save(fig,'c_nc2018')
    i=37; t,y,c,b=D[f'p03l#{i}']; f=f0(t); p,g=ST[i]; u=S[p-1:p-1+g*len(t):g]; P=[(1.0,10,.3),(.55,20,.4),(.3,30,.6),(.22,40,.8)]; ev=y-c
    base=np.median((c-sum(Lz(f,*q) for q in P))[np.abs(f-25)<3]); fig,ax=plt.subplots(4,1,figsize=(FW,8),gridspec_kw=dict(hspace=.6))
    for a_,v,t_ in ((ax[0],y,'(a) as published: 3.6 K, 3.15 T, 100 m/s'),(ax[1],c,'(b) after subtracting Origin random numbers')): a_.plot(f,v,c='k',lw=.6); a_.set_xlim(0,50); a_.set_ylim(-.15,1.15); a_.set_title(t_,loc='left'); a_.set_ylabel('power (a.u.)'); a_.set_xlabel('frequency (GHz)')
    m=(f>18.6)&(f<21.4); z=ax[2]; z.plot(f[m],y[m],'o',ms=2.5,c='.6',label='as published'); z.plot(f[m],c[m],'o',ms=3,c='C0',label='after subtracting Origin random numbers'); ff=np.linspace(18.6,21.4,800); z.plot(ff,base+sum(Lz(ff,*q) for q in P),c='C1',lw=1.2,label='formula: 20 GHz, height 0.55, width 0.4 GHz'); z.legend(frameon=False,fontsize=7.5,loc='upper left',bbox_to_anchor=(0,1.02)); z.set_ylim(-.1,1.45); z.set_xlim(18.6,21.4); z.set_title('(c) the peak at 20 GHz',loc='left'); z.set_ylabel('power (a.u.)'); z.set_xlabel('frequency (GHz)')
    i=32; t,y,c,b=D[f'p03l#{i}']; f=f0(t); p,g=ST[i]; u=S[p-1:p-1+len(t)]; m=slice(1200,1290); z=ax[3]; z.plot(f[m],y[m],'o',ms=3.5,c='k',label='3.6 K, zero velocity, as published'); z.plot(f[m],(b+.3*(1-.5*t)*u)[m],c='C3',lw=1,label='straight line plus Origin random numbers'); z.set_xlim(f[1200]-.02,f[1289]+.02); z.set_ylim(-.14,.2); z.legend(frameon=False,fontsize=7.5,loc='upper left',ncol=2); z.set_title('(d) noise floor without vortex motion',loc='left'); z.set_ylabel('power (a.u.)'); z.set_xlabel('frequency (GHz)'); save(fig,'p_nc2018')
    fig,ax=plt.subplots(8,5,figsize=(FW,7.6),sharex=True,gridspec_kw=dict(hspace=.1,wspace=.08))
    for i in range(40):
        z=ax[7-i%8,i//8]; t,y,c,b=D[f'p03l#{i}']; f=f0(t); z.plot(f,y,c='C1',lw=.4,alpha=.6); from scipy.ndimage import median_filter as mf; cc=c.copy(); d=np.abs(c-mf(c,7)); cc[d>.02+.25*np.abs(mf(c,7)-b)]=np.nan; z.plot(f,cc,c='k',lw=.7); z.set_ylim(-.15,1.1 if i%8>1 else .42); z.set_yticks([]); z.set_xlim(0,50); z.set_xticks([0,20,40])
        if i%8==7: z.set_title(TT[i//8],fontsize=8)
        if i<8: z.set_ylabel(f'{vel[i]} m/s',rotation=0,ha='right',va='center',fontsize=8)
        if i%8==0: z.tick_params(labelsize=7.5)
    fig.supxlabel('frequency (GHz)',fontsize=9,y=.045); save(fig,'q_nc2018')
    N=np.load(W+'nc4parts.npz'); KY=[str(k) for k in N['keys']]; SA=N['starts']; fig,ax=plt.subplots(2,2,figsize=(FW,4.8),gridspec_kw=dict(hspace=.35,wspace=.12)); col={'(0.0':'C0','(1.0,_0.5':'C1','(1.0,_0.0':'C3'}
    for k,(p,g,r) in zip(KY,SA):
        x,y=N[k]; a=x[0]<300; f=9.9+(x-186.96)/(302.08-186.96)*.3 if a else 19.7+(x-324.94)/(445.83-324.94)*.4; v=(y+178.64)/(178.64-65.33)*2; u=S[int(p)-1:int(p)-1+len(x)]; e=h(v); s=np.polyfit(h(u),e,1)[0]; cc=[v_ for q_,v_ in col.items() if q_ in k.split('_part')[0]][0]; j=0 if a else 1
        T_='3.6 K' if cc=='C3' else '3 K' if cc=='C1' else '1.8 K'; ax[0,j].plot(f,v,'o',ms=2,c=cc,label=T_); ax[1,j].plot(f,v-s*u,'-',c=cc,lw=1.1); print('fig4','a' if a else 'b',T_,int(p),int(p)+len(x)-1,'r %.4f'%np.corrcoef(h(u),e)[0,1],'size %.4f'%s)
    for j in (0,1): ax[0,j].set_title('(%s) published points'%'ab'[j],loc='left'); ax[1,j].set_title('(%s) random numbers subtracted'%'cd'[j] if False else '(%s) after subtraction'%'cd'[j],loc='left'); ax[1,j].set_xlabel('frequency (GHz)'); ax[0,j].legend(frameon=False,fontsize=7.5,markerscale=2); [ax[q,j].set_ylim(-.1,2.15) for q in (0,1)]
    for q in (0,1): ax[q,0].set_ylabel('power (a.u.)'); ax[q,1].set_yticklabels([])
    save(fig,'l_nc2018')
# ---- J Mater Sci 2019
def jms():
    im=page('jms',4,(50,50,292,232)); fig,ax=plt.subplots(1,2,figsize=(FW,2.8),gridspec_kw=dict(wspace=.12,width_ratios=[1.15,1])); show(ax[0],im,'(a) published'); z=ax[1]
    sx=lambda x:(x-92.72)/46.03; sy=lambda y:(y+184.71)/36.15; V=(('#17','90$^\\circ$',(3155,3074),'C5'),('#2','$H=0$',(1313,2487),'k'),('#7','0$^\\circ$',(985,),'C0'),('#10','15$^\\circ$',(657,1),'C2'))
    for n,l,pp,c in V: x,y=get('P103_2019_last@p04m'+n); z.plot(sx(x),sy(y),'o',ms=2.5,c=c,label=l)
    z.legend(frameon=False); z.set_xlabel(r'$(T-T_{c0})/(T_c-T_{c0})$'); z.set_title('(b) points read from the figure',loc='left'); save(fig,'c_jms2019')
    fig,ax=plt.subplots(4,1,figsize=(FW,6),sharex=True,gridspec_kw=dict(hspace=.3))
    for z,(n,l,pp,c) in zip(ax,V):
        x,y=get('P103_2019_last@p04m'+n); e=h(y/36.15); X=np.c_[tuple(h(S[p-1:p-1+len(y)]) for p in pp)]; q=np.linalg.lstsq(X,e,rcond=None)[0]; r=np.corrcoef(X@q,e)[0,1]; i=np.arange(4,len(y)-2); z.plot(i,e*1e3,'o',c='k',ms=3); z.plot(i,X@q*1e3,c='C3',lw=1); z.set_title('%s: random numbers %s, correlation %.3f'%(l,' and '.join('%d--%d'%(p,p+len(y)-1) for p in pp).replace('--','–'),r),loc='left',fontsize=8.5); print(l,pp,len(y),'r %.3f'%r,np.round(q,3)); z.set_yticks([])
    ax[-1].set_xlabel('point number'); fig.supylabel('noise of the curve (arbitrary units)',fontsize=9,x=.07); save(fig,'p_jms2019')
# ---- pss RRL 2023
def pss23():
    im=page('pss',3,(50,68,285,352)); C=np.load(W+'pss_clean.npz'); v,g,q,u,a=C['v'],C['g'],C['q'],C['u'],float(C['amp']); fig,ax=plt.subplots(1,2,figsize=(FW,3.9),gridspec_kw=dict(wspace=.2,width_ratios=[1.3,1])); show(ax[0],im,'(a) published Fig. 2'); z=ax[1]; m=v<88.5; z.plot(v[m],g[m],c='C0',lw=.8); z.set_xlabel(r'voltage ($\mu$V)'); z.set_ylabel('$dI/dV$ (a.u.)'); z.set_title('(b) curve of Fig. 2(b)',loc='left'); save(fig,'c_pss2023')
    fig,ax=plt.subplots(2,1,figsize=(FW,4.4),gridspec_kw=dict(hspace=.55)); P=C['par']; F=lambda t:P[0]+sum(Lz(t,*P[1+3*k:4+3*k]) for k in range(6))
    z=ax[0]; z.plot(v[m],g[m],c='.6',lw=.7,label='as published'); z.plot(v[m],q[m],'.',c='C0',ms=3,label='after subtracting Origin random numbers'); z.legend(frameon=False,fontsize=8); z.set_title('(a) the six peaks',loc='left')
    z=ax[1]; n=(v>24)&(v<46); t=np.linspace(24,46,900); z.plot(v[n],q[n],'o',ms=3,c='C0',label='after subtracting Origin random numbers'); z.plot(t,F(t),c='C1',lw=1.1,label='Lorentzian peaks'); z.legend(frameon=False,fontsize=8); z.set_title('(b) the second and third peaks',loc='left')
    for z in ax: z.set_xlabel(r'voltage ($\mu$V)'); z.set_ylabel('$dI/dV$ (a.u.)')
    save(fig,'q_pss2023')
# ---- JSNM 2015
def jsnm():
    im=page('jsnm',4,(315,215,545,378)); fig=plt.figure(figsize=(FW,5.6)); G_=fig.add_gridspec(2,2,hspace=.35,wspace=.12,height_ratios=[1,.85],width_ratios=[1.2,1]); show(fig.add_subplot(G_[0,0]),im,'(a) JSNM 2015, Fig. 4(b)'); z=fig.add_subplot(G_[0,1])
    for k,n in enumerate(('0T','2T','5T','6T','7T','8T','9T')):
        try: d=np.load(W+f'js_{n}.npy')
        except Exception: continue
        z.plot(d[:,2],d[:,3],'.',c='C1',ms=5); z.plot(d[:,0],d[:,1],'.',c='k',ms=1.6)
    z.set_xticks([]); z.set_yticks([]); z.set_title('(b) both papers on top of each other',loc='left'); d=np.load(W+'js_8T.npy'); z=fig.add_subplot(G_[1,:]); s=slice(30,90); a=3+np.arange(len(d)-6)+1; e,f=h(d[:,1]),h(d[:,3]); ss=slice(27,87); z.plot(a[ss],f[ss],'o',ms=7,mfc='none',c='C1',label='APL 2014, every seventh point'); z.plot(a[ss],e[ss],'.',c='k',ms=5,label='JSNM 2015'); z.legend(frameon=False,ncol=3,fontsize=7.8,loc='upper center',bbox_to_anchor=(.5,1.02)); z.set_ylim(min(e[ss])*1.15,max(e[ss])*1.5); z.set_yticks([]); z.set_xlabel('point number'); z.set_ylabel('noise'); z.set_title('(c) noise of the 8 T curve',loc='left'); save(fig,'p_jsnm2015')
if __name__=='__main__':
    for f in (five,nc18,jms,pss23,jsnm): print('==',f.__name__); f()

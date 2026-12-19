"""Figures for Nat. Nanotechnol. 20, 1764 (2025): published panels and data, one curve and all curves against the formula, one microwave scan."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from common import *
from PIL import Image
from nat_nanotechnol import FIELDS, voltage, column, scale, formula, microwave, mw_formula, U


def save(fig, name): fig.savefig(FIG / (name + '.pdf')); plt.close(fig)


def one(i=6):
    I,v,u=voltage('a',i); m=slice(None); f=formula(i,I); R=v/I*1000; cl=(v-scale(I)*(u-.5))
    fig,ax=plt.subplots(3,1,figsize=(FW,6.4),sharex=True,gridspec_kw=dict(height_ratios=[1.2,1.2,1],hspace=.28))
    ax[0].plot(I[m],R[m],'o-',c='k',ms=2.8,lw=.6); ax[0].set_ylabel('$V/I$ (Ω)'); ax[0].set_title(f'(a) deposited data, {FIELDS[i]:.2f} T',loc='left')
    ax[1].plot(I[m],(cl/I*1000)[m],'o',c='C1',ms=4,label='without the Origin random numbers'); ax[1].plot(I[m],(f/I*1000)[m],c='C0',lw=1.2,label='formula'); ax[1].legend(frameon=False,loc='upper left'); ax[1].set_ylabel('$V/I$ (Ω)'); ax[1].set_title('(b) after subtracting the random numbers, and the formula',loc='left'); ax[1].set_ylim(ax[0].get_ylim())
    ax[2].plot(I[m],1e3*(scale(I)*(u-.5))[m],'o-',c='.6',ms=2.5,lw=.6,label='the Origin random numbers themselves'); ax[2].plot(I[m],1e3*(cl-f)[m],'o-',c='C0',ms=2.5,lw=.8,label='difference between points and formula'); ax[2].set_ylabel('$V$ (µV)'); ax[2].set_ylim(-9,13); ax[2].legend(frameon=False,ncol=2,loc='upper left'); ax[2].set_title('(c) the random numbers, and what is left without them',loc='left'); ax[2].set_xlabel('current $I$ (µA)'); save(fig,'f12_nnano_one'); print('one: left rms uV',1e3*(cl-f)[m].std())
def both():
    fig,ax=plt.subplots(1,2,figsize=(FW,4.6),sharey=True,gridspec_kw=dict(wspace=.06)); cm=plt.get_cmap('viridis')
    for a,s,t in ((ax[0],'2a','(a) bare Nb-C'),(ax[1],'2b','(b) Nb-C with Co-Fe')):
        for i in range(12):
            I,v,u=voltage(s[1],i); c=cm(i/12.5); m=slice(None); cl=(v-scale(I)*(u-.5))/I*1000
            a.plot(I[m],cl[m],'o',c=c,ms=2.6,mfc='none',mew=.6)
            if s=='2a': a.plot(I[m],(formula(i,I)/I*1000)[m],c='k',lw=.7)
            if i in (0,11): a.annotate(f'{FIELDS[i]:.2f} T',(I[0],cl[0]),textcoords='offset points',xytext=(2,5 if i else -11),fontsize=8.5)
        a.set_title(t,loc='left'); a.set_xlabel('current $I$ (µA)')
    ax[0].set_ylabel('$V/I$ (Ω)'); ax[0].set_ylim(54,75); save(fig,'f12_nnano_all')
def mw():
    s=microwave()[1.874]; f,y=s[:,0],s[:,1]; u=U[41914:41914+len(f)]
    L=mw_formula(1.874,f); cl=y-.07*u
    fig,ax=plt.subplots(3,1,figsize=(FW,6.2),sharex=True,gridspec_kw=dict(height_ratios=[1.2,1.2,1],hspace=.28)); m=(f>38.4)&(f<43.2)
    ax[0].plot(f[m],y[m],c='k',lw=.7); ax[0].set_title('(a) deposited data, 1.874 T, second copy in the file',loc='left'); ax[0].set_ylabel('signal (a.u.)')
    ax[1].plot(f[m][::3],cl[m][::3],'o',c='C1',ms=3.2,label='without the Origin random numbers'); ax[1].plot(f[m],L[m],c='C0',lw=1.1,label='formula'); ax[1].legend(frameon=False,loc='upper left',fontsize=8); ax[1].set_title('(b) after subtracting the random numbers, and the formula',loc='left'); ax[1].set_ylabel('signal (a.u.)'); ax[1].set_ylim(ax[0].get_ylim())
    ax[2].plot(f[m],.07*u[m],c='.65',lw=.6,label='the Origin random numbers themselves'); ax[2].plot(f[m],(cl-L)[m],c='C0',lw=1,label='difference between points and formula'); ax[2].set_ylim(-.02,.115); ax[2].legend(frameon=False,ncol=2,loc='upper left'); ax[2].set_title('(c) the random numbers, and what is left without them',loc='left'); ax[2].set_ylabel('signal (a.u.)'); ax[2].set_xlabel('frequency $f$ (GHz)'); save(fig,'f13_nnano_mw')
def crop():
    im=Image.open(DATA/'published_panels'/'nnano2025.png')
    fig=plt.figure(figsize=(FW,5.7)); gs=fig.add_gridspec(2,2,height_ratios=[1.12,1],hspace=.2,wspace=.2); a=fig.add_subplot(gs[0,:]); a.imshow(im,interpolation='lanczos'); a.axis('off'); a.set_title('(a) published Fig. 2(a) and (b)',loc='left'); cm=plt.get_cmap('rainbow')
    for j,(s,xl,yl,t) in enumerate((('2a',(32,43.5),(2,4.05),'(b) deposited data, bare Nb-C'),('2b',(37,49.5),(2.25,4.05),'(c) deposited data, Nb-C with Co-Fe'))):
        b=fig.add_subplot(gs[1,j])
        for i in range(12): I,v=column(s[1],i); b.plot(I,v,'o-',c=cm(i/11),ms=2,lw=.5)
        b.set_xlim(xl); b.set_ylim(yl); b.set_xlabel('$I$ (µA)'); b.set_title(t,loc='left'); b.set_ylabel('$V$ (mV)') if j==0 else None
    save(fig,'c_nnano2025')
one(); both(); mw(); crop()

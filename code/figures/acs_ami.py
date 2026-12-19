"""Figures for ACS Appl. Mater. Interfaces 11, 17654 (2019): published panels and curves, the shared noise, and the four maps."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from common import *
from PIL import Image
from acs_ami import FIELDS, curve, U

A = [curve('plain', f) for f in FIELDS]
B = [curve('groove35nm', f) for f in FIELDS]


def save(fig, name): fig.savefig(FIG / (name + '.pdf')); plt.close(fig)


def crop():
    im = Image.open(DATA / 'published_panels' / 'acs2019.png')
    fig=plt.figure(figsize=(FW,4.6)); g=fig.add_gridspec(1,3,width_ratios=[2.05,1,1],wspace=.12); z=fig.add_subplot(g[0]); z.imshow(im,interpolation='lanczos'); z.axis('off'); z.set_title('(a) published Fig. 2',loc='left')
    for j,(L,t) in enumerate(((A,'(b) no groove'),(B,'(c) groove 35 nm'))):
        z=fig.add_subplot(g[j+1])
        for i,(x,y) in enumerate(L): z.plot(x,y-i*1.2,lw=.6,c='C%d'%(i%7)); z.text(4.2,-i*1.2+.22,FIELDS[i]+' kOe',fontsize=7)
        z.set_yticks([]); z.spines['left'].set_visible(False); z.set_xlabel('frequency (GHz)'); z.set_title(t,loc='left')
    save(fig,'c_acs2019')
def ev():
    fig,ax=plt.subplots(4,1,figsize=(FW,7.6),gridspec_kw=dict(hspace=.62))
    for z,i,t in ((ax[0],0,'(a) 2.00 kOe: both samples'),(ax[2],3,'(c) 1.40 kOe: both samples')):
        z.plot(A[i][0],A[i][1],c='C0',lw=.9,label='no groove'); z.plot(B[i][0],B[i][1],c='C1',lw=.9,label='groove 35 nm'); z.set_ylabel('signal (a.u.)'); z.set_title(t,loc='left'); z.set_xlim(4,20); z.legend(frameon=False,loc='upper left',ncol=2)
    z=ax[1]; z.plot(A[0][0],A[0][1]-B[0][1],c='k',lw=1); z.set_title('(b) 2.00 kOe: no groove minus groove',loc='left'); z.set_xlim(4,20); z.set_ylabel('difference (a.u.)')
    z=ax[3]; d=A[3][1]-B[3][1]; u=U[1688:1688+len(d)]; m=slice(0,100); x=A[3][0]; s=.05*u; z.plot(x[m],(d-np.median(d))[m],'o',ms=3,c='k',label='no groove minus groove'); z.plot(x[m],(s+np.mean(d[m]-s[m])-np.median(d))[m],c='C3',lw=1,label='$0.05\\times$ Origin random numbers 1689–1788'); z.set_title('(d) 1.40 kOe: the first 100 points of the difference',loc='left'); z.set_ylabel('difference (a.u.)'); z.set_ylim(-.04,.055); z.legend(frameon=False,loc='upper left',ncol=2); z.set_xlabel('frequency (GHz)'); print('raw diff vs U, first 100 points, no processing: r',np.corrcoef(d[m],u[m])[0,1]); save(fig,'p_acs2019')


crop(); ev()

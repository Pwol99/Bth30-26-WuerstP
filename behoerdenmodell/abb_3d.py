"""Abbildung 22 (Kap. 6.6): 3D-Ansicht der mittleren Fläche aus den Rastern von behoerdenmodell.py.
Aufruf im Ordner A22: python abb_3d.py"""
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba, LightSource
from matplotlib.patches import Patch
from PIL import Image, ImageChops
plt.rcParams['font.family']='Liberation Sans'; plt.rcParams['font.size']=8
U='ausgabe'
FARBEN={2:'#86c987',1:'#cdcbc5',3:'#4a7fb8',4:'#a9cfe3',5:'#f5ad6b',6:'#e8d36b'}
KL={2:'DTM, Terrain unverändert',1:'Strasse, DTM',3:'historisch, Mittel aus mehreren Plänen',4:'historisch, ein Plan',5:'historisch, Ersatzgrundlage',6:'DTM ohne historische Grundlage'}
ROT='#d85a30'; UEB=2.0
def lese(d):
    with open(d) as f:
        k={}
        for _ in range(6):
            a,v=f.readline().split(); k[a.lower()]=float(v)
        w=np.loadtxt(f); w[w==-9999]=np.nan
    return w,k
def crop(fn,pad=20):
    im=Image.open(fn).convert('RGB')
    bb=ImageChops.difference(im,Image.new('RGB',im.size,(255,255,255))).getbbox()
    return im.crop((max(0,bb[0]-pad),max(0,bb[1]-pad),min(im.size[0],bb[2]+pad),min(im.size[1],bb[3]+pad)))
teile=[]
for g,G in (('allewinde','Allewinde'),('hinderrain','Hinderrain')):
    z,k=lese(f'{U}/{g}/{G}_mitte.asc'); h,_=lese(f'{U}/{g}/{G}_herkunft.asc'); pr,_=lese(f'{U}/{g}/{G}_pruefen.asc')
    cs=k['cellsize']; ny,nx=z.shape
    x=k['xllcorner']+(np.arange(nx)+0.5)*cs; y=k['yllcorner']+(ny-np.arange(ny)-0.5)*cs
    X,Y=np.meshgrid(x-x.min(),y-y.min())
    rgba=np.ones(z.shape+(4,)); rgba[...,3]=0
    for kl,f in FARBEN.items(): rgba[h==kl]=to_rgba(f)
    rgba[(pr==1)&np.isfinite(z)]=to_rgba(ROT)
    m=~np.isfinite(z); zz=np.where(m,np.nanmin(z),z)
    shade=LightSource(azdeg=315,altdeg=45).hillshade(zz,vert_exag=UEB,dx=cs,dy=cs)
    col=rgba.copy(); col[...,:3]=np.clip(col[...,:3]*(0.35+0.65*shade[...,None]),0,1); col[m]=(1,1,1,0)
    fig=plt.figure(figsize=(9,6),dpi=300)
    ax=fig.add_axes([0,0,1,1],projection='3d')
    zplot=np.where(m,np.nan,(z-np.nanmin(z))*UEB)
    ax.plot_surface(X,Y,zplot,facecolors=col,rstride=1,cstride=1,linewidth=0,antialiased=False,shade=False)
    ax.set_box_aspect((np.ptp(x),np.ptp(y),max(np.nanmax(zplot),1)))
    ax.view_init(elev=32,azim=-60); ax.set_axis_off()
    fig.savefig(f'abbildungen/_tmp_{g}.png',dpi=300); plt.close(fig)
    im=crop(f'abbildungen/_tmp_{g}.png')
    teile.append((G,im))
# Legende
fig=plt.figure(figsize=(6,1.2),dpi=300)
hh=[Patch(fc=FARBEN[c],label=KL[c]) for c in (2,1,3,4,5,6)]+[Patch(fc=ROT,label='2σ über 0,60 m: Einzelfall prüfen')]
fig.legend(handles=hh,loc='upper left',ncol=2,frameon=False,fontsize=7,title='Herkunft der mittleren Fläche (2-fach überhöht, Blick von Südsüdost)',title_fontsize=7.5,alignment='left',columnspacing=1.2,handlelength=1.6)
fig.savefig('abbildungen/_tmp_leg.png',dpi=300); plt.close(fig)
leg=crop('abbildungen/_tmp_leg.png',10)
# Titel als Bild
def titel(t):
    f=plt.figure(figsize=(3,0.25),dpi=300); f.text(0.0,0.5,t,fontsize=8.5,weight='bold',va='center'); f.savefig('abbildungen/_tmp_titel.png',dpi=300); plt.close(f)
    return crop('abbildungen/_tmp_titel.png',6)
W=int(15/2.54*300)
bloecke=[]
for G,im in teile:
    s=min(1.0,int(12.5/2.54*300)/im.size[0]); im=im.resize((int(im.size[0]*s),int(im.size[1]*s)),Image.LANCZOS)
    bloecke.append(titel(G)); bloecke.append(im)
bloecke.append(leg)
H=sum(b.size[1] for b in bloecke)+20*len(bloecke)+30
out=Image.new('RGB',(W,H),(255,255,255)); yy=0
for b in bloecke:
    xx=0 if b in (leg,) or b.size[1]<120 else (W-b.size[0])//2
    out.paste(b,(xx,yy)); yy+=b.size[1]+(10 if b.size[1]<120 else 15)
out=out.crop((0,0,W,yy)); out.save('abbildungen/Abb22_3D_Behoerdenmodell.png',dpi=(300,300))
import os, glob
for f in glob.glob('abbildungen/_tmp_*.png'): os.remove(f)
print('ok')

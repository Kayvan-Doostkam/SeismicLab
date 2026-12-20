# Copyright (c) 2026 Kayvan Doostkam | SPDX-License-Identifier: MIT
"""Three illustrative 10-DOF nonlinear shear models. Run SeismicLab4.py in Spyder or Python.
SI internally. Neither member damage nor code compliance is evaluated.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import csv, hashlib, shutil, subprocess
from functools import lru_cache
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from PIL import Image, ImageDraw, ImageFont

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'
VIDEO=True
FPS=30
SPEED=1.0  # 1 = real time
G=9.80665
H=3.2
N=10
D=np.eye(N)-np.eye(N,k=-1)
# Names denote hypothetical applications ONLY. No material properties are inferred.
LABELS=['RC moment frame','Steel moment frame','Steel BRB frame']
COLORS=['#68e4cf','#84baff','#d6a4ff']
ZETA=.05


def model(i):
    # csv rows run from base to top. k and Fy refer to total story response.
    with (ROOT/'stories.csv').open(encoding='utf-8-sig') as f:
        rows=[x for x in csv.DictReader(f) if x['case']=='ABC'[i]]
    assert [int(x['story']) for x in rows]==list(range(1,N+1))
    m,k,fy,b=np.array([[float(x[n]) for n in ['mass_t','k_MN_m','Fy_MN','post_ratio']] for x in rows]).T
    m*=1e3; k*=1e6; fy*=1e6
    if not ((m>0)&(k>0)&(fy>0)&(b>=0)&(b<1)).all(): raise ValueError('Check stories.csv')
    K=D.T@(k[:,None]*D)
    M=np.diag(m)
    w2,phi=eigh(K,M); w=np.sqrt(w2)
    # Constant initial modal damping, 5 percent in each elastic mode.
    C=(M@phi*(2*ZETA*w))@phi.T@M
    return m,k,fy,b,C,2*np.pi/w


def solve(i,sub,motion,progress,start):
    tr,ar=motion.t,motion.a*G
    dt=motion.dt/sub
    t=np.arange((len(tr)-1)*sub+1)*dt
    ag=np.interp(t,tr,ar)
    m,k,fy,b,C,T=model(i)
    # Parallel linear and elastic-perfectly-plastic springs. Commit plastic slip
    # only after Newton convergence. Backbone: (Fy/k, Fy), tangent b*k thereafter.
    ke=k*(1-b); cap=fy*(1-b)
    u,v,a,plastic,force=np.zeros((5,len(t),N)); a[0]=-ag[0]
    A=np.diag(m)*4/dt**2+2*C/dt
    maxres=0.
    for j in range(1,len(t)):
        if j % max(1,len(t)//100)==0:
            progress(start+int(10*j/len(t)), 'ABC'[i])
        up=u[j-1]+dt*v[j-1]+dt**2*a[j-1]/4
        vp=v[j-1]+dt*a[j-1]/2
        x=up.copy()
        for _ in range(30):
            d=D@x
            trial=ke*(d-plastic[j-1]); q=np.clip(trial,-cap,cap)
            Q=q+b*k*d
            aj=(x-up)*(4/dt**2); vj=vp+dt*aj/2
            res=m*(aj+ag[j])+C@vj+D.T@Q
            norm=np.max(abs(res))/fy.max()
            if norm<1e-8: break
            kt=b*k+ke*(abs(trial)<cap)
            x-=np.linalg.solve(A+D.T@(kt[:,None]*D),res)
        else: raise RuntimeError(f'Newton failed: case {i}, time {t[j]}')
        maxres=max(maxres,norm)
        u[j]=x; v[j]=vj; a[j]=aj; force[j]=Q
        plastic[j]=plastic[j-1]+(trial-q)/ke
    drift=u@D.T/H*100
    peaks=abs(drift).max(axis=0)
    dp=np.abs(np.diff(plastic,axis=0))
    energy=cap*dp.sum(axis=0)/1000 # kJ, idealized slider work
    yielded=np.maximum.accumulate(abs(plastic)>1e-9,axis=0)
    pfa=abs(a+ag[:,None]).max(axis=0)/G
    shear=(force[:,0]+(v@C).sum(axis=1))/1e6
    return dict(t=t,ag=ag/G,T=T,u=u,drift=drift,peaks=peaks,y=yielded,energy=energy,
                pfa=pfa,shear=shear,mu=peaks*.01*H*k/fy,res=maxres)


def analyze(motion,progress):
    sub=max(1,int(np.ceil(motion.dt/.005)))
    OUT.mkdir(exist_ok=True)
    allcases=[]
    with (OUT/'story_results.csv').open('w',newline='') as f, (OUT/'checks.txt').open('w') as log:
        writer=csv.writer(f); writer.writerow('case story peak_IDR_pct time_peak_s peak_abs_acc_g ductility yielded first_yield_s slider_work_kJ'.split())
        for i,name in enumerate(LABELS):
            print('Solving',name,flush=True)
            coarse=solve(i,sub,motion,progress,2+20*i)
            s=solve(i,2*sub,motion,progress,12+20*i)
            allcases.append(s)
            diff=100*max(abs(s['peaks']-coarse['peaks']))/max(s['peaks'])
            changed=np.where(s['y'][-1]!=coarse['y'][-1])[0]+1
            line=(f"{name} | T1={s['T'][0]:.3f}s | max IDR={max(s['peaks']):.4f}% at L{s['peaks'].argmax()+1} | "
                  f"yielded={list(map(int,np.where(s['y'][-1])[0]+1))} | max residual/max Fy={s['res']:.2e} | "
                  f"IDR envelope discrepancy={diff:.4f}% | yield flag changes={changed.tolist()}")
            print(line); print(line,file=log)
            s['review']=bool(diff>1 or len(changed))
            if s['review']: print('REVIEW TIME STEP BEFORE INTERPRETING',file=log)
            del coarse
            for l in range(N):
                yy=s['y'][:,l]
                writer.writerow(['ABC'[i],l+1,s['peaks'][l],s['t'][abs(s['drift'][:,l]).argmax()],s['pfa'][l],s['mu'][l],int(yy[-1]),s['t'][yy.argmax()] if yy.any() else '',s['energy'][l]])
            np.savetxt(OUT/('ABC'[i]+'_history.csv'),np.c_[s['t'],s['ag'],s['shear'],s['u']*1000,s['drift']],delimiter=',',fmt='%.8g',comments='',header='time_s,ag_g,total_base_MN,'+','.join(f'{key}_{j+1}' for key in ['u_mm','IDR_pct'] for j in range(N)))
    return allcases


@lru_cache(None)
def font(n,bold):
    file=ROOT/'assets'/('ExtraBold.ttf' if bold else 'Medium.ttf')
    if file.exists(): return ImageFont.truetype(str(file),n)
    for file in (['DejaVuSans-Bold.ttf','arialbd.ttf'] if bold else ['DejaVuSans.ttf','arial.ttf']):
        try: return ImageFont.truetype(file,n)
        except OSError: pass
    raise OSError('Please install Arial or DejaVu Sans')


def graphics(cases,motion,progress,view='3',maxu=None,peak=None,pmax=None,review=False):
    import math
    pga=max(abs(cases[0]['ag']))
    ink='#f2f6ff'; gray='#abc2d8'; gold='#ffba61'; grid='#294258'; panel='#11263a'
    t=cases[0]['t']; ag=cases[0]['ag']; end=t[-1]
    scale=38/(maxu or max(np.max(abs(s['u'])) for s in cases))
    peak=peak or max(max(s['peaks']) for s in cases)
    critical=max(cases,key=lambda s:max(s['peaks']))
    jp=np.unravel_index(abs(critical['drift']).argmax(),critical['drift'].shape)[0]
    # Precompute static ground motion trace using original samples
    stride=round(motion.dt/t[1])
    path=[(50+980*x/end,1096-85*y/(pmax or pga)) for x,y in zip(t[::stride],ag[::stride])]
    def frame(j,summary=False):
        im=Image.new('RGB',(1080,1350),'#071421'); draw=ImageDraw.Draw(im)
        def txt(x,y,msg,n=24,color=ink,bold=False,anchor='la'):
            draw.text((x,y),msg,font=font(n,bold),fill=color,anchor=anchor)
        def mid(x,y,msg,n=24,c=ink,b=False): txt(x,y,msg,n,c,b,'ma')
        txt(42,36,'STRUCTURAL DYNAMICS    /    NONLINEAR RESPONSE',23,COLORS[0],True)
        txt(1038,36,'ENVELOPE' if summary else f'{t[j]:05.2f} s',24,ink,True,'ra')
        txt(38,83,'Where does drift concentrate?' if summary else 'One record. Three responses.',54,ink,True)
        txt(42,154,motion.title+f'   /   PGA {pga:.5f} g   /   D5–95 {motion.t95-motion.t5:.2f} s',24,gold,True)
        txt(42,190,motion.tag+'   /   1D shear models   •   SeismicLab 04',21,gray)
        angle=math.radians(0 if view=='2' else 34+(15*math.sin(2*math.pi*t[j]/end) if view=='r' else 0))
        co,si=math.cos(angle),math.sin(angle)
        tilt=0 if view=='2' else .19
        def point(l,x,z):
            return (round(cx+12+(x+X[l])*co+z*si),round(780-l*39+tilt*((x+X[l])*si-z*co)))
        for i,s in enumerate(cases):
            cx=200+i*340; c=COLORS[i]
            draw.rounded_rectangle((cx-160,228,cx+160,927),20,panel)
            mid(cx,253,'CASE '+'ABC'[i],20,c,True); mid(cx,292,LABELS[i],24,ink,True)
            mid(cx,335,f"T1 = {s['T'][0]:.2f} s",23,gray)
            if not summary:
                X=scale*np.r_[0,s['u'][j]]
                draw.ellipse((cx-102,769,cx+126,808),'#081827')
                draw.polygon([point(0,x,z) for x,z in [(-71,-45),(71,-45),(71,45),(-71,45)]],gray)
            for l in range(N):
                y=789-40*l; yc=gold if s['y'][j,l] else c
                txt(cx-147,y-22,str(l+1),17,gray,False,'lm')
                if summary:
                    left=cx-103; length=158*s['peaks'][l]/peak
                    draw.rounded_rectangle((left,y-32,left+length,y-12),4,yc)
                    txt(cx+142,y-22,f"{s['peaks'][l]:.3f}",21,ink,False,'rm')
                else:
                    def P(x,z,h=0): return point(l+h,x,z)
                    for z in ([-38] if view=='2' else [38,-38]):
                        if z==38:
                            draw.polygon([P(62,-38),P(62,38),P(62,38,1),P(62,-38,1)],'#553c29' if yc==gold else '#203d56')
                            for dz in [-19,0,19,38]: draw.line([P(62,dz),P(62,dz,1)],yc if dz in (0,38) else grid,3)
                            draw.line([P(62,-38,1),P(62,38,1)],gray,4)
                        else:
                            draw.polygon([P(-62,z),P(62,z),P(62,z,1),P(-62,z,1)],'#432e25' if yc==gold else '#0b1d30')
                            for dx in [-62,-31,0,31,62]: draw.line([P(dx,z),P(dx,z,1)],yc if dx%2==0 else grid,5 if dx%2==0 else 2)
                            if i==2:
                                for dx in [-62,62]: draw.line([P(dx,z),P(0,z,1)],yc,4)
                            draw.line([P(-65,z,1),P(65,z,1)],ink,4)
                    if l==9 and view!='2':
                        draw.polygon([P(x,z,1) for x,z in [(-64,-40),(64,-40),(64,40),(-64,40)]],c,ink,2)
                    if s['y'][j,l]: draw.ellipse((cx-122,y-25,cx-113,y-16),gold)
            values=s['peaks'] if summary else abs(s['drift'][j]); p=values.argmax()
            mid(cx,821,'PEAK DRIFT' if summary else 'MAX DRIFT NOW',19,gray,True)
            mid(cx,858,f'{values[p]:.3f}%   '+(f'L{p+1}' if values[p]>0 else '–'),31,c,True)
        mid(540,948,'Amber = story spring has yielded   /   Not a damage classification',25,gold,True)
        draw.line((50,1096,1030,1096),grid,2); draw.line(path,gray if summary else grid,2)
        if not summary:
            if j>=stride: draw.line(path[:j//stride+1],COLORS[0],2)
            x=50+980*t[j]/end; draw.line((x,1005,x,1187),ink,2)
        txt(50,1192,'0 s',19,gray); mid(540,1192,'Ground acceleration  /  g',20,gray); txt(1030,1192,f'{end:.3f} s',19,gray,False,'ra')
        mid(540,1241,'REVIEW TIME STEP • see checks.txt' if review else 'Illustrative models   •   Not a prediction of building damage',25,ink,True)
        mid(540,1290,'Peak absolute interstory drift (%)   /   Peaks occur at different times' if summary else f'Relative to base   /   Horizontal magnification ×{scale*H/39:.1f}   /   {SPEED:g}× playback',22,gray)
        return im
    frame(jp).save(OUT/'peak_frame.png'); frame(len(t)-1,True).save(OUT/'peak_drift.png')
    if not VIDEO: return
    ff=shutil.which('ffmpeg')
    if not ff:
        import imageio_ffmpeg
        ff=imageio_ffmpeg.get_ffmpeg_exe()
    cmd=[ff,'-loglevel','error','-y','-f','rawvideo','-pix_fmt','rgb24','-s','1080x1350','-r',str(FPS),'-i','-','-c:v','libx264','-threads','2','-preset','ultrafast','-crf','18','-pix_fmt','yuv420p','-movflags','+faststart',str(OUT/'comparison.mp4')]
    with subprocess.Popen(cmd,stdin=subprocess.PIPE) as p:
        for tm in np.arange(0,end,SPEED/FPS):
            progress(70+int(27*tm/end),'video')
            p.stdin.write(frame(round(tm/t[1])).tobytes())
        p.stdin.write(frame(len(t)-1).tobytes())
        last=frame(len(t)-1,True).tobytes()
        progress(98,'encode')
        for _ in range(4*FPS): p.stdin.write(last)
        p.stdin.close()
        if p.wait(): raise RuntimeError('Video encoding failed')

def export(motion,folder,view,video,speed,progress=lambda *args: None):
    global OUT, VIDEO, SPEED
    OUT,VIDEO,SPEED=folder,video,speed
    cases=analyze(motion,progress)
    progress(63,'tables')
    events=[]
    for i,s in enumerate(cases):
        for l in range(N):
            for event,mask in [('first_yield',s['y'][:,l]),('IDR_0.5pct',abs(s['drift'][:,l])>=.5),('IDR_1pct',abs(s['drift'][:,l])>=1),('IDR_2pct',abs(s['drift'][:,l])>=2)]:
                if mask.any():
                    j=mask.argmax()
                    events.append((s['t'][j],'ABC'[i],l+1,event,s['drift'][j,l]))
    with (folder/'events.csv').open('w',newline='') as f:
        w=csv.writer(f); w.writerow(['time_s','case','story','event','signed_IDR_pct']); w.writerows(sorted(events))
    review=any(s['review'] for s in cases)
    progress(66,'images')
    graphics(cases,motion,progress,view,review=review)
    return review

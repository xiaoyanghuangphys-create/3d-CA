"""Deterministic reductions, publication plots and TeX tables from raw output."""
import json
import os
from pathlib import Path
from math import ceil,sqrt
os.environ.setdefault('MPLCONFIGDIR',str(Path('.cache').absolute()))
os.environ['SOURCE_DATE_EPOCH'] = '1798761600'
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,ListedColormap
import numpy as np

C = json.loads(Path('config.json').read_text())
R = Path('results')
W = C['widths']
rows = list(map(json.loads,(R/'cases.jsonl').read_text().splitlines()))
q = json.loads((R/'bulk.json').read_text())['quench']
slab = json.loads((R/'slab.json').read_text())
exact = json.loads((R/'exact.json').read_text())
navy,teal,rust,gold,gray = '#122c43','#007c77','#b34222','#f0bb68','#506475'
mpl.rcParams.update({'font.size':10,'text.color':navy,'axes.labelcolor':navy,
                     'axes.edgecolor':gray,'xtick.color':gray,'ytick.color':gray,
                     'axes.spines.right':False,'axes.spines.top':False,
                     'axes.titleweight':'bold','axes.titlesize':11,'pdf.fonttype':42})


def save(fig,name):
    fig.savefig('figures/'+name+'.pdf',bbox_inches='tight',pad_inches=.07)
    fig.savefig('figures/'+name+'.png',bbox_inches='tight',pad_inches=.07,dpi=185)
    plt.close(fig)


def wilson(k,n):
    z = 1.95996398454
    p = k/n
    center = p+z*z/(2*n)
    margin = z*sqrt((p*(1-p)+z*z/(4*n))/n)
    return [max(0,(center-margin)/(1+z*z/n)),min(1,(center+margin)/(1+z*z/n))]


def reduce():
    summary = []
    for i,L in enumerate(W):
        for name in C['walls']:
            for direction in C['directions']:
                sample = [r for r in rows if (r['L'],r['wall'],r['direction'])==(L,name,direction)]
                random = [r['radius'] for r in sample if r['mode']=='random']
                single = [r['radius'] for r in sample if r['mode']!='paired']
                hits = [r['radius'] is not None for r in sample if r['mode']=='paired']
                upper = dict(joint=2,identity=0).get(name,L//2)
                assert len(random)==C['random_pairs'][i] and max(single)==upper
                k,n = random.count(upper),len(random)
                summary.append(dict(L=L,wall=name,direction=direction,maximum=max(single),
                    analytic_upper=upper,random_n=n,random_at_upper=k,wilson95=wilson(k,n),
                    running_max=np.maximum.accumulate(random).tolist(),
                    paired_probe_hits=sum(hits),paired_probe_n=len(hits)))
    def get(L,name,d,key='maximum'):
        return next(r[key] for r in summary if (r['L'],r['wall'],r['direction'])==(L,name,d))
    table = []
    for i,L in enumerate(W):
        cells = [L,C['random_pairs'][i]]
        for name in C['walls'][:3]:
            cells.append(' / '.join(str(get(L,name,d,'random_at_upper')) for d in C['directions']))
        cells.append(' / '.join(str(get(L,'rank',d,'paired_probe_hits')) for d in C['directions']))
        table.append(' & '.join(map(str,cells))+r' \\')
    Path('paper/trials.tex').write_text('\n'.join(table)+'\n')
    (R/'summary.json').write_text(json.dumps(summary,indent=1)+'\n')
    return get


def radii(get):
    fig,(ax,bx) = plt.subplots(1,2,figsize=(9.2,3.6),layout='constrained')
    for a in (ax,bx):
        a.set(xlim=(0,67),ylim=(-1.5,34),xlabel='Transverse width  L',xticks=W,yticks=[0,4,8,16,24,32])
        a.grid(axis='y',color='#dce4ea',linewidth=.6)
        a.set_axisbelow(True)
    ax.set_ylabel('Radius in lattice sites')
    ax.set_title('A   Minimum over direct exact walls',loc='left')
    bx.set_title('B   Measured maxima for fixed maps',loc='left')
    x = np.arange(4,65)
    ax.fill_between(x,np.ceil((x-2)/4),x//2,color='#f4d6c5')
    ax.plot(x,np.ceil((x-2)/4),color=rust,lw=1.3)
    ax.plot(x,x//2,color=rust,lw=1.3)
    ax.fill_between(x,0,2,color='#acdcd1')
    ax.plot(x,2*np.ones(len(x)),color=teal)
    ax.text(5,30,'One copy',color=rust,weight='bold')
    ax.text(5,26,'Lower and upper bounds',color=rust,fontsize=9)
    ax.annotate('',xy=(45,18),xytext=(32,25),arrowprops=dict(arrowstyle='->',color=rust))
    ax.text(28,4,'Two copies   ≤ 2',weight='bold',color=teal)
    for name,color,marker,ms,fc in [('rank',rust,'o',9,'none'),('reorder',rust,'+',6,'none'),
                                    ('shift',navy,'.',4,navy),('joint',teal,'s',5,teal),
                                    ('identity',gray,'x',5,gray)]:
        data = [get(l,name,'forward') for l in W]
        assert data==[get(l,name,'inverse') for l in W]
        bx.plot(W,data,marker=marker,ms=ms,mfc=fc,color=color,lw=1 if name in ('rank','joint') else 0)
    bx.text(2,31,'Both rank orders and',color=rust,weight='bold')
    bx.text(2,27,'the ordinary half-shift',color=rust,weight='bold')
    bx.annotate('',xy=(42,21),xytext=(31,26),arrowprops=dict(arrowstyle='->',color=rust))
    bx.text(32,7,'Joint code   2',color=teal,weight='bold')
    bx.text(32,3.6,'Identity   0',color=gray,weight='bold')
    fig.supxlabel('A   Analytic bounds only                         B   Forward and inverse agree at every marker',fontsize=9,color=gray)
    save(fig,'radius')


def maps():
    fig,axes = plt.subplots(1,5,figsize=(10.3,2.65))
    L = C['slab']['width']
    fig.subplots_adjust(left=.01,right=.99,wspace=.14,bottom=.18,top=.82)
    for ax,r,title in zip(axes,slab,['Rank','Reordered','Joint code','Identity','Half-shift'],strict=True):
        event = r['history'][C['slab']['source']+1]
        masks = [int(x,16) for x in event['masks']]
        image = np.array([[sum((((m>>(i*L+j))&1)<<k) for k,m in enumerate(masks))
                           for i in range(L)] for j in range(L)])
        assert (image>0).sum()==event['changed']
        ax.imshow(image,cmap=ListedColormap(['#edf1f4',rust,teal,navy]),vmin=0,vmax=3,
                  origin='lower',interpolation='none')
        ax.scatter(*r['source_site'],s=77,edgecolors='#101820',facecolors='none',linewidths=1.2)
        ax.set(xticks=[],yticks=[])
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.set_title(title)
        ax.set_xlabel(f"{event['changed']} site{'s' if event['changed']!=1 else ''}   ·   reach {event['reach']}",fontsize=9)
    fig.text(.03,.01,'○  Input site',color=navy)
    for x,col,s in zip([.25,.52,.77],[rust,teal,navy],['First output only','Second only','Both outputs']):
        fig.text(x,.01,'■  '+s,color=col)
    save(fig,'response')


def transport():
    fig,axes = plt.subplots(1,3,figsize=(9.4,3.1),layout='constrained')
    for ax,k,title in zip(axes,'duj',['Downward bit  d','Upward bit  u','Current  j']):
        lower,upper = (-1,1) if k=='j' else (0,1)
        colors = [rust,'#fcf9f0',teal] if k=='j' else ['#f1f6f7',teal,navy]
        array = np.array(q[k])[:,16:48]
        im = ax.imshow(array,origin='lower',extent=(-16.5,15.5,-.5,15.5),aspect='auto',
                       vmin=lower,vmax=upper,cmap=LinearSegmentedColormap.from_list(k,colors))
        for sign in ([1,-1] if k=='j' else [1 if k=='u' else -1]):
            ax.plot([-.5 if k!='j' or sign==1 else -1.5,
                     (15 if sign==1 else -15)+(-1.5 if k=='j' and sign==-1 else -.5)],
                    [0,15],lw=1.4,color=gold,ls='--')
        ax.set(xticks=[-15,0,15],yticks=[0,5,10,15],xlabel='Height  z' if k!='j' else 'Lower bond site  z')
        ax.set_title(title,loc='left')
        fig.colorbar(im,ax=ax,orientation='horizontal',pad=.07,shrink=.92,aspect=25,ticks=[lower,(lower+upper)/2,upper])
    axes[0].set_ylabel('Time step')
    save(fig,'transport')


def cartoon():
    fig,ax = plt.subplots(figsize=(9,1.8))
    ax.axis('off')
    ax.set(xlim=(0,10),ylim=(0,2))
    for x,title,kind in [(0,'One copy',1),(5.25,'Two copies',2)]:
        ax.text(x,1.78,title,fontsize=13,weight='bold')
        ax.plot([x+.1,x+4.5],[.45,.45],color=navy,lw=2)
        for off in range(kind):
            for z,up in [(x+1.75-.45*off,False),(x+2.85+.45*off,True)]:
                y0,y1 = (.48,1.6) if up else (1.6,.48)
                ax.annotate('',(z,y1),(z,y0),arrowprops=dict(arrowstyle='-|>',lw=2,color=teal if up else rust))
        ax.text(x+.05,1.02,'sheet X' if kind==1 else 'X × X',color=rust,weight='bold')
        ax.text(x+3.5,1.02,'free U' if kind==1 else 'U × U',color=teal,weight='bold')
        length = 4.1 if kind==1 else 1.0
        ax.plot([x+2.3-length/2,x+2.3+length/2],[.45]*2,color=rust if kind==1 else teal,lw=7,solid_capstyle='round')
        ax.text(x+2.3,.02,'Range grows with width' if kind==1 else 'Joint conversion within two sites',ha='center',fontsize=10)
    save(fig,'cartoon')


if __name__=='__main__':
    Path('figures').mkdir(exist_ok=True)
    radii(reduce())
    maps()
    transport()
    cartoon()
    print(len(rows),'interventions summarized')

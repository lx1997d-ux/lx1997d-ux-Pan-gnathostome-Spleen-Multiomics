"""Reproduce the verified lungfish IGH repertoire analyses from Supplementary Data 11.

Figure 7a–g and Supplementary Figure 12a–e.
"""
import argparse
from collections import Counter
from pathlib import Path
import re

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.patches import Rectangle
import networkx as nx
from rapidfuzz import process
from rapidfuzz.distance import Levenshtein
from Bio.Seq import Seq

plt.rcParams.update({'pdf.fonttype': 42, 'ps.fonttype': 42, 'font.family': 'DejaVu Sans',
                     'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False})
SAMPLES = [f'{g}-SP{i}' for g in ('CTL', 'Immunized') for i in range(1, 4)]
LABELS = ['C1', 'C2', 'C3', 'I1', 'I2', 'I3']
GROUPS = ['Control', 'Immunized']
COLORS = {'Control': '#367dab', 'Immunized': '#cb535d'}
REGIONS = ['FR1', 'CDR1', 'FR2', 'CDR2', 'FR3']
VREG = REGIONS[1:]
TOP_N = [0, 100, 200, 300, 500, 750, 1000, 1500, 2000, 2500, 3000]
THRESHOLDS = [.0001, .0003, .001]

def load_data(path):
    """Read the six full-length vendor tables; keep original clone records separate."""
    names = {'Clone.ID': 'id', 'Clone.Count': 'count', 'Clone.Fraction': 'fraction',
             'V.Segment': 'v', 'J.Segment': 'j', 'CDR3.Gene.Sequence': 'cdr3',
             'CDR3.AA.Sequence': 'cdr3_aa'}
    names.update({r+'.Gene.Sequence': r for r in REGIONS})
    names.update({r+'.AA.Sequence': r+'_aa' for r in REGIONS})
    samples = {}
    with pd.ExcelFile(path, engine='openpyxl') as book:
        for i, s in enumerate(SAMPLES):
            d = pd.read_excel(book, sheet_name=s+'_H-full', usecols=list(names),
                              dtype=str, keep_default_na=False).rename(columns=names)
            d['count'] = pd.to_numeric(d['count'], errors='raise')
            if not ((d['count'] > 0) & (d['count'] % 1 == 0)).all():
                raise ValueError(f'{s}: non-positive or non-integer count')
            d['count'] = d['count'].astype('int64')
            d['id'] = pd.to_numeric(d['id'], errors='raise')
            if d['id'].duplicated().any() or not d.cdr3.str.fullmatch('[ACGT]+').all():
                raise ValueError(f'{s}: duplicate clone IDs or invalid CDR3')
            d['freq'] = d['count']/d['count'].sum()
            if not np.allclose(d['freq'], pd.to_numeric(d['fraction']), rtol=1e-9, atol=1e-12):
                raise ValueError(f'{s}: supplied fraction differs from count-normalized abundance')
            d['group'] = GROUPS[i//3]
            samples[s] = d.sort_values('count', ascending=False, kind='stable').reset_index(drop=True)
    return samples

def save(fig, out, name):
    fig.savefig(out/(name+'.pdf'), bbox_inches='tight', pad_inches=.04)
    plt.close(fig)

def table(d, out, name):
    d.to_csv(out/(name+'.csv'), index=False)

def group_bars(ax, df, col, ylabel, points=True, decimals=None):
    for i,g in enumerate(GROUPS):
        a = df.loc[df.group == g,col].to_numpy(float)
        m = a.mean(); ax.bar(i,m,color=COLORS[g],width=.62)
        if points:
            ax.scatter(i+np.linspace(-.10,.10,len(a)),a,s=14,color='white',edgecolor='#555555',linewidth=.5,zorder=3)
        if decimals is not None:
            ax.annotate(f'{m:.{decimals}f}',(i,m),xytext=(0,3),textcoords='offset points',ha='center')
    ax.set_xticks(range(2),GROUPS);ax.set_ylabel(ylabel)

def unique_cdr3(d):
    """Sum counts of identical nucleotide CDR3s within a fish before ranking."""
    return d.groupby('cdr3',sort=True)['count'].sum().sort_values(ascending=False,kind='stable')

def similarity_edges(seeds, universe):
    """Same-length CDR3 pairs with Levenshtein distance 1 or 2, seed-incident only."""
    for L in sorted(set(map(len,seeds))):
        a=sorted(x for x in seeds if len(x)==L); b=sorted(x for x in universe if len(x)==L)
        for i in range(0,len(a),128):
            p=a[i:i+128]
            dist=process.cdist(p,b,scorer=Levenshtein.distance,score_cutoff=2,dtype=np.uint8,workers=1)
            for k,j in zip(*np.where((dist>0)&(dist<=2))):
                yield p[k],b[j]

def component_layout(G):
    """Deterministic radial component layout; does not affect graph calculations."""
    pos={}; components=sorted(nx.connected_components(G),key=lambda c:(-len(c),min(c)))
    # Arrange components by size on a golden-angle spiral around the largest one.
    for k,c in enumerate(components):
        H=G.subgraph(c);root=min(c,key=lambda x:(-H.degree(x),x))
        distances=nx.single_source_shortest_path_length(H,root)
        scale=max(1.,np.sqrt(len(c))*.6)
        angle=k*np.pi*(3-np.sqrt(5));radius=0 if k==0 else 2.5*np.sqrt(k)+np.sqrt(len(components[0]))*.6
        center=np.array([radius*np.cos(angle),radius*np.sin(angle)])
        pos[root]=center
        maxdist=max(distances.values(),default=1)
        for depth in range(1,maxdist+1):
            shell=sorted(x for x in c if distances[x]==depth)
            for j,x in enumerate(shell):
                theta=2*np.pi*j/len(shell)+depth*.37
                pos[x]=center+scale*depth/maxdist*np.array([np.cos(theta),np.sin(theta)])
    return pos


def networks(samples,out):
    rows=[]; edge_rows=[]; components=[]
    node_rows = []
    fig,axs=plt.subplots(2,3,figsize=(8,5))
    for ax,s,label in zip(axs.flat,SAMPLES,LABELS):
        d=samples[s]; seeds=d.head(1000); u=set(seeds.cdr3)
        G=nx.Graph();G.add_nodes_from(sorted(u));G.add_edges_from(similarity_edges(u,set(d.cdr3)))
        # Repeated seed records retain their own ranks and contribute to the mean.
        mean_neighbors=np.mean([G.degree(x) for x in seeds.cdr3])
        edge_rows.extend((s,*sorted(e)) for e in G.edges())
        n=0
        good=d[(d.v!='')&(d.j!='')]
        for (v,j),t in good.groupby(['v','j']):
            a=set(seeds[(seeds.v==v)&(seeds.j==j)].cdr3)
            if not a:continue
            H=nx.Graph();H.add_nodes_from(sorted(a));H.add_edges_from(similarity_edges(a,set(t.cdr3)))
            for c in nx.connected_components(H):
                if len(c)>=5:
                    n+=1;components.extend((s,v,j,n,x) for x in sorted(c))
        rows.append(dict(sample=s,group=d.group.iloc[0],mean_neighbors=mean_neighbors,components_ge5=n,
                         nodes=len(G),edges=G.number_of_edges()))
        # Layout is deterministic, but not the archived original coordinates.
        pos=component_layout(G)
        counts=unique_cdr3(d)
        total_count = d['count'].sum()
        seed_counts = seeds.cdr3.value_counts()
        for cdr3 in sorted(G):
            count = counts[cdr3]
            node_rows.append((s, cdr3, count, count / total_count,
                              seed_counts.get(cdr3, 0), G.degree(cdr3)))
        sizes=[max(.3,min(25,5000*counts.get(x,0)/total_count)) for x in G]
        nx.draw_networkx_edges(G,pos,ax=ax,width=.18,alpha=.20,edge_color='#888888')
        nx.draw_networkx_nodes(G,pos,ax=ax,node_size=sizes,node_color='#777777',linewidths=0,alpha=.6)
        ax.set_title(label);ax.axis('off')
    save(fig,out,'Fig7A');t=pd.DataFrame(rows);table(t,out,'Fig7BC_values')
    table(pd.DataFrame(node_rows, columns=[
        'sample', 'cdr3', 'count', 'relative_abundance', 'seed_records', 'degree'
    ]), out, 'Fig7A_nodes')
    table(pd.DataFrame(edge_rows,columns=['sample','cdr3_1','cdr3_2']),out,'Fig7A_edges')
    table(pd.DataFrame(components,columns=['sample','v','j','component','cdr3']),out,'Fig7C_components')
    for panel,col,y,digits in [('B','mean_neighbors','Mean number of neighbors',2),('C','components_ge5','V/J-matched components (>=5 CDR3s)',0)]:
        fig,ax=plt.subplots(figsize=(3.5,2.5));bars=ax.bar(LABELS,t[col],color=[COLORS[g] for g in t.group])
        ax.bar_label(bars,fmt=f'%.{digits}f',fontsize=7);ax.set_ylabel(y);ax.margins(y=.15);save(fig,out,'Fig7'+panel)
    return t

def sharing(samples,out):
    ranks={s:unique_cdr3(d) for s,d in samples.items()}
    groups=dict(zip(GROUPS,[SAMPLES[:3],SAMPLES[3:]]))
    def shared(g,n=None):
        return set.intersection(*(set(ranks[s].index[:n]) for s in groups[g]))
    t=pd.DataFrame([dict(group=g,top_n=n,shared=len(shared(g,n))) for g in GROUPS for n in TOP_N]);table(t,out,'Fig7D_values')
    fig,ax=plt.subplots(figsize=(3.1,2.5))
    for g in GROUPS:
        a=t[t.group==g];ax.plot(a.top_n,a.shared,'-o',ms=2,lw=1,color=COLORS[g],label=g)
    ax.set(xlabel='Top N CDR3s per fish',ylabel='Shared CDR3s in all 3 fish');ax.legend(frameon=False);save(fig,out,'Fig7D')
    c,i=(shared(g) for g in GROUPS)
    freq={s:ranks[s]/samples[s]['count'].sum() for s in SAMPLES}
    cats=[('Control only',c-i),('Both',c&i),('Immunized only',i-c)]
    names=[];classes=[]
    for cat,seqs in cats:
        a=sorted(seqs,key=lambda x:(-sum(freq[s].get(x,0) for s in SAMPLES),x));names+=a;classes += [cat]*len(a)
    m=pd.DataFrame({s:freq[s].reindex(names,fill_value=0) for s in SAMPLES},index=names)
    m.insert(0,'class',classes);m.index.name='cdr3';m.to_csv(out/'Fig7E_values.csv')
    a=m[SAMPLES].to_numpy();pos=a[a>0];cmap=plt.get_cmap('YlGnBu').copy();cmap.set_bad('#bdbdbd')
    fig,ax=plt.subplots(figsize=(3.0,4));im=ax.imshow(np.ma.masked_less_equal(a,0),aspect='auto',interpolation='nearest',cmap=cmap,norm=LogNorm(vmin=pos.min(),vmax=pos.max()))
    for y,cat in enumerate(classes):
        ax.add_patch(Rectangle((-.85,y-.5),.25,1,color={'Control only':COLORS['Control'],'Both':'#888888','Immunized only':COLORS['Immunized']}[cat],clip_on=False,lw=0))
    ax.set_xticks(range(6),LABELS);ax.set_yticks([]);fig.colorbar(im,ax=ax,label='Relative abundance',fraction=.06);save(fig,out,'Fig7E')
    return dict(top3000_control=len(shared('Control',3000)),top3000_immunized=len(shared('Immunized',3000)),
                all_control=len(c),all_immunized=len(i),control_only=len(c-i),both=len(c&i),immunized_only=len(i-c),union=len(c|i))

def valid_nt(x):return bool(re.fullmatch('[ACGT]+',x))

def variants(t):
    """Complete four-region records, root-length matched; aggregate identical variants."""
    seqs=[(tuple(getattr(r,k) for k in VREG),r.count) for r in t.itertuples()]
    seqs=[(a,w) for a,w in seqs if all(valid_nt(x) for x in a)]
    if len(seqs)<2:return None
    counts=Counter()
    for a,w in seqs:counts[a]+=w
    root=sorted(counts,key=lambda a:(-counts[a],a))[0]
    lens=tuple(map(len,root))
    if sum(tuple(map(len,a))==lens for a,w in seqs)<2:return None
    return [(a,w,sum(x!=y for u,v in zip(a,root) for x,y in zip(u,v)))
            for a,w in counts.items() if tuple(map(len,a))==lens]

def clonal_sets(samples,out):
    rows=[]
    for s,d in samples.items():
        for (v,cdr3),t in d[d.v!=''].groupby(['v','cdr3']):
            if len(t)<2:continue
            a=variants(t)
            if a is None:continue
            z=[(seq,w,diff) for seq,w,diff in a if diff<=5]
            nt=sum(map(len,z[0][0]));n=len(z);w=sum(x[1] for x in z)
            du=sum(x[2] for x in z);dw=sum(x[1]*x[2] for x in z)
            rows.append(dict(sample=s,group=d.group.iloc[0],v=v,cdr3=cdr3,compared_nt=nt,
                             variants_le5=n,changed_variants=sum(x[2]>0 for x in z),has_changed=int(du>0),
                             count_le5=w,diff_unique=du,diff_weighted=dw,unique_per1000=1000*du/(n*nt),weighted_per1000=1000*dw/(w*nt)))
    t=pd.DataFrame(rows);table(t,out,'Fig7F_clonal_sets')
    # Compute set-level rates first, then average within fish and finally across fish.
    rows=[]
    for s in SAMPLES:
        a=t[t['sample']==s];rows.append(dict(sample=s,group=a.group.iloc[0],comparable=len(a),variable=a.has_changed.sum(),
              fraction=100*a.has_changed.mean(),unique_per1000=a.unique_per1000.mean(),weighted_per1000=a.weighted_per1000.mean()))
    f=pd.DataFrame(rows);table(f,out,'Fig7F_values')
    fig,axs=plt.subplots(1,5,figsize=(10,2.6))
    for ax,col,y,digits in zip(axs,['comparable','variable','fraction','unique_per1000','weighted_per1000'],
        ['Comparable sets','Sets with V variants','Variable sets (%)','Unique differences / 1,000 nt','Count-weighted differences / 1,000 nt'],[1,1,1,3,3]):
        group_bars(ax,f,col,y,decimals=digits);ax.margins(y=.2)
    fig.tight_layout();save(fig,out,'Fig7F');return f

def representative_alignment(samples,out):
    # The exact two nucleotide CDR3 keys were recovered from Immunized-SP3.
    targets={'IGHV012':'TGTGCCCGATGGGAAGATGGAGGGGCTCTTGATTACTGG',
             'IGHV015':'TGTGCGAGAGAGAGAGGTGGTGATTACTACTTTGATCTCTGG'}
    d=samples['Immunized-SP3']; result={}
    for v,cdr3 in targets.items():
        a=variants(d[(d.v==v)&(d.cdr3==cdr3)])
        # Display retains the six-difference IGHV012 variant; Fig. 7F uses <=5.
        a=sorted([x for x in a if x[2]<=6],key=lambda x:(x[2],-x[1],x[0]))
        result[v]=[(w,diff) for seq,w,diff in a]
        t=pd.DataFrame([dict(sample='Immunized-SP3',v=v,cdr3=cdr3,variant=f'v{k+1}',count=w,diff=diff,**dict(zip(VREG,seq))) for k,(seq,w,diff) in enumerate(a)])
        table(t,out,'Fig7G_'+v+'_values')
        full=[''.join(seq)+cdr3 for seq,w,diff in a];root=full[0];N=len(root)
        fig,ax=plt.subplots(figsize=(max(12,N*.065),1.4+.25*len(a)));ax.set(xlim=(-13,N+28),ylim=(-1.6,len(a)+1.1));ax.invert_yaxis();ax.axis('off')
        palette={'CDR1':'#f0a34c','FR2':'#d3de45','CDR2':'#f0a34c','FR3':'#d3de45','CDR3':'#b1a0ce'};offset=0
        for reg,seg in zip(VREG+['CDR3'],list(a[0][0])+[cdr3]):
            ax.add_patch(Rectangle((offset-.5,-1),len(seg),.7,color=palette[reg],lw=0));ax.text(offset+(len(seg)-1)/2,-.65,reg,ha='center',va='center');offset+=len(seg)
        ax.text(N+4,-.65,'Count');ax.text(N+19,-.65,'diff')
        for k,((seq,w,diff),s) in enumerate(zip(a,full)):
            ax.text(-3,k,f'v{k+1}',ha='right',va='center')
            for j,b in enumerate(s):
                if b!=root[j]:ax.add_patch(Rectangle((j-.5,k-.39),1,.78,color='#f9e781',lw=0))
                ax.text(j,k,b,ha='center',va='center',family='monospace',fontsize=5)
            ax.text(N+4,k,str(w),va='center');ax.text(N+19,k,str(diff),va='center')
            if k:
                off=0
                for ref,q in zip(a[0][0],seq):
                    if len(ref)%3==0:
                        for j in range(0,len(ref),3):
                            aa0=str(Seq(ref[j:j+3]).translate());aa1=str(Seq(q[j:j+3]).translate())
                            if aa0!=aa1:ax.text(off+j+1,k+.42,f'{aa0}→{aa1}',fontsize=4,ha='center',va='center',color='#7e330d')
                    off+=len(ref)
        ax.text(-3,len(a),'Conservation',ha='right',va='center',fontsize=6)
        for j in range(N):ax.text(j,len(a),'*' if len({s[j] for s in full})==1 else ' ',ha='center',va='center',fontsize=5,family='monospace')
        ax.set_title(v+' | CDR3 AA: '+str(Seq(cdr3).translate()),loc='left');save(fig,out,'Fig7G_'+v)
    return result

def abundance(samples,out):
    div=[];rank=[];th=[];curves=[]
    fig,ax=plt.subplots(figsize=(3.5,2.7))
    for s,label in zip(SAMPLES,LABELS):
        d=samples[s];g=d.group.iloc[0];p=d.freq.to_numpy();H=-(p*np.log(p)).sum()
        # Diversity and threshold calculations use individual clone records.
        div.append(dict(sample=s,group=g,shannon=H,clonality=1-H/np.log(len(p))))
        u=unique_cdr3(d).to_numpy()/d['count'].sum();x=np.arange(1,len(u)+1)
        ax.plot(x,100*u,lw=.7,color=COLORS[g],linestyle=['-','--',':'][SAMPLES.index(s)%3],label=label)
        curves.extend((s,int(j),a) for j,a in zip(x,u))
        rank.append(dict(sample=s,group=g,rank101_1000_percent=100*p[100:1000].sum()))
        for q in THRESHOLDS:th.append(dict(sample=s,group=g,threshold=q,records=int((p>=q).sum())))
    ax.set(xscale='log',yscale='log',xlabel='CDR3 rank',ylabel='Relative abundance (%)');ax.legend(frameon=False,ncol=2,fontsize=6);save(fig,out,'FigS12B_left')
    table(pd.DataFrame(curves,columns=['sample','rank','relative_abundance']),out,'FigS12B_left_values')
    a=pd.DataFrame(div);table(a,out,'FigS12A_values');fig,axs=plt.subplots(1,2,figsize=(4.5,2.6))
    for ax,col,y in zip(axs,['clonality','shannon'],['Clonality','Shannon index']):group_bars(ax,a,col,y)
    fig.tight_layout();save(fig,out,'FigS12A')
    b=pd.DataFrame(rank);table(b,out,'FigS12B_right_values');fig,ax=plt.subplots(figsize=(2.7,2.5));group_bars(ax,b,'rank101_1000_percent','Relative abundance (%)',points=False,decimals=1);ax.set_title('Rank 101–1,000 abundance');save(fig,out,'FigS12B_right')
    c=pd.DataFrame(th);table(c,out,'FigS12C_values');fig,ax=plt.subplots(figsize=(3.8,2.6));x=np.arange(3)
    for k,g in enumerate(GROUPS):
        m=c[c.group==g].groupby('threshold').records.mean().reindex(THRESHOLDS);bars=ax.bar(x+(k-.5)*.34,m,width=.34,color=COLORS[g],label=g);ax.bar_label(bars,fmt='%.0f',fontsize=7)
    ax.set_xticks(x,[f'≥{q*100:g}%' for q in THRESHOLDS]);ax.set(xlabel='Relative abundance threshold',ylabel='Number of clone records');ax.legend(frameon=False);ax.margins(y=.15);save(fig,out,'FigS12C');return a,b,c

def variability(samples,out):
    d=samples['Immunized-SP1'];d=d[d.v=='IGHV015'];regs=[r+'_aa' for r in REGIONS]
    # Complete sequences with the modal FR/CDR length profile (29,8,17,8,37 AA).
    lens=(29,8,17,8,37)
    t=d[d[regs].apply(lambda row:tuple(map(len,row))==lens,axis=1)]
    rows=[];off=0
    for reg,L in zip(REGIONS,lens):
        for j in range(L):
            cnt=Counter()
            for seq,w in zip(t[reg+'_aa'],t['count']):
                if seq[j] in 'ACDEFGHIKLMNPQRSTVWY':cnt[seq[j]]+=w
            wk=len(cnt)*sum(cnt.values())/max(cnt.values())
            rows.append(dict(region=reg,position=off+j+1,region_position=j+1,wu_kabat=wk))
        off+=L
    a=pd.DataFrame(rows);table(a,out,'FigS12E_values');m=a.groupby('region').wu_kabat.mean().reindex(REGIONS);m.rename('mean_wu_kabat').to_csv(out/'FigS12D_values.csv')
    fig,ax=plt.subplots(figsize=(3.2,2.6));bars=ax.bar(REGIONS,m,color=['#a9c0d0','#cf9a82','#a9c0d0','#cf9a82','#a9c0d0']);ax.bar_label(bars,fmt='%.3f',fontsize=7);ax.set_ylabel('Mean Wu–Kabat coefficient');ax.margins(y=.15);save(fig,out,'FigS12D')
    fig,ax=plt.subplots(figsize=(6.2,2.5));ax.plot(a.position,a.wu_kabat,'-o',lw=.7,ms=2,color='#465c68')
    for r in REGIONS:
        b=a[a.region==r];lo,hi=b.position.min()-.5,b.position.max()+.5
        if r.startswith('CDR'):ax.axvspan(lo,hi,color='#e8c7b7',alpha=.4)
        ax.text((lo+hi)/2,.98,r,transform=ax.get_xaxis_transform(),ha='center',va='top')
    ax.set(xlabel='IGHV amino acid position',ylabel='Wu–Kabat coefficient');ax.margins(y=.15);save(fig,out,'FigS12E');return m,len(t)

def validate(bc,sh,f,g,b,c,w,n,out):
    """Published values are used only as independent checks, never to draw a figure."""
    rows=[]
    def check(panel,metric,actual,expected,digits=0):
        rows.append(dict(panel=panel,metric=metric,observed=actual,expected=expected,precision=digits,match=round(float(actual),digits)==expected))
    for j,s in enumerate(SAMPLES):
        check('7B',s,bc.mean_neighbors.iloc[j],[3.12,2.46,2.41,6.10,12.,6.67][j],2)
        check('7C',s,bc.components_ge5.iloc[j],[88,72,59,108,253,165][j])
    for k,v in dict(top3000_control=18,top3000_immunized=41,all_control=26,all_immunized=190,control_only=14,both=12,immunized_only=178,union=204).items():check('7D/E',k,sh[k],v)
    cols=['comparable','variable','fraction','unique_per1000','weighted_per1000']
    for group,expected in zip(GROUPS,[[271.7,56.3,21.8,1.305,.449],[789.7,238.,28.9,1.912,.783]]):
        for k,(col,v) in enumerate(zip(cols,expected)):check('7F',group+' '+col,f[f.group==group][col].mean(),v,1 if k<3 else 3)
    for gene,pairs in {'IGHV012':[(6500,0),(200,1),(2,1),(5,5),(4,6)],'IGHV015':[(3791,0),(1615,1)]}.items():
        check('7G',gene+' variant number',len(g[gene]),len(pairs))
        for j,(obs,exp) in enumerate(zip(g[gene],pairs),1):
            check('7G',f'{gene} v{j} count',obs[0],exp[0]);check('7G',f'{gene} v{j} diff',obs[1],exp[1])
    for group,pct,ns in zip(GROUPS,[19.5,31.1],[[553,296,125],[1021,456,145]]):
        check('S12B',group,b[b.group==group].rank101_1000_percent.mean(),pct,1)
        m=c[c.group==group].groupby('threshold').records.mean().reindex(THRESHOLDS)
        for q,a,v in zip(THRESHOLDS,m,ns):check('S12C',f'{group} >= {q*100:g}%',a,v)
    for reg,v in zip(REGIONS,[2.281,3.793,2.612,5.138,2.769]):check('S12D/E',reg,w[reg],v,3)
    check('S12D/E','complete IGHV015 records',n,963)
    t=pd.DataFrame(rows);table(t,out,'reference_checks');print(t.to_string(index=False));print(f'{t.match.sum()}/{len(t)} numerical checks passed')
    if not t.match.all():raise SystemExit('Reference check failed. Inspect reference_checks.csv.')

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('workbook',type=Path);p.add_argument('--out',type=Path,default=Path('IGH_results'));args=p.parse_args();out=args.out;out.mkdir(parents=True,exist_ok=True)
    samples=load_data(args.workbook)
    table(pd.DataFrame([dict(sample=s,group=d.group.iloc[0],records=len(d),total_count=d['count'].sum()) for s,d in samples.items()]),out,'input_qc')
    bc=networks(samples,out);sh=sharing(samples,out);f=clonal_sets(samples,out);g=representative_alignment(samples,out);a,b,c=abundance(samples,out);w,n=variability(samples,out);validate(bc,sh,f,g,b,c,w,n,out)

if __name__=='__main__':main()

"""Place reviewed CDS intervals on the fitted species tree, using verified links only."""
from pathlib import Path
from collections import defaultdict
from copy import deepcopy
import csv
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from Bio import Phylo

root=Path(__file__).resolve().parents[1]
def read(name):
    with (root/'data'/name).open() as handle:
        return list(csv.DictReader(handle,delimiter='\t'))

genes=read('phenazine-genes.tsv')
anchors={g['strain']:int(g['start0']) for g in genes if g['role']=='phzA'}
mapping={r['tip_id']:r['strain'] for r in read('genomes.tsv')}
tree=Phylo.read(root/'data/marker19_primary.nwk','newick')
for tip in tree.get_terminals():
    tip.name=mapping[tip.name]
def side(clade):
    included=frozenset(t.name for t in clade.get_terminals()) & anchors.keys()
    return tuple(sorted([tuple(sorted(included)),tuple(sorted(anchors.keys()-included))]))
edges=defaultdict(list)
for node in tree.get_nonterminals():
    if node is not tree.root:
        edges[side(node)].append(node.name)
subset=deepcopy(tree)
for tip in list(subset.get_terminals()):
    if tip.name not in anchors:
        subset.prune(tip)
fig,(ax,label,loci)=plt.subplots(1,3,figsize=(14,6.5),gridspec_kw={'width_ratios':[1.9,1.1,7]},layout='constrained')
tips=subset.get_terminals(); y={t:i for i,t in enumerate(reversed(tips))};x=subset.depths()
for n in subset.find_clades(order='postorder'):
    if n.clades:
        ys=[y[ch] for ch in n.clades];y[n]=(ys[0]+ys[-1])/2
        ax.plot([x[n]]*2,[min(ys),max(ys)],c='#36555a',lw=.9)
        for ch in n.clades:
            ax.plot([x[n],x[ch]],[y[ch]]*2,c='#36555a',lw=.9)
            supports=edges[side(ch)]
            if not ch.is_terminal() and len(supports)==1 and supports[0] and ch is not subset.root:
                ax.annotate(supports[0],(x[ch],y[ch]),xytext=(1,2),textcoords='offset points',size=6)
rows={t.name:y[t] for t in tips}
for strain,pos in rows.items(): label.text(0,pos,strain,va='center',size=9,weight='bold' if strain in ('DSM 19603','DSM 50083','B25') else 'normal')
palette={r['role']:r['color'] for r in read('phenazine-palette.tsv')}
bounds={}
for g in genes:
    strain=g['strain'];a,b=[(int(g[k])-anchors[strain])/1000 for k in ('start0','end0')];pos=rows[strain]
    bounds[g['locus']]=(a,b,pos)
    left,right=(a,b) if int(g['strand'])==1 else (b,a)
    neck=right-(1 if right>left else -1)*min(.14,(b-a)*.4)
    polygon=[(left,pos-.17),(neck,pos-.17),(right,pos),(neck,pos+.17),(left,pos+.17)]
    loci.add_patch(Polygon(polygon,facecolor=palette[g['role']],edgecolor='#261f1c' if strain=='B25' and g['role']=='phzI' else 'white',lw=.7,zorder=2))
    if pos==len(tips)-1 and g['role']!='flank':
        loci.text((a+b)/2,pos+.32,g['role'],ha='center',rotation=45,size=7)
nlinks=0
for r in read('phenazine-links.tsv'):
    a,b,y1=bounds[r['query']];c,d,y2=bounds[r['target']]
    if abs(y1-y2)==1:
        loci.add_patch(Polygon([(a,y1),(b,y1),(d,y2),(c,y2)],facecolor='#568980',alpha=.17,edgecolor='none',zorder=0));nlinks+=1
for axis in (ax,label,loci):
    axis.set_ylim(-.65,len(tips)+.25);axis.set_yticks([]);axis.spines[['left','top','right']].set_visible(False)
label.axis('off');ax.set_xlabel('Substitutions / site',fontsize=9);loci.autoscale_view(scalex=True,scaley=False);loci.set_xlabel('Kilobases from the PhzA coding start');loci.axvline(0,c='#526868',ls=':',lw=.65,zorder=0)
fig.suptitle('Phenazine neighborhoods in species-tree order',x=.01,ha='left',fontsize=18)
plt.rcParams['svg.fonttype']='none'
for ext in ('svg','pdf'):fig.savefig(root/'assets'/('synteny-supported.'+ext),bbox_inches='tight')
print(len(tips),'tips,',nlinks,'stored links between adjacent rows')

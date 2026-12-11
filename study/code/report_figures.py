"""Render descriptive figures from the distributed tables and fitted Newick tree."""
from pathlib import Path
import csv
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow, Circle
from Bio import Phylo, SeqIO

root = Path(__file__).resolve().parents[1]
data, assets = root/'data', root/'assets'
ink, teal, amber, blue = '#193e42','#146d66','#a16420','#416491'
plt.rcParams.update({'font.family':'DejaVu Sans','svg.fonttype':'none','text.color':ink,'axes.labelcolor':ink})
def rows(name):
    with (data/name).open() as f:
        return list(csv.DictReader(f, delimiter='\t'))
def save(fig,name):
    for ext in ('svg','pdf'):
        fig.savefig(assets/f'{name}.{ext}',bbox_inches='tight',pad_inches=.14,facecolor='white')
    plt.close(fig)

# A schematic locus states precisely which components share a neighborhood.
fig,ax=plt.subplots(figsize=(10,3.1));ax.set(xlim=(0,100),ylim=(0,30));ax.axis('off')
for x,word,caption,color in [(2,'Talking','AHL synthase',teal),(20,'Listening','Adjacent receptor',blue),(41,'Responding','Candidate biosynthetic output',amber)]:
    ax.text(x,26,word,size=18,weight='bold',color=color);ax.text(x,22.5,caption,size=10)
for x,w,label,d,c in [(4,10,'PhzI',1,teal),(22,10,'PhzR',-1,blue)]+[(41+5*i,4.6,l,1,amber) for i,l in enumerate('ABCDEFG')]+[(80,14,'H / O',1,'#7b648a')]:
    ax.add_patch(FancyArrow(x if d==1 else x+w,14,d*w,0,width=2.9,head_width=4.2,head_length=1.45,length_includes_head=True,color=c))
    ax.text(x+w/2,9.5,label,ha='center',size=10,weight='bold')
ax.text(4,2.3,'14 linked loci',size=12,weight='bold');ax.text(30,2.3,'7 core genes',size=12,weight='bold');ax.text(55,2.3,'8 PhzO   /   5 PhzH   /   1 unresolved modifier',size=11)
ax.text(2,18,'Conceptual organization · arrows schematic',size=8,color='#5b6d6e')
save(fig,'graphical-abstract')

fig,ax=plt.subplots(figsize=(10,2.6));ax.axis('off')
for i,(name,detail) in enumerate([('Genomes','Curate accessions\nANI · dDDH · markers'),('Communication','Annotate proteins\nPfam · RefAHL'),('Biosynthesis','Predict regions\nVerify component genes'),('Evolution','Compare matched trees\nMap local DNA variation')]):
    x=.01+i*.25
    ax.plot([x,x+.208],[.8,.8],transform=ax.transAxes,color=[teal,blue,amber,'#745879'][i],lw=3)
    ax.text(x,.6,name,transform=ax.transAxes,weight='bold',size=14)
    ax.text(x,.45,detail,transform=ax.transAxes,va='top',size=10,linespacing=1.6)
save(fig,'methods')

fig,axes=plt.subplots(1,2,figsize=(10,3),gridspec_kw={'width_ratios':[1.4,1]},layout='constrained')
ax,window=axes
whole={r['tree']:float(r['spearman']) for r in rows('tree_distance_agreement.tsv') if r['alignment']=='localpair' and r['metric']=='p_distance'}
sub=rows('tree_distance_sensitivity.tsv')
for j,tree in enumerate(['species','PhzI','PhzR','PhzA-G']):
    vals=[whole[tree]]+[float(next(r['spearman'] for r in sub if r['subset']==s and r['tree']==tree)) for s in ('within PhzO','within PhzH')]
    for k,(v,c) in enumerate(zip(vals,(teal,amber,'#80658c'))):
        ax.scatter(v,3-j+(1-k)*.18,s=30,color=c,label=['All 14','PhzO (8)','PhzH (5)'][k] if j==0 else None)
ax.set(yticks=range(4),yticklabels=['Core','PhzR','PhzI','Species'],xlim=(0,1.035),ylim=(-.5,3.5),xlabel='Spearman ρ');ax.legend(ncol=3,fontsize=8,loc='lower center',bbox_to_anchor=(.5,-.53),frameon=False)
ax.grid(axis='x',alpha=.15);ax.spines[['top','right','left']].set_visible(False);ax.set_title('Spacer and tree distances',loc='left',weight='bold')
seq={r.id:str(r.seq) for r in SeqIO.parse(data/'spacer14_aligned.fna','fasta')};ref=seq['30-84'];start=ref.index('CACTACAAGATCTGGTAGT')+1
# Reproduce the archived centered window in PhzA orientation.
start=ref.index('AGATCT',start)-6
changes=[(s,j+1,a,b) for s,v in seq.items() for j,(a,b) in enumerate(zip(ref[start:start+18],v[start:start+18])) if a!=b]
assert changes==[('B25',13,'G','A')]
window.set_title('18-nt reference window',loc='left',weight='bold');window.axis('off')
for j in range(18):
    for y in [.60,.40]:
        window.add_patch(Circle((.04+j*.051,y),.015,transform=window.transAxes,color=amber if j==12 and y==.40 else '#a1c6bd'))
window.text(.02,.72,'13 genomes match 30-84',transform=window.transAxes)
window.text(.02,.18,'B25 · G → A at position 13',transform=window.transAxes,color=amber,weight='bold');save(fig,'regulatory-comparison')

# Depths are sums of the original branch lengths. Node labels remain on their source edge.
t=Phylo.read(data/'phenazine-core.nwk','newick'); tips=t.get_terminals(); x=t.depths(); y={tip:i for i,tip in enumerate(reversed(tips))}
fig,ax=plt.subplots(figsize=(8,5))
for n in t.find_clades(order='postorder'):
    if n.clades:
        yy=[y[ch] for ch in n.clades];y[n]=(yy[0]+yy[-1])/2
        ax.plot([x[n]]*2,[min(yy),max(yy)],color=ink,lw=.8)
        for ch in n.clades:
            ax.plot([x[n],x[ch]],[y[ch]]*2,color=ink,lw=.8)
            if ch.name and not ch.is_terminal():
                ax.annotate(ch.name,(x[ch],y[ch]),xytext=(0,2),textcoords='offset points',fontsize=7,color=blue)
for tip in tips:
    label=tip.name.replace('_',' ');ax.annotate(label,(x[tip],y[tip]),xytext=(4,0),textcoords='offset points',va='center',fontsize=9,weight='bold' if label in ('B25','DSM 50083','DSM 19603') else 'normal')
ax.set(xlim=(-.001,max(x.values())*1.26),ylim=(-.9,len(tips)-.2),yticks=[],xlabel='Branch length (amino-acid substitutions per site)');ax.spines[['left','right','top']].set_visible(False);save(fig,'phenazine-core-tree')

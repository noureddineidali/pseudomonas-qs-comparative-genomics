"""Extract coordinate-scaled neighborhoods from the reviewed locus inventories."""
import argparse
import csv
import json
import re
from collections import defaultdict
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq

B = Path("results/06_bgc")
V = B / "06_reference_verification"
Q = Path("results/05_qs")
REVIEW = Q / "03_locus_classification/02_classification_review"
DEFAULT = B / "08_comparative_synteny"
BLOCK = ['PFL_' + str(i) for i in range(2151, 2156)]
ANCHORS = dict(phenazine='phzA', pyrrolnitrin='prnA', resorcinol='darA',
               lipopeptide='pdmA', hybrid='necB', accessory=BLOCK[0])


def read(path):
    with path.open() as handle:
        yield from csv.DictReader(handle, delimiter='\t')


def save(path, rows):
    with path.open('x') as handle:
        w = csv.DictWriter(handle, rows[0], delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def region_hits(regions, left, right, length):
    hits = []
    for a, b, label in regions:
        parts = [(a, b)] if a <= b else [(a, length), (1, b)]
        if any(x <= right and y >= left for x, y in parts):
            hits.append(label)
    return ';'.join(hits) or 'none'


def main(out):
    manifest = {r['strain']: r for r in read(Path('metadata/genomes.tsv'))}
    groups = defaultdict(dict)
    expected = {}
    pathways = {'phenazines':'phenazine','pyrrolnitrin':'pyrrolnitrin','HPR_resorcinols':'resorcinol',
                'cyclic_lipopeptide_candidates':'lipopeptide','orfamide_like':'lipopeptide','necroxime_like_hybrid':'hybrid'}
    for r in read(V/'review_v0.1/biosynthetic_gene_identity19.tsv'):
        panel = pathways.get(r['pathway'])
        if not panel:
            continue
        symbol = r['reviewed_reference_component']
        if panel == 'lipopeptide':
            if r['pathway']=='cyclic_lipopeptide_candidates' and symbol in ('pdmA','pdmB','pdmC') and r['evidence_status']=='sequence_and_locus_supported':
                pass
            elif r['strain']=='CHA0' and symbol.lower() in ('ofaa','ofab','ofac'):
                symbol='ofa'+symbol[-1].upper()
            else:
                continue
        q = r['locus_tag']
        groups[r['strain'],panel][q] = symbol
        expected[q] = (r['contig'],int(r['start_1based']),int(r['end_1based']),r['strand'])
    pairs = {r['strain']:r for r in read(REVIEW/'qs_locus_pairs_reviewed.tsv') if r['reviewed_system_name'].startswith('Phz')}
    for s,r in pairs.items():
        groups[s,'phenazine'].update({r['luxi_locus']:'phzI',r['luxr_locus']:'phzR'})

    # Scan all completed whole-proteome query results, independently of BGC predictions.
    block_hits = defaultdict(lambda:defaultdict(list))
    for h in read(V/'searches_v0.1/tables/focused_homology.tsv'):
        if h['reference_record']!='BGC0000399.5' or h['reference_gene_label'] not in BLOCK:
            continue
        if float(h['best_HSP_identity_percent'])>=40 and min(float(h[k]) for k in
                ('query_union_coverage_percent','reference_union_coverage_percent'))>=75:
            block_hits[h['strain']][h['reference_gene_label']].append(h['query_id'])
    for s,d in block_hits.items():
        if set(d)==set(BLOCK) and all(len(v)==1 for v in d.values()):
            groups[s,'accessory']={v[0]:k for k,v in d.items()}

    regions = defaultdict(list)
    for r in read(B/'02_inventory/antismash_bgc_inventory.tsv'):
        regions[r['strain'],r['contig'],'AS'].append((int(r['start_1based']),int(r['end_1based']),'r'+r['region_number']))
    for r in read(B/'04_integration/gecco_bgc_inventory.tsv'):
        regions[r['strain'],r['contig'],'GECCO'].append((int(r['start_1based']),int(r['end_1based']),r['gecco_cluster_id']))
    align = {r.id:str(r.seq) for r in SeqIO.parse(Q/'04_protein_phylogeny/01_alignments/luxi33_aligned.faa','fasta')}
    b25 = next(r for r in read(REVIEW/'translation_start_comparison.tsv') if r['locus_tag']==pairs['B25']['luxi_locus'])
    features,summary=[],[]
    for s,m in manifest.items():
        n=s.replace(' ','_')
        mapped=set()
        for rec in SeqIO.parse(Path('results/04_annotation')/n/(n+'.gbff'),'genbank'):
            cds=[]
            for f in rec.features:
                if f.type!='CDS':continue
                qual=f.qualifiers
                cds.append((int(f.location.start)+1,int(f.location.end),'+' if f.location.strand==1 else '-',
                            qual['locus_tag'][0],qual.get('gene',[''])[0],qual.get('product',[''])[0]))
            cds.sort()
            by_id={g[3]:g for g in cds}
            for (strain,panel),labels in groups.items():
                if strain!=s or not labels.keys() & by_id.keys():continue
                if not labels.keys()<=by_id.keys():raise ValueError(f'Split locus: {s} {panel}')
                anchors=[by_id[q] for q in labels]
                for a,b,strand,q,*_ in anchors:
                    if q in expected and expected[q]!=(rec.id,a,b,strand):raise ValueError(q)
                anchor='ofaA' if panel=='lipopeptide' and s=='CHA0' else ANCHORS[panel]
                core=next(g for g in anchors if labels[g[3]]==anchor)
                sign=1 if core[2]=='+' else -1
                zero=core[0]-1 if sign==1 else core[1]
                left=min(g[0] for g in anchors);right=max(g[1] for g in anchors)
                # For these internal loci a 1.5-kb context fits without circular wrap.
                if rec.annotations.get('topology')=='circular' and min(left-1,len(rec)-right)<1500:
                    raise ValueError(f'Circular wrap requires explicit handling: {s} {panel}')
                lo=max(1,left-1500);hi=min(len(rec),right+1500)
                selected=[g for g in cds if g[0]<=hi and g[1]>=lo]
                order=sorted(anchors,reverse=sign<0)
                if panel=='accessory':
                    seq=[labels[g[3]] for g in order]
                    if seq not in (BLOCK,BLOCK[::-1]) or len([g for g in cds if left<=g[0]<=right])!=5:
                        raise ValueError(f'Nonconsecutive reference block: {s}')
                row=dict(panel=panel,strain=s,accession=m['assembly_accession'],contig=rec.id,
                         core_start=left,core_end=right,normalized_order=' '.join(labels[g[3]]+('>' if g[2]==core[2] else '<') for g in order),
                         width_bp=right-left+1,linear_edge_distance=min(left-1,len(rec)-right) if rec.annotations.get('topology')!='circular' else 'circular',
                         antismash_overlap=region_hits(regions[s,rec.id,'AS'],left,right,len(rec)),
                         gecco_overlap=region_hits(regions[s,rec.id,'GECCO'],left,right,len(rec)),
                         QS_evidence=pairs[s]['reviewed_class'] if panel=='phenazine' else 'NA')
                summary.append(row)
                for a,b,strand,q,gene,product in selected:
                    x,y=sorted(((max(lo,a)-1-zero)*sign,(min(hi,b)-zero)*sign))
                    features.append(dict(panel=panel,strain=s,accession=m['assembly_accession'],contig=rec.id,locus_tag=q,gene=gene,
                        product=product,label=labels.get(q,''),start=a,end=b,strand=strand,x0=x,x1=y,
                        direction=(1 if strand=='+' else -1)*sign,clipped=a<lo or b>hi))
                mapped.add(panel)
                if panel=='phenazine' and s=='B25':
                    i=by_id[pairs[s]['luxi_locus']]
                    a,b=i[:2]; nt=rec.seq[a-1:b]
                    assert i[2]=='+' and str(nt.translate(table=11,cds=True))==align[i[3]].replace('-','')
                    site=json.loads(b25['homology_projected_start_site_json'])
                    upstream=rec.seq[site['genomic_5prime_base']-1:a-1]
                    stops=[site['genomic_5prime_base']+3*j for j,x in enumerate(upstream.translate(table=11)) if x=='*']
                    assert stops==site['internal_stop_5prime_positions'] and str(upstream[:3])==site['codon']
        if mapped!={p for (strain,p) in groups if strain==s}:raise ValueError(f'Unmapped locus in {s}')
    # Reference coordinates in the antiSMASH export are local, zero-based, half-open.
    for panel,acc,source in [('accessory','BGC0000399.5','Pf-5 reference'),('hybrid','BGC0002050.3','Burkholderia reference')]:
        rr=[r for r in read(V/'inputs/reference_metadata.tsv') if r['record_accession']==acc and
            (panel=='hybrid' or r['gene_label'] in BLOCK)]
        coords=[]
        for r in rr:
            a,b,strand=re.fullmatch(r'\[(\d+):(\d+)\]\(([+-])\)',r['location_as_exported']).groups()
            coords.append((int(a),int(b),strand,r))
        a,b,strand,_=next(g for g in coords if g[3]['gene_label']==ANCHORS[panel])
        sign=1 if strand=='+' else -1;zero=a if sign==1 else b
        for a,b,strand,r in coords:
            x,y=sorted(((a-zero)*sign,(b-zero)*sign))
            features.append(dict(panel=panel,strain=source,accession=acc,contig='reference export',locus_tag=r['gene_label'],gene=r['gene_label'],
                product=r['protein_description'],label=r['gene_label'],start=a+1,end=b,strand=strand,x0=x,x1=y,direction=sign*(1 if strand=='+' else -1),clipped=False))
    out.mkdir(parents=True,exist_ok=True)
    save(out/'locus_features.tsv',features);save(out/'locus_summary.tsv',summary)
    block_status=[dict(strain=s,accession=m['assembly_accession'],components_passing=len(block_hits[s]),
                       consecutive_five=(s,'accessory') in groups) for s,m in manifest.items()]
    save(out/'block_screen19.tsv',block_status)
    comparisons=[]
    query=align[pairs['B25']['luxi_locus']]
    for s,r in pairs.items():
        h=align[r['luxi_locus']]
        comparable=[(a,b) for a,b in zip(query,h) if '-' not in (a,b)]
        comparisons.append(dict(strain=s,locus=r['luxi_locus'],protein_length=len(h.replace('-','')),
            paired_residues=len(comparable),identical_to_B25=sum(a==b for a,b in comparable)))
    save(out/'phzi_alignment_comparison.tsv',comparisons)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=DEFAULT)
    main(parser.parse_args().out)

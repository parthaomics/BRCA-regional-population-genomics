from pathlib import Path
from collections import defaultdict
import argparse, csv, hashlib, json, re

parser = argparse.ArgumentParser()
parser.add_argument('--project', default='/mnt/c/BRCA_October26')
parser.add_argument('--out', default=None)
args = parser.parse_args()
p = Path(args.project)
out = Path(args.out) if args.out else p/'metadata/ML'
out.mkdir(parents=True, exist_ok=True)

psam = p/'analysis/PCA/combined_gene.psam'
with psam.open() as f:
    header = f.readline().split()
    samples = [dict(zip(header, line.split())) for line in f if line.strip()]
iids = [r['IID'] for r in samples]
selected = set(iids)
if len(iids) != 2503 or len(selected) != 2503 or 'NA20318' in selected:
    raise ValueError('Expected the verified 2,503-person cohort')

panel_path = p/'metadata/integrated_call_samples_v3.20130502.ALL.panel'
with panel_path.open() as f:
    header = f.readline().split()
    panel_rows = [dict(zip(header, line.split())) for line in f if line.strip()]
panel = {r['sample']: r for r in panel_rows}
if len(panel) != len(panel_rows) or not selected <= panel.keys():
    raise ValueError('Population panel identities are incomplete or duplicated')

ped_path = p/'metadata/1000G_phase3_pedigree.ped'
with ped_path.open(newline='') as f:
    reader = csv.DictReader(f, delimiter='\t')
    reader.fieldnames = [h.strip() for h in reader.fieldnames]
    pedigree = list(reader)
fields = ['Paternal ID','Maternal ID','Siblings','Second Order','Third Order','Children']
required = ['Family ID','Individual ID','Population'] + fields
if not set(required) <= set(reader.fieldnames):
    raise ValueError('Unexpected pedigree columns')
records = {}
for row in pedigree:
    iid = row['Individual ID'].strip()
    if iid in records:
        raise ValueError(f'Duplicate pedigree identity: {iid}')
    records[iid] = row
if not selected <= records.keys():
    raise ValueError('Selected individuals missing from pedigree')
for iid in selected:
    if records[iid]['Population'].strip() != panel[iid]['pop']:
        raise ValueError(f'Population disagreement: {iid}')

# Conservative connected components: named relatives and shared pedigree
# family IDs, including paths through individuals outside the selected cohort.
# A family group is a split constraint, not an inferred kinship degree.
parent = {}
def find(x):
    parent.setdefault(x,x)
    while parent[x] != x:
        parent[x] = parent[parent[x]]
        x = parent[x]
    return x
def union(a,b):
    a,b = find(a),find(b)
    if a != b:
        if a > b:
            a,b = b,a
        parent[b] = a

family_anchor = {}
edges = defaultdict(set)
for iid,row in sorted(records.items()):
    find(iid)
    family = row['Family ID'].strip()
    if family not in ('','0','.','NA','-9'):
        if family in family_anchor:
            other = family_anchor[family]
            union(iid,other)
            edges[tuple(sorted((iid,other)))].add('Shared Family ID')
        else:
            family_anchor[family] = iid
    for field in fields:
        for relative in set(re.findall(r'(?:HG|NA)\d+', row.get(field) or '')):
            if relative != iid:
                union(iid,relative)
                edges[tuple(sorted((iid,relative)))].add(field)

components = defaultdict(list)
for iid in sorted(selected):
    components[find(iid)].append(iid)
groups = {iid:'FG_'+min(members) for members in components.values() for iid in members}
sizes = {groups[members[0]]:len(members) for members in components.values()}

# Independently verify every graph edge and shared-family constraint.
for a,b in edges:
    if a in selected and b in selected and groups[a] != groups[b]:
        raise ValueError('A documented edge crosses family groups')
by_family = defaultdict(set)
for iid in selected:
    family=records[iid]['Family ID'].strip()
    if family not in ('','0','.','NA','-9'):
        by_family[family].add(groups[iid])
if any(len(v)>1 for v in by_family.values()):
    raise ValueError('A shared pedigree family crosses groups')

def write(name, header, rows):
    with (out/name).open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(header);w.writerows(rows)

write('primary_family_groups.tsv',
      ['FID','IID','POP','SUPERPOP','FAMILY_GROUP','SELECTED_GROUP_SIZE'],
      [[r.get('#FID',r.get('FID','0')),r['IID'],panel[r['IID']]['pop'],
        panel[r['IID']]['super_pop'],groups[r['IID']],sizes[groups[r['IID']]]]
       for r in samples])
write('pedigree_group_edges.tsv',
      ['sample_1','sample_2','evidence_fields','both_selected'],
      [[a,b,';'.join(sorted(evidence)),int(a in selected and b in selected)]
       for (a,b),evidence in sorted(edges.items())])
write('family_group_size_counts.tsv',['selected_group_size','groups','participants'],
      [[size,sum(v==size for v in sizes.values()),size*sum(v==size for v in sizes.values())]
       for size in sorted(set(sizes.values()))])

summary=[]
for pop in ['AFR','AMR','EAS','EUR','SAS']:
    members=[i for i in iids if panel[i]['super_pop']==pop]
    summary.append([pop,len(members),len({groups[i] for i in members}),
                    sum(sizes[groups[i]]>1 for i in members)])
expected={'AFR':660,'AMR':347,'EAS':504,'EUR':503,'SAS':489}
if {r[0]:r[1] for r in summary} != expected:
    raise ValueError('Unexpected population counts')
write('family_group_population_summary.tsv',
      ['super_population','participants','represented_groups','participants_in_multi_person_groups'],summary)

multi=[members for members in components.values() if len(members)>1]
mixed=sum(len({panel[i]['super_pop'] for i in members})>1 for members in components.values())
sources={str(path):hashlib.sha256(path.read_bytes()).hexdigest() for path in [psam,panel_path,ped_path]}
(out/'family_group_provenance.json').write_text(json.dumps({
    'source_SHA256':sources,
    'policy':'Connected components of named pedigree links and shared nonmissing family IDs across the complete pedigree, including paths through nonselected individuals.',
    'participants':2503,'groups':len(components),'multi_person_groups':len(multi),
    'participants_in_multi_person_groups':sum(map(len,multi)),
    'largest_selected_group':max(sizes.values()),'mixed_super_population_groups':mixed,
    'interpretation':'Conservative splitting constraints; not genetic relatedness estimates. No samples removed and no data split chosen.'
},indent=2))

print('PASS: all 2,503 participants matched to population and pedigree records.')
print(f'Family groups: {len(components)}')
print(f'Groups containing multiple selected participants: {len(multi)}')
print(f'Participants in those groups: {sum(map(len,multi))}')
print(f'Largest selected group: {max(sizes.values())}')
print(f'Groups spanning multiple super-populations: {mixed}')
print('\nPopulation summary:')
for row in summary:
    print('\t'.join(map(str,row)))
print('\nPASS: documented edges and shared-family constraints reconciled.')
print('No samples removed; no training/test split or model fitting performed.')
print('Pedigree grouping does not establish genetic unrelatedness.')
print(f'Saved: {out}')

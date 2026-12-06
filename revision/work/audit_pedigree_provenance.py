"""Read-only independent graph reconstruction of stored pedigree constraints."""
from pathlib import Path
from collections import defaultdict,Counter,deque
import csv,json,re,hashlib
P=Path(r'C:\BRCA_November2026');O=Path(__file__).resolve().parents[1]/'outputs/Pedigree_Audit_2026_12_05';O.mkdir(exist_ok=True)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
 with p.open(newline='') as f:
  r=csv.DictReader(f,delimiter='\t');r.fieldnames=[h.strip() for h in r.fieldnames];return list(r)
ped=P/'metadata/1000G_phase3_pedigree.ped';rows=read(ped);records={r['Individual ID'].strip():r for r in rows};assert len(records)==len(rows)
stored=read(P/'metadata/ML/primary_family_groups.tsv');sel={r['IID'] for r in stored};assert len(sel)==2503
prov=json.loads((P/'metadata/ML/family_group_provenance.json').read_text())
for oldpath,digest in prov['source_SHA256'].items():
 relative=oldpath.split('/BRCA_October26/')[1];assert sha(P/relative)==digest,relative
fields=['Paternal ID','Maternal ID','Siblings','Second Order','Third Order','Children']
g=defaultdict(set);evidence=defaultdict(set);families=defaultdict(list)
def edge(a,b,field):
 if a!=b:g[a].add(b);g[b].add(a);evidence[tuple(sorted((a,b)))].add(field)
for i,r in sorted(records.items()):
 g[i]
 f=r['Family ID'].strip()
 if f not in ('','0','.','NA','-9'):families[f].append(i)
 for field in fields:
  for other in set(re.findall(r'(?:HG|NA)\d+',r.get(field) or '')):edge(i,other,field)
for members in families.values():
 for i in members[1:]:edge(members[0],i,'Shared Family ID')
def components(graph,allowed):
 mapping={};members=[]
 for start in sorted(allowed):
  if start in mapping:continue
  queue=[start];seen={start}
  while queue:
   cur=queue.pop()
   for nxt in graph[cur]:
    if nxt in allowed and nxt not in seen:seen.add(nxt);queue.append(nxt)
  for x in seen:mapping[x]=len(members)
  members.append(seen)
 return mapping,members
mapping,full=components(g,set(g));selectedcomponents=defaultdict(set)
for i in sel:selectedcomponents[mapping[i]].add(i)
computed={i:'FG_'+min(s) for s in selectedcomponents.values() for i in s}
assert all(computed[r['IID']]==r['FAMILY_GROUP'] for r in stored)
sizes=Counter(map(len,selectedcomponents.values()));assert sum(sizes.values())==1822
direct,directgroups=components(g,sel)
bridged=[s for s in selectedcomponents.values() if len({direct[i] for i in s})>1]
coparents=[]
for child,r in records.items():
 dad=r['Paternal ID'].strip();mum=r['Maternal ID'].strip()
 if dad in sel and mum in sel and dad!=mum:
  assert computed[dad]==computed[mum]
  coparents.append((child,dad,mum,int(child in sel),computed[dad]))
cohortfamilies=defaultdict(set)
for r in stored:cohortfamilies[r['FAMILY_GROUP']].add(r['SUPERPOP'])
assert all(len(s)==1 for s in cohortfamilies.values())
def write(name,headers,rows):
 with (O/name).open('w',newline='') as f:w=csv.writer(f,delimiter='\t');w.writerow(headers);w.writerows(rows)
write('group_size_distribution.tsv',['selected_group_size','groups','participants'],[[n,sizes[n],n*sizes[n]] for n in sorted(sizes)])
write('group_membership.tsv',list(stored[0]),[[r[k] for k in stored[0]] for r in stored])
write('co_parent_connections.tsv',['child','father','mother','child_selected','family_group'],coparents)
write('external_linked_groups.tsv',['family_group','selected_members','external_graph_members','selected_induced_components'],[[computed[min(s)],';'.join(sorted(s)),';'.join(sorted(full[mapping[min(s)]]-sel)),len({direct[i] for i in s})] for s in sorted(selectedcomponents.values(),key=min) if full[mapping[min(s)]]-sel])
report=dict(status='All 2503 stored memberships reproduced exactly by independent graph traversal',pedigree_source_url='https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20200731.ALL.ped',source_filename_version='integrated_call_samples_v3.20200731.ALL.ped',download_date_from_log='2026-10-07',pedigree_sha256=sha(ped),pedigree_records=len(records),graph_nodes=len(g),selected_participants=len(sel),groups=len(selectedcomponents),group_size_distribution=dict(sorted(sizes.items())),multimember_groups=sum(v for n,v in sizes.items() if n>1),selected_induced_graph_groups=len(directgroups),groups_merged_via_external_paths=len(bridged),groups_containing_external_nodes=sum(bool(full[k]-sel) for k in selectedcomponents),coparent_records_with_both_parents_selected=len(coparents),coparent_records_with_unselected_child=sum(not r[3] for r in coparents),NA20318_selected='NA20318' in sel,NA20317_selected='NA20317' in sel,maternal_pair_records={i:records[i] for i in ['NA20317','NA20318']},algorithm='Connected components of all named parent, sibling, second-order, third-order and child links plus shared nonmissing family IDs. Complete pedigree graph formed before restriction to selected participants. Co-parents connect via shared children; spouses are split constraints, not assertions of blood relationship.',kinship_evidence='No independent genotype-based kinship calculation found in searched project scripts/logs; graph consistency checks are not genomic kinship checks.',source_files={str(p.relative_to(P)):sha(p) for p in [ped,P/'scripts/07_get_pedigree.sh',P/'logs/07_get_pedigree.log',P/'scripts/64_prepare_family_groups.py',P/'metadata/ML/primary_family_groups.tsv',P/'scripts/11_remove_documented_child.sh']})
assignments=read(P/'metadata/ML/splits/sample_split_assignments.tsv')
constraints=defaultdict(set)
for r in assignments:
 assert computed[r['IID']]==r['FAMILY_GROUP']
 constraints[r['FAMILY_GROUP']].add((r['PARTITION'],r['TRAINING_VALIDATION_FOLD']))
assert len(constraints)==1822 and all(len(v)==1 for v in constraints.values())
report['original_split_and_five_validation_folds_keep_all_groups_intact']=True
(O/'audit.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:v for k,v in report.items() if k not in ['maternal_pair_records','source_files']},indent=2))

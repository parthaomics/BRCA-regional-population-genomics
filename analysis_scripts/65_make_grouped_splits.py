from pathlib import Path
from collections import defaultdict
import argparse, csv, hashlib, json, random

parser=argparse.ArgumentParser()
parser.add_argument('--project',default='/mnt/c/BRCA_October26')
parser.add_argument('--out',default=None)
args=parser.parse_args()
p=Path(args.project)
out=Path(args.out) if args.out else p/'metadata/ML/splits'
out.mkdir(parents=True,exist_ok=True)
source=p/'metadata/ML/primary_family_groups.tsv'
with source.open(newline='') as f:
    rows=list(csv.DictReader(f,delimiter='\t'))
if len(rows)!=2503 or len({r['IID'] for r in rows})!=2503:
    raise ValueError('Expected 2,503 unique participants')
if any(r['IID']=='NA20318' for r in rows):
    raise ValueError('Excluded participant present')
groups=defaultdict(list)
for r in rows:
    groups[r['FAMILY_GROUP']].append(r)
for group,members in groups.items():
    if len({r['SUPERPOP'] for r in members})!=1:
        raise ValueError('This splitter requires population-homogeneous groups')
    if any(int(r['SELECTED_GROUP_SIZE'])!=len(members) for r in members):
        raise ValueError('Incorrect family-group size')
counts={pop:sum(r['SUPERPOP']==pop for r in rows) for pop in ['AFR','AMR','EAS','EUR','SAS']}
if counts!={'AFR':660,'AMR':347,'EAS':504,'EUR':503,'SAS':489}:
    raise ValueError('Unexpected population counts')

# Population-stratified, group-preserving allocation using largest groups
# first. Randomise equal-size groups and tied bin choices using a fixed seed.
# No genotype, annotation, model performance or outcome beyond population
# labels is read. This is a specified greedy splitter, not StratifiedGroupKFold.
def allocate(group_map,seed):
    rng=random.Random(seed)
    assigned={}
    for pop in ['AFR','AMR','EAS','EUR','SAS']:
        pool=sorted(g for g,m in group_map.items() if m[0]['SUPERPOP']==pop)
        rng.shuffle(pool)
        pool.sort(key=lambda g:len(group_map[g]),reverse=True)
        sizes=[0]*5
        for group in pool:
            candidates=[i for i,n in enumerate(sizes) if n==min(sizes)]
            chosen=rng.choice(candidates)
            assigned[group]=chosen
            sizes[chosen]+=len(group_map[group])
    return assigned

outer_seed=20261009
cv_seed=20261010
outer=allocate(groups,outer_seed)
test_groups={g for g,bin_number in outer.items() if bin_number==0}
training_groups={g:m for g,m in groups.items() if g not in test_groups}
cv=allocate(training_groups,cv_seed)
train=[r for r in rows if r['FAMILY_GROUP'] not in test_groups]
test=[r for r in rows if r['FAMILY_GROUP'] in test_groups]
if not train or not test or set(r['IID'] for r in train)&set(r['IID'] for r in test):
    raise ValueError('Invalid training/test partition')
if len(train)+len(test)!=2503:
    raise ValueError('Partition does not cover cohort')
if not 0.18<=len(test)/2503<=0.22:
    raise ValueError('Test fraction is outside the specified 18–22% tolerance')

assignment_header=['FID','IID','POP','SUPERPOP','FAMILY_GROUP','SELECTED_GROUP_SIZE','PARTITION','TRAINING_VALIDATION_FOLD']
assignments=[]
for r in rows:
    partition='test' if r['FAMILY_GROUP'] in test_groups else 'train'
    fold=None if partition=='test' else cv[r['FAMILY_GROUP']]+1
    assignments.append([r['FID'],r['IID'],r['POP'],r['SUPERPOP'],r['FAMILY_GROUP'],int(r['SELECTED_GROUP_SIZE']),partition,fold])

def write(path,header,data):
    with path.open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(header);w.writerows(data)

path=out/'sample_split_assignments.tsv'
if path.exists():
    with path.open(newline='') as f:
        previous=list(csv.reader(f,delimiter='\t'))
    expected=[assignment_header]+[[str(v) if v is not None else '' for v in row] for row in assignments]
    if previous!=expected:
        raise ValueError('Existing assignments differ; refusing to replace a previously frozen split')
write(path,assignment_header,assignments)

def keep(name,members):
    with (out/name).open('w') as f:
        for r in members:
            f.write(f"{r['FID']}\t{r['IID']}\n")

keep('keep_train.txt',train)
keep('keep_test.txt',test)
summary=[]
def summarise(stage,subset,members):
    for pop in ['ALL','AFR','AMR','EAS','EUR','SAS']:
        subset_rows=members if pop=='ALL' else [r for r in members if r['SUPERPOP']==pop]
        summary.append([stage,subset,pop,len(subset_rows),len({r['FAMILY_GROUP'] for r in subset_rows})])

summarise('Holdout','train',train)
summarise('Holdout','test',test)
all_train_ids={r['IID'] for r in train}
test_ids={r['IID'] for r in test}
validation_ids=[]
for fold in range(5):
    valid=[r for r in train if cv[r['FAMILY_GROUP']]==fold]
    fit=[r for r in train if cv[r['FAMILY_GROUP']]!=fold]
    vi={r['IID'] for r in valid};fi={r['IID'] for r in fit}
    vg={r['FAMILY_GROUP'] for r in valid};fg={r['FAMILY_GROUP'] for r in fit}
    if vi&fi or vg&fg or vi|fi!=all_train_ids or (vi|fi)&test_ids:
        raise ValueError('Cross-validation leakage or coverage failure')
    if {r['SUPERPOP'] for r in valid}!=set(counts) or {r['SUPERPOP'] for r in fit}!=set(counts):
        raise ValueError('Population missing from a validation or fitting fold')
    validation_ids.extend(vi)
    keep(f'keep_cv{fold+1}_fit.txt',fit)
    keep(f'keep_cv{fold+1}_validation.txt',valid)
    summarise(f'CV fold {fold+1}','fit',fit)
    summarise(f'CV fold {fold+1}','validation',valid)
if len(validation_ids)!=len(all_train_ids) or set(validation_ids)!=all_train_ids:
    raise ValueError('Training participant does not appear exactly once in validation')
if {r['FAMILY_GROUP'] for r in train}&{r['FAMILY_GROUP'] for r in test}:
    raise ValueError('Family crosses training/test boundary')

summary_header=['Stage','Subset','Super-population','Participants','Family groups']
write(out/'split_population_counts.tsv',summary_header,summary)
population_rows=[]
for pop in sorted({r['POP'] for r in rows}):
    members=[r for r in rows if r['POP']==pop]
    ntrain=sum(r['FAMILY_GROUP'] not in test_groups for r in members)
    population_rows.append([pop,members[0]['SUPERPOP'],len(members),ntrain,len(members)-ntrain])
write(out/'individual_population_split_counts.tsv',['Population','Super-population','Total','Train','Test'],population_rows)

specs=[
    {'name':'Validation counts','headers':summary_header,'rows':summary},
    {'name':'Sample assignments','headers':['FID','IID','Population','Super-population','Family group','Selected group size','Partition','Training validation fold'],'rows':assignments},
    {'name':'Population counts','headers':['Population','Super-population','Total','Train','Test'],'rows':population_rows}
]
(out/'workbook_data.json').write_text(json.dumps(specs,allow_nan=False))
policy={
 'outer_seed':outer_seed,'training_cv_seed':cv_seed,'fixed_outer_test_bin':0,
 'allocation':'Within each super-population, shuffle groups with the fixed seed, sort descending by selected group size, then allocate each intact group to a currently smallest bin; tied bins selected randomly using the same generator.',
 'outer_design':'Five balanced bins; bin 0 is the held-out test set, specified before model evaluation. Other bins form training cohort.',
 'cross_validation':'Five new bins of training groups only. Each bin is validation once; remaining training bins are used for fitting.',
 'participants':2503,'training_participants':len(train),'test_participants':len(test),
 'test_fraction':len(test)/2503,'family_groups':len(groups),
 'source_SHA256':hashlib.sha256(source.read_bytes()).hexdigest(),
 'interpretation':'Conservative pedigree grouping does not establish genetic unrelatedness. No model fitted and no test-set performance examined. Reuse assignments across models; all learned preprocessing and tuning must occur within each training fold.'
}
(out/'split_policy.json').write_text(json.dumps(policy,indent=2))
print(f'Training participants: {len(train)}')
print(f'Held-out test participants: {len(test)} ({len(test)/2503:.2%})')
print(f'Training groups: {len(training_groups)}; test groups: {len(test_groups)}')
print('\nHoldout counts:')
for r in summary:
    if r[0]=='Holdout': print('\t'.join(map(str,r)))
print('\nValidation-fold counts:')
for r in summary:
    if r[0]!='Holdout' and r[1]=='validation' and r[2]=='ALL': print('\t'.join(map(str,r)))
print('\nPASS: no family group crosses the training/test boundary or any fitting/validation boundary.')
print('PASS: every training participant is validation exactly once; test participants never enter CV.')
print('Assignments are fixed before genotype export, model tuning or test evaluation.')
print('No genotype data read, no model fitted and no participant removed.')
print(f'Saved: {out}')

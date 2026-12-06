from pathlib import Path
import hashlib,json
r=Path(__file__).resolve().parents[1]
m=json.loads((r/'revision/source_manifest.json').read_text())
for x in m['files']:
 p=r/x['path'];h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 assert p.stat().st_size==x['bytes'] and h.hexdigest()==x['sha256'],x['path']
print('PASS: revision file hashes:',len(m['files']))
print('Internal package-integrity check; independent reviewer verification pending.')

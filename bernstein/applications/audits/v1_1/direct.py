# Run from applications with PYTHONPATH set to include this directory.
import forge22 as F, gzip,json,tempfile
from pathlib import Path
records=json.loads(gzip.decompress((F.base/'forge22.json.gz').read_bytes()))[0]
G=F.build(F.base)
assert [F.P[j] for j in F.C[:6]]==[(5,5,12),(5,12,5),(12,5,5),(6,6,10),(6,10,6),(10,6,6)]
print('Standard Gram enclosure, order',len(G),'and 153-label and 210-label integer congruences passed.')
with tempfile.TemporaryDirectory() as d:
 exe=F.compile_solver(Path(d))
 for k,b,dep,exp,_,_ in sorted(records,key=lambda t:t[3][0]):
  if exp[0]>50_000_000: continue
  keys=F.inputs_for(k,b)
  assert set(keys)=={k+64*j for j in range(1<<(b-6))}
  jobs,left=F.launch(exe,G,keys,b,dep,3)
  sig=F.signature(jobs)
  assert not left and all(t[1]==0 for t in jobs.values()) and sig==exp and sig[1]<dep
  print('Closed',k,'prefixes',len(keys),'visits',sig[0],'peak',sig[1],'cap',dep,'matched',sig[2],flush=True)

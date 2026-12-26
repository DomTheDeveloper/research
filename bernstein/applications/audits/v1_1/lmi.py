"""Run in applications/kernel2 with PYTHONPATH=. and no -O option."""
import records,sys
from pathlib import Path
sys.path.insert(0,str(Path.cwd().parent))
import forge_centre
n=0
for k in (31,59,63):
    for i,(s,rec,v,z) in enumerate(records.b_records(k)):
        if rec[0]!='lmi':continue
        assert (v,z)==(0,0)
        assert records.build_record(s,rec)==('lmi',True)
        assert forge_centre.definite(forge_centre.form(s,rec[1],rec[2]))
        print("Word",k,"record",i,"passed both direct integer congruence checks.",flush=True)
        n+=1
assert n==9 and __debug__
print('All nine direct certificates passed. Both drivers use FLINT.')

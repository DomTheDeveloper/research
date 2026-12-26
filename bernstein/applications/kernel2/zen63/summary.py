import json,collections,statistics as st,sys
for path in sys.argv[1:]:
    rows=[json.loads(l) for l in open(path)]
    if not rows: continue
    print(path)
    sums={k:[0]*3 for k in ('stock','fast')}
    for key in sorted(set(x['group'] for x in rows)):
        g=[x for x in rows if x['group']==key]
        if len(set((x['tasks_sha256'],x['gram_sha256']) for x in g))!=1: raise ValueError('input mismatch')
        if any(x['status']!='exhausted' for x in g): raise ValueError('not exhausted')
        vals={}
        for k in sums:
            r=[x for x in g if x['variant']==k]
            if not r: raise ValueError('missing variant '+key)
            if len(set(x['visits'] for x in r))!=1: raise ValueError('unstable')
            vals[k]=[st.median(x[m] for x in r) for m in ('visits','cpu_ns','wall_ns')]
            sums[k]=[a+b for a,b in zip(sums[k],vals[k])]
        print(key,vals,round(vals['stock'][1]/vals['fast'][1],2),'CPU x')
    print('Sum of per-group medians:')
    for k,(v,t,w) in sums.items(): print(k,'visits',v,'CPU ns',t,'wall ns',w,'ns/visit',round(t/v,2),round(w/v,2))
    print('CPU and wall ratios',*[round(sums['stock'][i]/sums['fast'][i],3) for i in (1,2)])

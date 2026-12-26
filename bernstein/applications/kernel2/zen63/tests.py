"""Differential search, cache, and fail-closed controls. Run from kernel2."""
from pathlib import Path
import os, tempfile, subprocess, hashlib, struct, sys
from plan63 import HOME, check
def run(binary,req,trace=False,fail=False):
    env=dict(os.environ)
    for k in ['KERNEL2_TRACE','KERNEL2_H']: env.pop(k,None)
    if trace: env['KERNEL2_TRACE']='1'
    p=subprocess.run([HOME/'bin'/binary,'G0.bin'],input=req.encode(),capture_output=True,env=env)
    check(bool(p.returncode)==fail,'exit code',binary,p.stderr[-120:])
    return p.stdout,b''.join(l for l in p.stderr.splitlines(keepends=True) if l.startswith(b'T '))
root='0'*6+'*'*147
for v in ['same','stock']:
    res,_=run(v,'self '+root+' 2000000\n')
    check(res==b'R self 6677 0 56 0\n',res)
print('stock/same class 0 self-test 6677 OK',flush=True)
work=Path(sys.argv[1]) if len(sys.argv)>1 else HOME/'inputs'
req=''
for j,g in enumerate(['r7546','r10000','r7546']):
    cube=(work/(g+'.in')).read_text().split()[1]
    req+='%d %s 8192 %s\n'%(j,cube,work/(g+'.bin'))
for x,y in [('stock','same'),('fullrow','fast')]:
    a,b=run(x,req,True)
    c,d=run(y,req,True)
    check(a==c and b==d and len(b.splitlines())>=24576,'trace',x,y)
    print(x,y,'matched',len(b.splitlines()),'tests plus residual lists over three Gram loads',hashlib.sha256(b).hexdigest(),flush=True)
with tempfile.TemporaryDirectory() as tmp:
    path=Path(tmp)/'control'
    fixed='1'*153
    for v in ['stock','fast','same']:
        for diag,status in [(0.0625,2),(0.0625-2**-30,2),(0.0625-2**-27,0),(0.15,2)]:
            buf=bytearray(309*309*8)
            for i in range(309): struct.pack_into('<q',buf,(309*i+i)*8,int((1 if i<306 else diag)*2**48))
            path.write_bytes(buf)
            out,_=run(v,'n %s 20 %s\n'%(fixed,path))
            check(int(out.split()[3])==status,'synthetic target',diag,v,out)
            if status==2:check(out.splitlines()[1]==('r '+fixed).encode(),'residual')
        buf[8]=1
        path.write_bytes(buf)
        run(v,'n %s 20 %s\n'%(fixed,path),fail=True)
    print('All three binaries passed target boundary, full-word residual and asymmetry controls.')

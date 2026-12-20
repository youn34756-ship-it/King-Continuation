"""Negative controls, each in a disposable directory."""
import tempfile, pathlib, subprocess, struct,os
exe=pathlib.Path('verify').resolve()
trial=pathlib.Path('trials/475.bin').read_bytes()
stride=4+4*969*8
def run(case,trial,expected):
    with tempfile.TemporaryDirectory() as td:
        path=pathlib.Path(td)/'trials'
        path.mkdir()
        (path/'475.bin').write_bytes(trial)
        p=subprocess.run([exe,'475'],cwd=td,env=dict(os.environ,OMP_NUM_THREADS='1'),capture_output=True,text=True)
        if p.returncode!=expected: raise RuntimeError(case+' unexpected status '+str(p.returncode))
        print(case,p.returncode,p.stderr.strip() if expected else p.stdout.strip())
run('baseline',trial,0)
for label,offset in [('center',4),('seam',stride*32+4),('derivative',stride*18+4+8*153),('auxiliary',stride*20+4+8*969*3)]:
    b=bytearray(trial)
    struct.pack_into('d',b,offset,struct.unpack_from('d',trial,offset)[0]+.01)
    run(label,b,1)
run('missing-final-step',trial[:-stride],1)
run('NaN',trial[:4]+struct.pack('d',float('nan'))+trial[12:],1)
b=bytearray(trial)
off=stride*60+4+8*969*3
struct.pack_into('d',b,off,struct.unpack_from('d',trial,off)[0]+.01)
run('outer-auxiliary-small',b,0)

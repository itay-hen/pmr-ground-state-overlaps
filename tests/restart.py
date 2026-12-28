"""Compare exact CSV bytes after restarting the unmodified PMR sweep."""
from pathlib import Path
import tempfile, subprocess, hashlib, json
root=Path(__file__).resolve().parents[1]
with tempfile.TemporaryDirectory() as f:
    folder=Path(f)
    old=folder/'original';new=folder/'restart'
    for src,dest in [('ddwords/main.cpp',old),('ddwords/checkpoint.cpp',new)]:
        subprocess.run(['c++','-O3','-std=c++20',root/src,'-o',dest],check=True)
    for i in range(6):
        args=list(map(str,[6,6,32,32,.8,'quadrants',128,512,i,177300+i]))
        prefix=folder/str(i)
        expected=subprocess.run([old,*args],check=True,capture_output=True)
        call=[new,*args,prefix]
        for n in [53,151,72]:
            subprocess.run([*call,str(n)],check=True)
            # A crash might leave uncommitted bytes after the saved offset.
            with prefix.with_suffix('.partial').open('ab') as h:h.write(b'incomplete row')
        subprocess.run(call,check=True)
        actual=prefix.with_suffix('.csv').read_bytes()
        assert actual==expected.stdout
        assert prefix.with_suffix('.log').read_bytes().split()[-1]==expected.stderr.split()[-1]
        print('start',i,'byte-identical',hashlib.sha256(actual).hexdigest(),flush=True)

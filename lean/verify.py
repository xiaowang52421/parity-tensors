"""Run from a Mathlib environment, e.g. lake env python -B path/to/verify.py."""
import pathlib
import re
import subprocess
import sys

base = pathlib.Path(__file__).resolve().parent
allowed = {'propext', 'Classical.choice', 'Quot.sound'}
files = {'RankLock': 4, 'Matching': 2, 'Occupation': 1, 'Obstructions': 5,
         'Balance': 5, 'Fibres': 11, 'RowEstimates': 3}
lean = sys.argv[1] if len(sys.argv)>1 else 'lean'

def execute(*args):
    out = subprocess.run([lean,*args], check=False, encoding='utf-8',
                         stdout=subprocess.PIPE)
    log = out.stdout
    print(log,end='',flush=True)
    out.check_returncode()
    return log

def verify():
    execute('--version')
    if {p.stem for p in base.glob('*.lean')} != set(files):
        raise ValueError('Unexpected file list')
    for name, count in files.items():
        path = base/(name+'.lean')
        src = path.read_text(encoding='utf-8')
        namespace, = re.findall(r'^namespace (\w+)',src,re.M)
        thms = re.findall(r'^theorem (\w+)',src,re.M)
        prints = re.findall(r'^#print axioms (\w+)',src,re.M)
        if thms != prints or len(thms)!=count or re.search(r'\b(axiom|admit|sorry)\b',src):
            raise ValueError(name+' declaration audit')
        log = execute('-j2',str(path))
        if 'warning:' in log:
            raise ValueError(name+' inspect warning')
        records = re.findall(r"'([\w.]+)' (?:does not depend on any axioms|depends on axioms:\s*\[([^\]]*)\])",log)
        if [k for k,_ in records] != [namespace+'.'+t for t in thms]:
            raise ValueError(name+' report names')
        for k, deps in records:
            extra = {v.strip() for v in deps.split(',') if v.strip()} - allowed
            if extra:
                raise ValueError((k,extra))
    print('OK',sum(files.values()),'theorems')

if __name__ == '__main__':
    verify()

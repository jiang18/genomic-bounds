"""Check totals separately using a k-way merge and the standard library."""
import csv,heapq,hashlib,struct,math
from pathlib import Path
refs=list(csv.DictReader(open('checksums.csv')))
spectra=[]
M=0
for i,row in enumerate(refs,1):
    raw=Path(f'parts/{i}').read_bytes()
    assert hashlib.sha256(raw).hexdigest()==row['prefix_sha256']
    m,q=struct.unpack_from('<II',raw)
    spectra.append(struct.unpack_from(f'<{q}f',raw,16))
    M+=m
assert M==7356518 and len(spectra)==591
targets=list(csv.DictReader(open('summary.csv')))
last=max(x[-1] for x in spectra)
total=0
for k,v in enumerate(heapq.merge(*spectra,reverse=True),1):
    total+=v
    if total>=int(targets[0]['percent'])*M/100:
        row=targets.pop(0)
        assert int(row['pooled'])==k and v>last
        print(row['percent'],k,v,'verified')
        if not targets:break
assert not targets
# Full-spectrum participation ratio bounded by the residual trace in each block.
sq=math.fsum(y*y for x in spectra for y in x)
upper=M*M/sq
lower=M*M/(sq+last*(M-math.fsum(map(math.fsum,spectra))))
print('Participation ratio lower, upper',lower,upper)

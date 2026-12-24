"""Run from the extracted analysis directory with Python 3.10+ and NumPy."""
from pathlib import Path
import csv, struct, hashlib
import numpy as np

def write_table(path, rows):
    with open(path,'w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)

def read_data():
    rows=list(csv.DictReader(open('parts/0'),delimiter='\t'))
    assert len(rows)==591
    spectra=[]
    checks=[]
    for j,row in enumerate(rows,1):
        assert j==int(row['Block'])
        data=Path(f'parts/{j}').read_bytes()
        m,n,tr,cut=struct.unpack_from('<iiff',data)
        assert m==int(row['NumSnps'])==int(row['EndSnpIdx'])-int(row['StartSnpIdx'])+1
        a=np.frombuffer(data,'<f4',offset=16).astype(np.float64)
        assert n==len(a) and np.all(a>0) and np.all(np.diff(a)<=0)
        assert abs(cut-.995)<1e-6 and abs(tr/m-1)<0.001
        assert abs(a.sum()/tr-.995)<.0001
        spectra.append(a)
        row.update(header_trace=tr,retained=n,retained_fraction=n/m,smallest_retained=a[-1],
                   retained_sum=a.sum(),fraction_of_m=a.sum()/m)
        checks.append(dict(block=j,prefix_sha256=hashlib.sha256(data).hexdigest()))
    write_table('checksums.csv',checks)
    return rows,spectra

def run():
    rows,arr=read_data()
    m=np.array([int(r['NumSnps']) for r in rows])
    assert sum(m)==7356518
    tr=np.array([r['header_trace'] for r in rows])
    x=np.concatenate(arr)
    owners=np.repeat(np.arange(len(arr)),[len(a) for a in arr])
    order=np.argsort(-x,kind='stable')
    eig=x[order]
    cs=eig.cumsum()
    caps=np.array([a[-1] for a in arr])
    print('blocks, SNPs, header sum, retained count, retained sum',len(rows),m.sum(),tr.sum(),len(x),cs[-1])
    print('max possible omitted',caps.max(),'block',caps.argmax()+1)
    print('fraction retained (pooled, mean block)',len(x)/m.sum(),np.mean([r['retained_fraction'] for r in rows]))
    # Equal-block weighting is a different target. Bound any effect of missing eigenvalues.
    eq=np.sort(x/m[owners])[::-1]
    eqcs=eq.cumsum()
    residual=1-np.array([a.sum() for a in arr])/m
    maxeq=caps/m
    assert np.all(residual>0)
    # Extreme concentration of each missing tail under its own maximum value
    nf=np.floor(residual/maxeq).astype(int)
    eqmin=np.sort(np.r_[eq,np.repeat(maxeq,nf),residual-maxeq*nf])[::-1].cumsum()
    out=[]
    for pct in [90,95,98,99]:
        p=pct/100
        k=int(np.searchsorted(cs,p*m.sum()))+1
        h=int(np.searchsorted(cs,p*tr.sum()))+1
        by_block=np.bincount(owners[order[:k]],minlength=len(arr))
        local=np.array([np.searchsorted(a.cumsum(),p*b)+1 for a,b in zip(arr,m)])
        for i,row in enumerate(rows):
            row[f'local_EIG{pct}']=local[i]
            row[f'pooled_EIG{pct}_contribution']=by_block[i]
        assert by_block.sum()==k<=local.sum()
        assert cs[k-2]<p*m.sum()<=cs[k-1]
        out.append(dict(percent=pct,pooled=k,pooled_percent_of_snps=100*k/m.sum(),
                        sum_local=local.sum(),difference=local.sum()-k,
                        equal_block_min=int(np.searchsorted(eqmin,p*len(arr)))+1,
                        equal_block_max=int(np.searchsorted(eqcs,p*len(arr)))+1,
                        full_trace=m.sum(),last_included=eig[k-1],max_omitted_bound=caps.max(),
                        truncation_safe=bool(eig[k-1]>=caps.max()),
                        pooled_header_trace=h,header_trace=tr.sum(),
                        trace_before=cs[k-2],trace_at=cs[k-1]))
        print(out[-1])
    write_table('summary.csv',out)
    write_table('blocks.csv',rows)
if __name__=='__main__':run()

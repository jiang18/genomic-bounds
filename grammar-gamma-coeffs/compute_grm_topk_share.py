#!/usr/bin/env python3
"""Share of GRM eigenvalue mass in the top-k eigenvalues for the QC-ed chip panels (Discussion Section 5.3).

Usage (from grammar-gamma-coeffs/):
  python compute_grm_topk_share.py . analysis_outputs/grammar_gamma/qc/chinese_holstein_auto_qc \
      analysis_outputs/grammar_gamma/qc/karacabey_merino_auto_qc analysis_outputs/grammar_gamma/qc/german_holstein_qc
Reported (Dec 2026): top-20 shares 22.3% (Chinese Holstein), 14.4% (German Holstein), 24.8% (Karacabey Merino).
"""
import sys,numpy as np
sys.path.insert(0,sys.argv[1]); from compute_grammar_gamma_coeffs import BedReader, build_grm
for name in sys.argv[2:]:
    from pathlib import Path; r=BedReader(Path(name)); g,_,_=build_grm(r,1024); d=np.sort(np.linalg.eigvalsh(g))[::-1]; d=d[d>1e-10]; c=np.cumsum(d)/d.sum()
    print(name.split('/')[-1], 'N',r.n_samples,'M',r.n_variants, 'top-k share %:',{k:round(100*c[k-1],1) for k in (1,3,5,10,20,50)},
          'modes for 50/90/98%:',[int(np.searchsorted(c,x)+1) for x in (.5,.9,.98)], flush=True)

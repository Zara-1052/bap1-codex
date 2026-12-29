# reviews/audit_primary/verify.py
"""Catch reportable sign, assignment, interval and denominator discrepancies."""
from pathlib import Path
import hashlib
import numpy as np
import pandas as pd
from itertools import product

ROOT=Path(__file__).resolve().parent


def data(filename):
    return pd.read_csv(ROOT/filename,sep='\t')


def verify():
    a=data('assignments.tsv')
    s=data('transfer.tsv').set_index(['mode','arm','label','item'])
    v=['value','M1','M2','F1','F2']
    assert len(a)==96 and a.groupby(['mode','arm','label','pair']).size().eq(2).all()
    assert s.index.is_unique
    for mode,label in product(['core','common','raw'],['all','strong']):
        left,right,diff=[s.loc[mode,k,label] for k in ['KR','Ac','KR_minus_Ac']]
        np.testing.assert_allclose(diff[v],left[v]-right[v],atol=1.e-8)
        for arm,result in [('KR',left),('Ac',right)]:
            sub=a[(a['mode']==mode)&(a.arm==arm)&(a.label==label)]
            names=result.index
            assert sub[names].notna().all().all()
            per=sub.groupby('pair')[names].mean().T
            np.testing.assert_allclose(per[v[1:]],result[v[1:]],atol=1.e-8)
            if label=='strong':
                for k in ['T','M','H','EM']:
                    np.testing.assert_allclose(sub[k+'_d_fav']-sub[k+'_d_other'],sub[k+'_d_gap'],atol=1.e-8)
                    np.testing.assert_allclose((sub[k+'_d_fav']+sub[k+'_d_other'])/2,sub[k+'_d_mean'],atol=1.e-8)
            elif mode=='core':
                assert (result.loc[['T_d_slope','EM_d_slope'],v]<0).all().all()
                assert ((1 if arm=='Ac' else -1)*result.loc[['T_d_mean','EM_d_mean'],v]>0).all().all()
    print('Passed weighted contrasts, named pool, and side-to-gap identities.')
    u=data('unknown.tsv')
    assert len(u)==40 and (u.lo<=u.motif_lo).all() and (u.motif_hi<=u.hi).all()
    assert u[u.field!='M_minus_halfT'].hi.lt(0).all()
    print('Passed range assumptions.')
    b=data('balance.tsv')
    t=data('recount.tsv')
    print(t.groupby('mode')[['adult_KR','adult_Ac','difference']].mean().to_string())
    z=b[(b['mode']=='core')&(b.endpoint=='total_adult_ctrl')]
    assert len(z)==8
    print('Control level difference, maximal common monotone fitted gap, observed mutant gap')
    c=z.KR_mean.mean()-z.Ac_mean.mean()
    print(c,z.max_cdf_distance.mean()*100,c+t[t['mode']=='core'].difference.mean())
    x=data('agreement_sites.tsv')
    y=data('agreement.tsv')
    assert len(x)==8 and len(y)==34
    assert (x.both_negative+x.both_positive+x.opposed==x.no_tie).all()
    assert (x.no_tie+x.one_or_two_ties==x.sites).all()
    np.testing.assert_allclose((x.both_negative+x.both_positive)/x.no_tie,x.same_given_nonzero)
    for d in [1,3]:
        sub=y[y.depth==d].set_index('metric')
        np.testing.assert_allclose(sub['mean'],x[x.depth==d][sub.index].mean(),atol=1.e-8)
    print('Passed all denominator and averaging checks.')
    for file in sorted(ROOT.glob('*.py'))+sorted(ROOT.glob('*.tsv')):
        print(hashlib.sha256(file.read_bytes()).hexdigest(),file.name)


if __name__=='__main__':
    verify()

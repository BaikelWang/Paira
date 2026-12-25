"""Diverse hypotheses for X-ray PDF comparisons. No assignment uses the proxies."""
from collections import Counter
from hashlib import sha256
import math
import zlib
import numpy as np


def ratio(text, n):
    """Use expanded model populations, including occupancies, not formula spelling."""
    atoms=text.split("\natoms\n")[-1].splitlines()[::6]
    if len(atoms)!=n:raise ValueError("atom count disagrees with indexed model")
    counts=Counter()
    for atom in atoms:
        values=atom.split()
        # STRU stores four decimal places for occupancies. Remove zero sites.
        weight=round(float(values[4])*10000)
        if weight<0:raise ValueError("negative site occupation")
        if weight:counts[values[0].title()]+=weight
    if not counts:raise ValueError("empty phase")
    factor=math.gcd(*counts.values())
    return "-".join("%s%d"%(k,counts[k]//factor) for k in sorted(counts))


def protect(db, root, ids, rows, raw, score, chosen, rule):
    """Protect competitors even when outside the normal refinement score band."""
    if len(chosen)==0 or len(rows)<2 or score[chosen[0]]<rule['comparison_floor']:
        return chosen,{}
    # Each local bucket contains at most a few hundred COD records.
    tags={}
    marks=','.join('?' for i in ids)
    sql="""select e.row_id,e.model_sha256,f.stru_zlib,s.atom_count from entries e
        join sources s using(cod_id) join files f using(cod_id)
        where e.row_id in ("""+marks+")"
    for k,h,compressed,n in db.execute(sql,[int(i) for i in ids]):
        blob=zlib.decompress(compressed)
        if sha256(blob).hexdigest()!=h:raise ValueError("model fingerprint")
        tags[k]=ratio(blob.decode("utf8"),n)
    by=[tags[int(i)] for i in ids]
    lead=chosen[0]
    ref=np.load(root/"pearson.npy",mmap_mode="r",allow_pickle=False)[ids].astype(float)
    near=np.clip(ref@ref[lead],-1,1)
    # The two correlations have separate meanings. High similarity to the
    # leader mandates a test. It never substitutes for a fit to the observation.
    reserved={}
    families={rows[i][1]:i for i in chosen}
    for branch in ('symmetry','composition'):
        selected=[]
        for i,(_,fam,_,sg) in enumerate(rows):
            if fam==rows[lead][1]:continue
            if branch=="symmetry":
                if by[i]!=by[lead] or sg==rows[lead][3]:continue
            elif by[i]==by[lead]:continue
            if near[i]<rule['neighbor_floor'] and score[i]<rule['challenger_floor']:continue
            selected.append(i)
        if not selected:continue
        # Test strongest observed rival and nearest distinct theoretical decoy.
        rival=max(selected,key=lambda i:(score[i],near[i],-ids[i]))
        closest=max(selected,key=lambda i:(near[i],score[i],-ids[i]))
        for j in dict.fromkeys((rival,closest)):
            if j!=rival and near[j]<rule['neighbor_floor']:continue
            fam=rows[j][1]
            if fam not in families:
                if len(chosen)>=rule['max_candidates']:
                    # Only remove an unprotected, redundant or out-of-band tail.
                    replace=next((i for i in reversed(chosen[1:]) if i not in reserved and
                                  (score[i]<rule['comparison_floor'] or
                                   any(by[k]==by[i] and rows[i][3]==rows[k][3] for k in chosen if k!=i))),None)
                    if replace is None:continue
                    chosen.remove(replace)
                    del families[rows[replace][1]]
                chosen.append(j);families[fam]=j
            i=families[fam]
            reserved[i]=dict(branch=branch,reference_row=int(ids[lead]),library_correlation=float(near[i]))
    chosen.sort(key=lambda i:(-round(score[i],12),-round(raw[i],12),ids[i]))
    return chosen,reserved


def band_support(top,alt,rule):
    """Paired error comparison on the same grid, before extra refinement.

    Test whether excluding any one interval changes the winner. This is a
    stability diagnostic, not a confidence interval or new observation.
    """
    a,b=top["comparison"],alt["comparison"]
    x,y=a["energy"],b["energy"]
    if len(x)!=len(y) or len(x)<4:return None
    if not np.allclose(np.asarray(x)[:,:3],np.asarray(y)[:,:3]):return None
    w=np.asarray(x)[:,2]; u=np.asarray(x)[:,3];v=np.asarray(y)[:,3]
    if np.any(w.sum()-w<=0):return None
    gaps=(np.sqrt(np.maximum(v.sum()-v,0)/(w.sum()-w))
          -np.sqrt(np.maximum(u.sum()-u,0)/(w.sum()-w)))
    return dict(bands=len(x),wins=int(np.count_nonzero(v>u)),
                min_gap=float(gaps.min()),max_gap=float(gaps.max()),
                reversal=bool(gaps.min() < -rule['drop_one_reversal']))


def decide_group(rows,pairs,close):
    """Resolve only as far as the candidate set permits."""
    first=rows[0]
    tied={q["id"] for q in close}
    members=[x for x in rows if x['id']==first["id"] or x["id"] in tied]
    same_ratio=all(x["stoichiometry"]==first["stoichiometry"] for x in members)
    same_sg=same_ratio and all(x["sg"]==first["sg"] for x in members)
    return dict(formula=first['formula'] if same_ratio else None,sg=first['sg'] if same_sg else None,
                spacegroup=first['spacegroup'] if same_sg else None,
                models=[x['id'] for x in members],compared_symmetries=len({x['sg'] for x in rows}),
                compared_ratios=len({x['stoichiometry'] for x in rows}),
                distinct_symmetry_tested=any(x['sg']!=first['sg'] and x['stoichiometry']==first['stoichiometry'] for x in rows))

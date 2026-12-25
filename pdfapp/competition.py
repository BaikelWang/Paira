"""Diverse formula/space-group retrieval and common-model comparisons."""
import math
import numpy as np
from scipy.ndimage import gaussian_filter1d
from .challengers import protect,band_support


def shortlist(db, root, r, query, ids, rows, raw, elements, rule):
    # Only a recall aid. Do not use the proxy as a physical fit or as the
    # final evidence. Pad with the saved low-r data, omit the high-r edge.
    score=raw.copy()
    gain=np.zeros(len(ids))
    if elements and len(ids) and len(r)>=500:
        g=np.load(root/"G.npy",mmap_mode="r",allow_pickle=False)
        stop=r<=18.5
        index=np.rint(r[stop]/.02).astype(int)-1
        obs=query[stop].copy()
        obs-=obs.mean()
        if np.linalg.norm(obs)>1.e-8:
            obs/=np.linalg.norm(obs)
            for start in range(0,len(ids),128):
                sel=slice(start,start+128)
                initial=np.asarray(g[ids[sel]],float)
                def corr(arr):
                    z=arr[:,index]
                    z-=z.mean(axis=1,keepdims=True)
                    return z@obs/np.maximum(np.linalg.norm(z,axis=1),1.e-12)
                normal=corr(initial)
                for du in rule['probe_U']:
                    proxy=corr(gaussian_filter1d(initial,math.sqrt(2*du)/.02,axis=1))
                    use=(proxy-normal>rule['proxy_min_gain'])&(proxy>score[sel])
                    score[sel][use]=proxy[use]
                    gain[sel][use]=proxy[use]-normal[use]
    order=np.lexsort((ids,-np.round(raw,12),-np.round(score,12)))
    pool=[];seen=set()
    for i in order:
        _,family,formula,sg=rows[i]
        if family in seen:continue
        seen.add(family)
        pool.append(i)
        if len(pool)>=128:break
    chosen=pool[:rule['shortlist']]
    if elements and pool:
        # Keep the ordinary leaders and reserve additional seats for
        # competing stoichiometries or symmetries at comparable score.
        formulas={rows[i][2] for i in chosen}
        groups={(rows[i][2],rows[i][3]) for i in chosen}
        drop=rule['proxy_drop'] if gain[pool[0]] else rule['max_drop']
        for by_formula in (True,False):
            for i in pool:
                if len(chosen)>=rule['ordinary_budget']:break
                if score[i]<max(rule['comparison_floor'],score[pool[0]]-drop):break
                tag=(rows[i][2],rows[i][3])
                if tag in groups or (by_formula and tag[0] in formulas):continue
                chosen.append(i)
                groups.add(tag)
                formulas.add(tag[0])
    reservations={}
    if elements and len(r)>=500:
        chosen,reservations=protect(db,root,ids,rows,raw,score,chosen,rule)
    return [(int(ids[i]),float(np.clip(raw[i],-1,1)),float(np.clip(score[i],-1,1)),float(gain[i]),reservations.get(i)) for i in chosen]


def contrasts(rows,rule):
    if not rows:return []
    first=rows[0]
    leading=first["comparison"]
    out=[]
    for other in rows[1:]:
        alt=other["comparison"]
        gap=other["common_rw"]-first["common_rw"]
        stability=band_support(first,other,rule)
        hold=None
        if alt["early_to_late_rw"] is not None and leading["early_to_late_rw"] is not None:
            hold=alt["early_to_late_rw"]-leading["early_to_late_rw"]
        reverse=None
        if alt["late_to_early_rw"] is not None and leading["late_to_early_rw"] is not None:
            reverse=alt["late_to_early_rw"]-leading["late_to_early_rw"]
        margins=[float(y-x) for x,y in zip(leading["segments_rw"],alt["segments_rw"]) if x is not None and y is not None]
        count=sum(m>=rule['band_win'] for m in margins)
        # Extra evidence may distinguish an otherwise close pair. The early
        # interval estimates scale and dilation, then predicts an unseen tail.
        stable=(len(margins)==4 and count>=3 and min(margins)>=-rule['max_reverse']
                and hold is not None and reverse is not None and min(hold,reverse)>=0.
                and (hold+reverse)/2>=rule["test_win"] and gap>=rule["repeat_min_gap"]
                and not leading.get("width_checks") and not alt.get("width_checks"))
        conflict=(hold is not None and hold< -rule['test_win'] and gap<=rule['inspect_gap'] and count<3)
        if stability and gap<=rule["inspect_gap"]:
            stable=stable and stability["min_gap"]>=rule["stable_floor"]
            conflict=conflict or stability["reversal"]
        # Secondary support for narrow margins: both independently trained
        # directions must agree, advantage must survive removal of any band.
        robust=bool(stability and rule["stable_min_gap"]<=gap<rule["min_gap"]
                    and stability["wins"]>=rule["stable_wins"]
                    and stability["min_gap"]>=rule["stable_removed_gap"]
                    and hold is not None and reverse is not None and min(hold,reverse)>0
                    and not leading.get("width_checks") and not alt.get("width_checks")
                    and not conflict)
        stable=stable or robust
        relation=("ratio" if first["stoichiometry"]!=other["stoichiometry"] else
                  "symmetry" if first["sg"]!=other["sg"] else "within_group")
        out.append(dict(robust_advantage=robust,stability=stability,relation=relation,sg=other["sg"],id=other["id"],formula=other["formula"],spacegroup=other["spacegroup"],
                        same_formula=first["stoichiometry"]==other["stoichiometry"],
                        width_adjusted=bool(leading["delta_U"] or alt["delta_U"]),common_gap=gap,late_gap=hold,early_gap=reverse,band_gaps=margins,band_wins=count,
                        consistent_advantage=bool(stable),contradiction=bool(conflict)))
    return out

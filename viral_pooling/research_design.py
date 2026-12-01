"""Constraint-preserving research extensions to the chapter's pool design.

Structural and entropy oracles exploit ambiguity classes and a supplied,
verified covering family of maximal cliques. They do not drop G or enumerate
all subsets. LP search uses sparse restricted-master column generation.
"""
from itertools import combinations
import math
import random
from .design import is_clique,validate_design


def signature_lower_bound(n,capacity):
    """Necessary capacity bound using the n lightest distinct nonzero codes."""
    if n<0 or capacity<1:raise ValueError('invalid parameters')
    if not n:return 0
    for m in range(n.bit_length(),n+1):
        remaining=n;weight=0
        for k in range(1,m+1):
            taken=min(remaining,math.comb(m,k))
            weight+=taken*k;remaining-=taken
            if not remaining:break
        if not remaining and weight<=m*capacity:return m
    raise AssertionError('singleton design must be feasible')


def complete_cliques(n):
    return [frozenset(range(n))] if n else []


def titer_cliques(titers,threshold):
    """All maximal cliques for |t_i-t_j|<=threshold, in caller-chosen units."""
    if threshold<0 or any(not math.isfinite(x) for x in titers):
        raise ValueError('finite titers and nonnegative threshold required')
    order=sorted(range(len(titers)),key=lambda v:(titers[v],v))
    windows=[]
    for i,v in enumerate(order):
        c=frozenset(u for u in order[i:] if titers[u]-titers[v]<=threshold)
        if c and c not in windows:windows.append(c)
    return [c for c in windows if not any(c<other for other in windows)]


def verify_clique_family(n,g,cliques):
    # The caller must supply a complete maximal-clique family, not just some
    # feasible cliques. Exhaustive coverage is checked by tests on small G.
    if any(not c or not is_clique(c,g) or not set(c)<=set(range(n)) for c in cliques):
        raise ValueError('invalid compatible region')
    covered=set().union(*cliques) if cliques else set()
    if covered != set(range(n)):
        raise ValueError('compatible regions omit a specimen')


def split_groups(groups,pool):
    result=[]
    for group in groups:
        for part in (group & pool,group-pool):
            if part:result.append(part)
    return result


def region_oracle(groups,cliques,capacity,criterion='pairs'):
    """Exact maximum score over the supplied clique family.

    Inside C, let s_j=|group_j|, b_j=|C intersect group_j| and choose a_j.
    Pair reward a_j(s_j-a_j), entropy reward s_j H_2(a_j/s_j).
    Both have decreasing unit increments, so taking the largest positive
    available increment solves this bounded separable allocation exactly.
    """
    if capacity<1 or criterion not in ('pairs','entropy'):
        raise ValueError('invalid oracle parameters')
    def reward(s,a):
        if criterion=='pairs':return a*(s-a)
        return 0.0 if a in (0,s) else s*math.log2(s)-a*math.log2(a)-(s-a)*math.log2(s-a)
    best=frozenset();best_value=-1
    for region in cliques:
        available=[sorted(group & region) for group in groups]
        counts=[0]*len(groups);selected=set();value=0
        for _ in range(capacity):
            options=[]
            for j,(group,vertices) in enumerate(zip(groups,available)):
                a=counts[j]
                if a<len(vertices):
                    delta=reward(len(group),a+1)-reward(len(group),a)
                    options.append((delta,-vertices[a],j))
            if not options:break
            delta,_,j=max(options)
            if delta<=1e-12:break
            selected.add(available[j][counts[j]]);counts[j]+=1;value+=delta
        pool=frozenset(selected)
        if value>best_value+1e-10 or (abs(value-best_value)<1e-10 and tuple(sorted(pool))<tuple(sorted(best))):
            best,best_value=pool,value
    return best,best_value


def structured_gpda(n,g,capacity,cliques,criterion='pairs'):
    if n<0 or capacity<1:raise ValueError('invalid parameters')
    verify_clique_family(n,g,cliques)
    groups=[frozenset(range(n))] if n else []
    pools=[];trace=[]
    while any(len(group)>1 for group in groups):
        pool,value=region_oracle(groups,cliques,capacity,criterion)
        if not pool:raise RuntimeError('no separation progress')
        remaining_before=sum(len(x)*(len(x)-1)//2 for x in groups)
        groups=split_groups(groups,pool)
        remaining=sum(len(x)*(len(x)-1)//2 for x in groups)
        if remaining>=remaining_before:raise RuntimeError('no separation progress')
        pools.append(pool)
        trace.append({'score':value,'separated':remaining_before-remaining,'remaining':remaining})
    covered=set().union(*pools) if pools else set()
    pools.extend(frozenset([v]) for v in range(n) if v not in covered)
    validate_design(n,g,pools,capacity)
    return pools,{'criterion':criterion,'regions':len(cliques),'exact_next_pool':True,
                  'scope':'Exact only when supplied regions cover every feasible clique, as for the complete and titer-threshold families used here.', 'trace':trace}


def requirement_matrix(n,pools):
    import numpy as np
    from scipy.sparse import csc_matrix
    rows=[];cols=[]
    pairs=list(combinations(range(n),2))
    for j,pool in enumerate(pools):
        rows.extend(pool);cols.extend([j]*len(pool))
        for k,(u,v) in enumerate(pairs,n):
            if (u in pool)!=(v in pool):rows.append(k);cols.append(j)
    return csc_matrix((np.ones(len(rows)),(rows,cols)),shape=(n+len(pairs),len(pools)))


def weighted_candidates(n,g,capacity,dual,seed):
    """Heuristic pricing: weighted feasible add/drop/swap search, four starts."""
    import numpy as np
    weights=np.zeros((n,n));pairs=list(combinations(range(n),2))
    for y,(u,v) in zip(dual[n:],pairs):weights[u,v]=weights[v,u]=y
    vertex=dual[:n]+weights.sum(axis=1)
    ga=[set() for _ in range(n)]
    for e in g:
        u,v=tuple(e);ga[u].add(v);ga[v].add(u)
    rng=random.Random(seed)
    starts=sorted(range(n),key=lambda v:(-vertex[v],v))[:2]+rng.sample(range(n),min(2,n))
    output=[]
    def score(pool):
        return float(sum(vertex[v] for v in pool)-2*sum(weights[u,v] for u,v in combinations(pool,2)))
    for initial in starts:
        pool={initial}
        for _ in range(50):
            marginal=vertex-2*weights[:,sorted(pool)].sum(axis=1)
            best=(0,None)
            outside=[v for v in range(n) if v not in pool]
            if len(pool)<capacity:
                for v in outside:
                    if pool<=ga[v] and marginal[v]>best[0]+1e-10:best=(float(marginal[v]),('add',v))
            for u in sorted(pool):
                if -marginal[u]>best[0]+1e-10:best=(float(-marginal[u]),('remove',u))
                for v in outside:
                    delta=float(-marginal[u]+marginal[v]+2*weights[u,v])
                    if delta>best[0]+1e-10 and pool-{u}<=ga[v]:best=(delta,('swap',u,v))
            move=best[1]
            if move is None:break
            if move[0]=='add':pool.add(move[1])
            elif move[0]=='remove':pool.remove(move[1])
            else:pool.remove(move[1]);pool.add(move[2])
        if pool:output.append((frozenset(pool),score(pool)))
    return sorted(set(output),key=lambda x:(-x[1],tuple(sorted(x[0]))))


def dual_certificate(n,capacity,dual):
    """Exact-rational scaling gives a valid full-family lower bound.

    Weighted coverage of P <= sum_{v in P}(y_v+sum_u y_uv), even if G is
    ignored. Scale by the largest possible sum of T such vertex weights.
    This is conservative but does not require certified heuristic pricing.
    """
    from fractions import Fraction
    y=[Fraction.from_float(max(0,float(x))) for x in dual]
    degrees=list(y[:n])
    for value,(u,v) in zip(y[n:],combinations(range(n),2)):
        degrees[u]+=value;degrees[v]+=value
    upper=sum(sorted(degrees,reverse=True)[:capacity])
    scale=max(Fraction(1),upper)
    lower=sum(y)/scale
    return {'full_family_lower_bound':float(lower),'rational_lower_bound':[lower.numerator,lower.denominator],
            'pricing_upper_bound':float(upper),'full_pricing_certified':upper<=1,
            'integer_lower_bound':-(-lower.numerator//lower.denominator),
            'scope':'Valid scaled dual over all capacity-valid pools, hence also over compatible pools. Restricted-master LP alone is not a full-family lower bound.'}


def lp_guided_design(n,g,capacity,baseline,max_rounds=30,mip_seconds=10):
    import numpy as np
    from scipy.optimize import linprog,milp,Bounds,LinearConstraint
    if n<1 or capacity<1:raise ValueError('positive problem size required')
    validate_design(n,g,baseline,capacity)
    pools=[]
    for p in list(baseline)+[frozenset([v]) for v in range(n)]:
        if p not in pools:pools.append(p)
    history=[];certificates=[]
    for iteration in range(max_rounds+1):
        matrix=requirement_matrix(n,pools)
        lp=linprog(np.ones(len(pools)),A_ub=-matrix,b_ub=-np.ones(matrix.shape[0]),bounds=(0,None),method='highs')
        if not lp.success:raise RuntimeError('restricted LP failed: '+lp.message)
        dual=-lp.ineqlin.marginals
        cert=dual_certificate(n,capacity,dual);certificates.append(cert)
        priced=weighted_candidates(n,g,capacity,dual,seed=100+iteration)
        added=[]
        for p,val in priced:
            if val>1+1e-7 and p not in pools:added.append(p)
        history.append({'iteration':iteration,'columns':len(pools),'restricted_lp':float(lp.fun),
                        'new_columns':len(added),'best_priced_value':max((val for _,val in priced),default=0),
                        'valid_scaled_lower_bound':cert['full_family_lower_bound']})
        if not added or iteration==max_rounds:break
        pools.extend(added)
    # Solve only the generated family. This is not branch-and-price and
    # optimality here does not imply global VSPD optimality.
    mip=milp(np.ones(len(pools)),integrality=np.ones(len(pools)),bounds=Bounds(0,1),
             constraints=LinearConstraint(matrix,np.ones(matrix.shape[0]),np.full(matrix.shape[0],np.inf)),
             options={'time_limit':mip_seconds,'mip_rel_gap':0})
    selected=list(baseline)
    if mip.x is not None:
        candidate=[p for p,x in zip(pools,mip.x) if x>.5]
        try:validate_design(n,g,candidate,capacity)
        except ValueError:pass
        else:
            if (len(candidate),sum(map(len,candidate)))<(len(selected),sum(map(len,selected))):selected=candidate
    validate_design(n,g,selected,capacity)
    certificate=max(certificates,key=lambda c:c['full_family_lower_bound'])
    return selected,{'column_history':history,'generated_columns':len(pools),
                     'restricted_lp_value':float(lp.fun),'restricted_mip_status':int(mip.status),
                     'restricted_mip_objective':float(mip.fun) if mip.fun is not None else None,
                     'restricted_mip_gap':float(mip.mip_gap) if mip.x is not None else None,
                     'certificate':certificate,'selection':'Best of baseline incumbent and generated-family integer solution. Extra baseline work is included in reported runtime.',
                     'global_approximation_ratio':None}

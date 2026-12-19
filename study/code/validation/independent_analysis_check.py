from __future__ import annotations
import argparse
import csv
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path
import numpy as np
def rows(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))
def save_csv(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(data[0]) if data else ["Status"])
        writer.writeheader()
        writer.writerows(data)
def field(row, *names, default=None):
    for key in names:
        if key in row and row[key] != "":
            return row[key]
    if default is None:
        raise KeyError(f"Missing {names}; have {list(row)}")
    return default
def num(row, *names, default=None):
    value = float(field(row, *names, default=default))
    if not math.isfinite(value):
        raise ValueError(f"Nonfinite numeric field {names}")
    return value
def truth(value):
    return str(value).lower() in ("1", "true", "yes")
class Audit:
    def __init__(self):
        self.counts = defaultdict(int)
        self.failures = []
        self.max_rel = defaultdict(float)
        self.max_abs = defaultdict(float)
        self.records = []
    def check(self, condition, name, detail=""):
        self.counts[name.split(":")[0]] += 1
        self.records.append({"Test": name, "Status": "PASS" if condition else "FAIL", "Detail": detail})
        if not condition:
            self.failures.append({"test": name, "detail": detail})
    def close(self, actual, expected, name, rtol=2e-11, atol=0.0):
        actual, expected = float(actual), float(expected)
        delta = abs(actual - expected)
        rel = delta / abs(expected) if expected else (0.0 if actual == 0 else math.inf)
        family = name.split(":")[0]
        self.max_abs[family] = max(self.max_abs[family], delta)
        if expected != 0 and math.isfinite(rel):
            self.max_rel[family] = max(self.max_rel[family], rel)
        self.check(math.isfinite(actual) and delta <= atol + rtol * abs(expected), name,
                   f"actual={actual:.17g}; expected={expected:.17g}; absdiff={delta:.4g}; reldiff={rel:.4g}")
    def report(self, scope):
        return {"Status": "PASS" if not self.failures else "FAIL", "Checks": sum(self.counts.values()),
                "ChecksByFamily": dict(self.counts), "Failures": self.failures,
                "MaximumRelativeDifferenceByFamily": dict(self.max_rel),
                "MaximumAbsoluteDifferenceByFamily": dict(self.max_abs),
                "NearZeroNote": "Relative differences of error residuals close to zero can be large; their declared absolute tolerance is binding. Damage comparisons use zero absolute tolerance.", "Scope": scope,
                "IndependentImplementation": "Python math.fsum and NumPy; no MATLAB function imported"}
def validate_measure(ranges, counts):
    rr, ww = np.asarray(ranges, dtype=float), np.asarray(counts, dtype=float)
    if rr.shape != ww.shape or rr.ndim != 1:
        raise ValueError("Ranges/counts must be matching vectors")
    if not np.all(np.isfinite(rr)) or not np.all(np.isfinite(ww)):
        raise ValueError("Finite measure required")
    if np.any(rr < 0) or np.any(ww < 0):
        raise ValueError("Negative ranges/counts are invalid")
    keep = (rr > 0) & (ww > 0)
    return rr[keep], ww[keep]
def damage(ranges, counts, a, knee=1.0, knee_cycles=1.0, m_low=5.0, m_high=3.0):
    rr, ww = validate_measure(ranges, counts)
    if not all(math.isfinite(z) for z in (a, knee, knee_cycles, m_low, m_high)):
        raise ValueError("Finite parameters required")
    if a < 0 or min(knee, knee_cycles, m_low, m_high) <= 0:
        raise ValueError("a >= 0 and positive kernel parameters required")
    z = a * rr / knee
    low = z < 1
    terms = np.empty(len(rr))
    terms[low] = ww[low] * np.power(z[low], m_low) / knee_cycles
    terms[~low] = ww[~low] * np.power(z[~low], m_high) / knee_cycles
    total = math.fsum(terms.tolist())
    fraction_low = math.fsum(terms[low].tolist()) / total if total else math.nan
    return total, fraction_low
def reduce_domain(ranges, counts, lo, hi, knee=1.0, m_low=5.0, m_high=3.0):
    if not (0 < lo < hi) or m_low == m_high:
        raise ValueError("Nondegenerate positive domain and distinct slopes required")
    rr, ww = validate_measure(ranges, counts)
    order = np.argsort(rr); rr, ww = rr[order], ww[order]
    support, inverse = np.unique(rr, return_inverse=True)
    ww = np.bincount(inverse, weights=ww); rr = support
    lower, upper = rr <= knee / hi, rr >= knee / lo
    middle = ~(lower | upper)
    out_r, out_w = rr[middle].tolist(), ww[middle].tolist()
    for mask, power in ((lower, m_low), (upper, m_high)):
        r, w = rr[mask], ww[mask]
        if len(r) == 0:
            continue
        if len(r) == 1:
            out_r.append(float(r[0])); out_w.append(float(w[0])); continue
        z = np.power(r / r[-1], power)
        count = math.fsum(w.tolist())
        mean = math.fsum((w * z).tolist()) / count
        fraction = (mean - z[0]) / (z[-1] - z[0])
        if not -1e-14 <= fraction <= 1 + 1e-14:
            raise ArithmeticError("Tail moment outside convex hull")
        fraction = min(1.0, max(0.0, fraction))
        for ri, wi in ((r[0], count * (1-fraction)), (r[-1], count*fraction)):
            if wi > 0:
                out_r.append(float(ri)); out_w.append(float(wi))
    return np.array(out_r), np.array(out_w), int(middle.sum())
def log_derivative(r, w, a, **kwargs):
    total, f = damage(r, w, a, **kwargs)
    if total == 0:
        return math.nan
    return kwargs.get("m_high", 3.0) + (kwargs.get("m_low", 5.0)-kwargs.get("m_high", 3.0))*f
def integrated_fraction_difference(r, w, rh, wh, a0, a1, m_low=5., m_high=3., knee=1.):
    events = np.concatenate([knee / r, knee / rh])
    inner = events[(events > a0) & (events < a1)]
    breaks = np.unique(np.concatenate([[a0], inner, [a1]]))
    xx, yy = np.polynomial.legendre.leggauss(32)
    result = 0.
    for left, right in zip(breaks[:-1], breaks[1:]):
        l, h = math.log(left), math.log(right)
        x = (h-l)*xx/2+(h+l)/2
        f = []
        for av in np.exp(x):
            _, fl = damage(r, w, av, knee=knee, m_low=m_low, m_high=m_high)
            _, fh = damage(rh, wh, av, knee=knee, m_low=m_low, m_high=m_high)
            f.append((m_low-m_high)*(fh-fl))
        result += (h-l)/2 * float(np.dot(yy, f))
    return result
def self_test(out):
    audit = Audit(); fixtures = []
    r = np.array([.125, .25, .5, 1., 2., 4., 8.]); w = np.arange(1., 8.)
    for ml, mh in ((5., 3.), (7., 2.), (2., 6.)):
        rh, wh, internal = reduce_domain(r, w, .5, 2., m_low=ml, m_high=mh)
        audit.check(internal == 1, "strict_internal_knees")
        audit.check(np.all(wh >= 0) and set(rh).issubset(set(r)), "positive_original_support")
        audit.check(len(rh) <= internal+4, "constructive_upper_bound")
        audit.close(math.fsum(wh), math.fsum(w), "count_conservation")
        for i, av in enumerate(np.geomspace(.5, 2, 137)):
            exact, _ = damage(r, w, av, m_low=ml, m_high=mh)
            estimate, _ = damage(rh, wh, av, m_low=ml, m_high=mh)
            audit.close(estimate, exact, f"domain_exactness:{ml}_{mh}_{i}")
        for av in (.5, 2.):
            audit.close(damage(rh, wh, av, m_low=ml, m_high=mh)[0],
                        damage(r, w, av, m_low=ml, m_high=mh)[0], "closed_endpoint_exactness")
        for i, av in enumerate((.15, .37, .79, 1.17, 2.7, 9.)):
            eps = 1e-5
            dp = damage(r, w, av*math.exp(eps), m_low=ml, m_high=mh)[0]
            dm = damage(r, w, av*math.exp(-eps), m_low=ml, m_high=mh)[0]
            finite_diff = (math.log(dp)-math.log(dm))/(2*eps)
            theoretical = log_derivative(r, w, av, m_low=ml, m_high=mh)
            audit.close(finite_diff, theoretical, f"general_slope_elasticity:{ml}_{mh}_{i}", rtol=2e-9)
        for av in (.01, .5, .81, 1., 2., 20.):
            dd, ff = damage(r, w, av, m_low=ml, m_high=mh)
            fixtures.append(dict(Case=f"general_{ml:g}_{mh:g}", EffectiveA=av, Knee=1, KneeCycles=1,
                                 LowSlope=ml, HighSlope=mh, Damage=dd, LowFraction=ff,
                                 Ranges=";".join(map(str,r)), Counts=";".join(map(str,w))))
    r2 = np.array([.5, 1.5, 2.]); w2 = np.array([10., 10., 10.])
    delta = .5*np.array([8-3.375, .03125-8, 3.375-.03125]); wh2=w2+delta
    d0, f0 = damage(r2,w2,1.); dh0, fh0=damage(r2,wh2,1.)
    audit.close(dh0,d0,"equal_training_damage_counterexample")
    audit.close(sum(wh2),sum(w2),"equal_count_counterexample")
    audit.check(abs(fh0-f0)>1e-5,"different_branch_allocation_counterexample")
    audit.check(abs(damage(r2,wh2,.7)[0]/damage(r2,w2,.7)[0]-1)>1e-5,"later_drift_counterexample")
    rt=np.array([.125,.25]);wt=np.array([1.,1.]);rth=np.array([.25]);wth=np.array([1.+(.125/.25)**5])
    audit.check(abs(sum(wth)-sum(wt))>.5,"tail_count_not_necessary_counterexample")
    for av in (.5,1.,2.):
        audit.close(damage(rth,wth,av)[0],damage(rt,wt,av)[0],"tail_moment_without_tail_count")
    for left,right in ((.03,12.),(.4,.9),(1.,2.)):
        observed=math.log(damage(r2,wh2,right)[0]/damage(r2,w2,right)[0])-math.log(damage(r2,wh2,left)[0]/damage(r2,w2,left)[0])
        integral=integrated_fraction_difference(r2,w2,r2,wh2,left,right)
        audit.close(integral,observed,"event_split_integral_identity",rtol=2e-9,atol=2e-14)
    rs=np.array([1.,2.,4.]);ws=np.array([4.,3.,2.]); ps=4.
    rsh=np.array([2.]);wsh=np.array([math.fsum((ws*rs**ps).tolist())/2**ps])
    for av in (.01,.3,1.,2.,100.):
        audit.close(damage(rsh,wsh,av,m_low=ps,m_high=ps)[0],damage(rs,ws,av,m_low=ps,m_high=ps)[0],"single_power_moment_only")
    eps=1e-7; rp=np.array([.7,1.,1.8]);wp=np.array([2.,3.,4.]);nk=11.
    d0=damage(rp,wp,1.,knee_cycles=nk)[0]
    left=(d0-damage(rp,wp,math.exp(-eps),knee_cycles=nk)[0])/eps
    right=(damage(rp,wp,math.exp(eps),knee_cycles=nk)[0]-d0)/eps
    audit.close(right-left,(3-5)*3/nk,"knee_derivative_jump",rtol=1e-5)
    badw=np.array([2.,0.,4.]);bad0=damage(rp,badw,1.,knee_cycles=nk)[0]
    badleft=(bad0-damage(rp,badw,math.exp(-eps),knee_cycles=nk)[0])/eps
    badright=(damage(rp,badw,math.exp(eps),knee_cycles=nk)[0]-bad0)/eps
    audit.check(abs((badright-badleft)-(right-left))>.5,"missing_internal_knee_detected")
    dz,fz=damage([0,1],[10,2],0.)
    audit.check(dz==0 and math.isnan(fz),"zero_damage_log_undefined")
    dnear,_=damage([2],[3],1e-30)
    audit.close(dnear,3*(2e-30)**5,"near_zero_relative_accuracy",rtol=5e-15)
    for rr,ww in (([1],[-1]),([-1],[1]),([math.nan],[1]),([1],[math.inf])):
        try: damage(rr,ww,1.); rejected=False
        except ValueError: rejected=True
        audit.check(rejected,"invalid_measure_rejected")
    dr,dw,_=reduce_domain([2.,.5,1.,.5,0.],[2.,1.,3.,4.,8.],.5,2.)
    audit.close(damage(dr,dw,1.)[0],damage([2.,.5,1.,.5,0.],[2.,1.,3.,4.,8.],1.)[0],"unsorted_duplicate_zero_support")
    out.mkdir(parents=True,exist_ok=True)
    save_csv(out/"analytical_fixtures.csv",fixtures)
    save_csv(out/"analytical_test_checks.csv",audit.records)
    report=audit.report("Generalized two-slope analytical fixtures, branch mechanism counterexample, closed-domain construction, knee jumps, degenerate slope and zero cases")
    (out/"analytical_test_report.json").write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding="utf-8")
    return report
def formal_audit(root, out):
    audit=Audit(); consumed=[]
    raw=root/"inputs/core/markov_normalized_long.csv"
    data=rows(raw);consumed.append(raw)
    spectra={}
    for ch in sorted({field(r,"Channel") for r in data}):
        part=[r for r in data if r["Channel"]==ch]
        rr=np.array([num(r,"Range_Nm","Range") for r in part])
        ww=np.array([num(r,"Cycles","Count","Weight") for r in part])
        audit.check(np.all(ww>=0) and np.all(rr>0),"source_spectrum_nonnegative:"+ch)
        spectra[ch]=validate_measure(rr,ww)
    result_root=root/"results"
    def locate(name):
        found=list(result_root.rglob(name))
        if len(found)!=1: raise FileNotFoundError(f"Expected exactly one {name}, found {found}")
        consumed.append(found[0]);return rows(found[0])
    qq=locate("queries.csv");nn=locate("nodes.csv");ee=locate("evaluations.csv");dd=locate("domains.csv")
    config_path=result_root/"core/sn_config.json"
    config=json.loads(config_path.read_text(encoding="utf-8-sig"));consumed.append(config_path)
    knee=float(config["KneeStress"]);nk=float(config["KneeCycles"])
    mlo=float(config["LowSlope"]);mhi=float(config["HighSlope"])
    queries={field(q,"QueryID"):q for q in qq}
    audit.check(len(queries)==len(qq),"unique_query_ids")
    payloads=defaultdict(list)
    for row in nn:
        key=field(row,"RepID","RepresentationID","Representation")
        ch=field(row,"Channel");rr=num(row,"Range","Range_Nm");ww=num(row,"Weight","Count","Cycles")
        audit.check(rr>0 and ww>=0,"payload_valid:"+key)
        payloads[(key,ch)].append((rr,ww))
    domains={field(d,"RepID","RepresentationID","Representation"):d for d in dd}
    for key,d in domains.items():
        ch=field(d,"Channel","SourceChannel");lo=num(d,"ALower","DomainMin","Lower");hi=num(d,"AUpper","DomainMax","Upper")
        audit.check(0<lo<hi,"domain_nondegenerate:"+key)
        rr,ww=spectra[ch];pp=np.array(payloads[(key,ch)]);rh,wh=pp[:,0],pp[:,1]
        knee=num(d,"KneeStress","Knee_MPa",default=45*.2**(1/3)); nk=num(d,"KneeCycles",default=1e7)
        mlo=num(d,"LowSlope",default=5);mhi=num(d,"HighSlope",default=3)
        audit.check(all(float(x) in set(rr.tolist()) for x in rh),"domain_original_support:"+key)
        audit.close(math.fsum(wh),math.fsum(ww),"domain_count_conservation:"+key,rtol=2e-11)
        for mask,pmask,power,tail in ((rr<=knee/hi,rh<=knee/hi,mlo,"low"),(rr>=knee/lo,rh>=knee/lo,mhi,"high")):
            scale=float(max(rr))
            ref=math.fsum((ww[mask]*(rr[mask]/scale)**power).tolist())
            got=math.fsum((wh[pmask]*(rh[pmask]/scale)**power).tolist())
            audit.close(got,ref,"tail_moment_"+tail+":"+key,rtol=5e-11)
        inner=np.unique(rr[(rr>knee/hi)&(rr<knee/lo)])
        for v in inner:
            audit.close(math.fsum(wh[rh==v]),math.fsum(ww[rr==v]),"internal_count:"+key,rtol=2e-12)
        probe=np.unique(np.concatenate([np.geomspace(lo,hi,257),[lo,hi],knee/inner if len(inner) else []]))
        for av in probe:
            audit.close(damage(rh,wh,av,knee,nk,mlo,mhi)[0],damage(rr,ww,av,knee,nk,mlo,mhi)[0],"independent_continuum_probe:"+key,rtol=2e-11)
    independent=[]
    for row in ee:
        qid=field(row,"QueryID");q=queries[qid];ch=field(q,"Channel")
        av=num(q,"EffectiveA","A")
        if "Transfer_MPa_per_Nm" in q and "GammaM" in q:
            audit.close(av,abs(num(q,"Transfer_MPa_per_Nm"))*num(q,"GammaM"),"query_effective_a:"+qid,rtol=2e-13)
        rr,ww=spectra[ch];exact,f=damage(rr,ww,av,knee,nk,mlo,mhi)
        key=field(row,"Representation","RepID","RepresentationID",default="")
        method=field(row,"Method",default=key)
        audit.close(num(row,"ReferenceDamage"),exact,"reference_original_bins:"+qid,rtol=2e-11)
        used=truth(field(row,"FallbackUsed",default="false"))
        if used or "prefix" in method.lower() or "full" in method.lower() or "pooled" in method.lower():
            estimated=exact
        elif (key,ch) in payloads:
            p=np.array(payloads[(key,ch)]);estimated=damage(p[:,0],p[:,1],av,knee,nk,mlo,mhi)[0]
        else:
            audit.check(False,"evaluation_has_independent_route:"+key,method);continue
        audit.close(num(row,"Damage","EstimatedDamage"),estimated,"evaluated_damage:"+key+":"+qid,rtol=2e-10)
        re=estimated/exact-1 if exact else 0.
        audit.close(num(row,"RelError","AbsRelError","RelativeError"),abs(re),"absolute_relative_error:"+key+":"+qid,rtol=1e-7,atol=5e-13)
        policy=field(row,"Policy",default="direct")
        if key in domains:
            domain=domains[key];lo=num(domain,"ALower");hi=num(domain,"AUpper")
            inside=lo<=av<=hi
            audit.check(truth(field(row,"InDomain"))==inside,"domain_routing:"+key+":"+qid)
            audit.check(truth(field(row,"Accepted"))==(inside or policy!="direct"),"domain_acceptance:"+key+":"+qid)
            audit.check(used==((not inside) and policy!="direct"),"fallback_routing:"+key+":"+qid)
        count=len(payloads[(key,ch)]);nnodes=len(np.unique(rr))
        corebytes=(24*nnodes+24 if method=="Prefix" else 16*count+(16 if method=="Domain" else 0))
        resident=corebytes+(16*nnodes if policy=="pooled" else 24*nnodes+24 if policy=="prefix" else 0)
        audit.close(num(row,"CoreBytes"),corebytes,"core_numeric_payload_bytes:"+key,rtol=0)
        audit.close(num(row,"ResidentBytes"),resident,"resident_numeric_payload_bytes:"+key,rtol=0)
        independent.append({"RepID":key,"Method":method,"Policy":policy,"QueryID":qid,"ReferenceDamage":exact,"IndependentDamage":estimated,"IndependentSignedRelError":re,"IndependentAbsRelError":abs(re),"LowBranchFraction":f})
    uf=result_root/"core/uncertainty.csv"
    if uf.is_file():
        consumed.append(uf)
        for row in rows(uf):
            key=field(row,"RepID");q=queries[field(row,"QueryID")];ch=field(q,"Channel");d=domains[key]
            a=num(q,"EffectiveA");radius=num(row,"Radius");lo=a*(1-radius);hi=a*(1+radius)
            audit.close(num(row,"ALower"),lo,"guard_lower",rtol=2e-13)
            audit.close(num(row,"AUpper"),hi,"guard_upper",rtol=2e-13)
            accepted=lo>=num(d,"ALower") and hi<=num(d,"AUpper")
            audit.check(truth(field(row,"AcceptedGuard"))==accepted,"whole_interval_guard")
            rr,ww=spectra[ch];p=np.array(payloads[(key,ch)])
            dl=damage(rr,ww,lo,knee,nk,mlo,mhi)[0];dh=damage(rr,ww,hi,knee,nk,mlo,mhi)[0]
            da=damage(rr,ww,a,knee,nk,mlo,mhi)[0]
            pl=damage(p[:,0],p[:,1],lo,knee,nk,mlo,mhi)[0];ph=damage(p[:,0],p[:,1],hi,knee,nk,mlo,mhi)[0]
            audit.close(num(row,"DamageLower"),dl,"guard_damage_lower")
            audit.close(num(row,"DamageUpper"),dh,"guard_damage_upper")
            audit.close(num(row,"RelativeWidth"),(dh-dl)/da,"guard_damage_width",atol=2e-13)
            audit.close(num(row,"EndpointRelError"),max(abs(pl/dl-1),abs(ph/dh-1)),"guard_endpoint_error",atol=5e-13)
    mf=result_root/"core/mechanism.csv"
    if mf.is_file():
        consumed.append(mf)
        for row in rows(mf):
            key=field(row,"RepID");ch=field(row,"Channel");a=num(row,"EffectiveA")
            rr,ww=spectra[ch];p=np.array(payloads[(key,ch)])
            da,fl=damage(rr,ww,a,knee,nk,mlo,mhi);dp,fp=damage(p[:,0],p[:,1],a,knee,nk,mlo,mhi)
            for got,expect,family in ((num(row,"ReferenceDamage"),da,"mechanism_direct_damage"),(num(row,"Damage"),dp,"mechanism_node_damage"),(num(row,"Ratio"),dp/da,"mechanism_ratio"),(num(row,"SourceLowFraction"),fl,"mechanism_source_fraction"),(num(row,"RepLowFraction"),fp,"mechanism_node_fraction"),(num(row,"LogRatioSlope"),(mlo-mhi)*(fp-fl),"mechanism_logratio_slope")):
                audit.close(got,expect,family,atol=5e-13)
    pf=result_root/"core/prefix_payload.csv"
    if pf.is_file():
        consumed.append(pf)
        for row in rows(pf):
            ch=field(row,"Channel");rr,ww=spectra[ch]
            value=num(row,"Range","Range_Nm");scale=num(row,"Scale","RangeScale")
            audit.close(scale,float(max(rr)),"prefix_scale")
            low=math.fsum((ww[rr<=value]*(rr[rr<=value]/scale)**mlo).tolist())
            high=math.fsum((ww[rr>=value]*(rr[rr>=value]/scale)**mhi).tolist())
            audit.close(num(row,"PrefixLow","PrefixLowMoment"),low,"prefix_low_array",rtol=3e-12)
            audit.close(num(row,"SuffixHigh","SuffixHighMoment"),high,"prefix_high_array",rtol=3e-12)
    report=audit.report("All exported evaluations recomputed from original positive bins; every domain checked by support/count/tail moments, not only point sampling")
    report["InputSHA256"]={str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest() for p in consumed}
    report["Rows"]={"Queries":len(qq),"Nodes":len(nn),"Evaluations":len(ee),"Domains":len(dd)}
    out.mkdir(parents=True,exist_ok=True);save_csv(out/"independent_evaluations.csv",independent);save_csv(out/"formal_audit_checks.csv",audit.records)
    (out/"formal_audit_report.json").write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding="utf-8")
    return report
def main():
    parser=argparse.ArgumentParser();parser.add_argument("--root",type=Path);parser.add_argument("--output",type=Path)
    parser.add_argument("--self-test",action="store_true");args=parser.parse_args()
    default_root=Path(__file__).resolve().parents[2]
    out=args.output or (args.root or default_root)/"checks"
    reports=[]
    if args.self_test:reports.append(self_test(out))
    if args.root:reports.append(formal_audit(args.root,out))
    if not reports:parser.error("Use --self-test and/or --root")
    print(json.dumps([{k:r[k] for k in ("Status","Checks","Failures")} for r in reports],indent=2))
    raise SystemExit(0 if all(r["Status"]=="PASS" for r in reports) else 1)
if __name__=="__main__":main()

"""Compare the two coordinated endpoint designs with two one-group changes.
Match all combinations to the original signed material positions and record ids."""
from monotone import *
def inclusive(x,lo,hi):
    nonzero=x!=0
    cell=np.where(nonzero,x,1.)
    low=np.where(nonzero,np.minimum(lo/cell,hi/cell),-np.inf).max(1)
    high=np.where(nonzero,np.maximum(lo/cell,hi/cell),np.inf).min(1)
    good=((x>=lo)&(x<=hi)).all(1)
    possible=(np.maximum(low,0)<=high)&(high>0)&(nonzero|((lo<=0)&(hi>=0))).all(1)
    assert all((~good)|possible)
    scale=np.where(possible,np.where(good,1,np.maximum(low,0)+.5*(high-np.maximum(low,0))),0.)
    check=x[possible]*scale[possible,None]
    assert np.all(check>=lo[possible])and np.all(check<=hi[possible])
    return good,possible,scale
def readtab(n):return read(OUT/(n+'.csv'))
def setup():
    p=readtab('six_positions').sort_values(['stage','PairID']).reset_index(drop=True);s=readtab('paired_positions').sort_values('PairID')
    h=readtab('hybrid_positions');m=readtab('mid_positions')
    assert np.array_equal(s.PairID,np.arange(1,49)) and np.array_equal(m.PairID,s.PairID)
    assert np.array_equal(p.PairID,h.PairID)and np.array_equal(h.Hybrid,p.stage)
    assert np.array_equal(h.PairID,np.tile(s.PairID,2))
    assert np.allclose(h.thickness_m,np.where((h.Hybrid==1)==np.tile(s.Group=='lattice_brace',2),np.tile(s.t1,2),np.tile(s.t0,2)),atol=1e-12,rtol=0)
    a,b=p.iloc[:,2:8].values.reshape(2,48,6)
    x,y=h.iloc[:,2:8].values.reshape(2,48,6);mid=m.iloc[:,1:7].values
    lo=np.minimum(a,b);hi=np.maximum(a,b)
    l4=np.minimum(lo,np.minimum(x,y));u4=np.maximum(hi,np.maximum(x,y))
    info=s[['PairID','Geometry','Group','Channel','t0','t1']].copy()
    for n,v in [('Brace',x),('Bar',y),('Mid',mid),('Mid4',mid)]:
        low,high=(l4,u4)if n=='Mid4' else(lo,hi)
        info[n+'Direct'],info[n+'Cone'],info[n+'Scale']=inclusive(v,low,high)
    assert info.MidDirect.sum()==47 and info.MidCone.all()
    return info,a,b,np.vstack([x,y]),lo,hi
def run_check(pilot=False):
    info,a,b,c,lo,hi=setup()
    runs=run_manifest();tick=time.perf_counter()
    if pilot:runs=runs[runs.run_id.isin([1,62,124,214,302,342])]
    rows=[]
    for r in runs.itertuples():
        load=sixsample(r);y=load@c.T/1e6
        old=load@np.r_[a,b].T
        keep=certify(np.diff(load,axis=0),lo,hi)
        for i in range(0,48,4):
            use=keep[:,i:i+4].any(axis=1)
            end=keep_rows(np.column_stack([old[:,i:i+4],old[:,48+i:52+i]]))
            for j in range(i,i+4):
                for g in range(2):
                    w=y[:,j+48*g]
                    d,rr,nn=response0(w);de,_,_=response0(w[end]);dr,rs,ns=response0(w[use])
                    exact=np.array_equal(rr,rs) and np.array_equal(nn,ns)
                    rows.append([r.run_id,j+1,g+1,d,dr,de,use.sum(),end.sum(),exact])
        if r.run_id%70==0:print('Recount',r.run_id,round(time.perf_counter()-tick,2))
    tab=pd.DataFrame(rows,columns='id PairID Hybrid Full Thin Endpoints RowsThin RowsEndpoints SameRanges'.split())
    if pilot:tab.to_csv(TMP/'pilot_hybrid_python.csv',index=False,float_format='%.17g')
    else:write('hybrid_python.csv',tab)
    print('Recount finished',len(rows))
def stats(x):
    a=np.asarray(x)
    return dict(n=len(a),median=np.median(a),medabs=np.median(abs(a)),p90abs=np.quantile(abs(a),.90),peakabs=max(abs(a)),gt01=int(sum(abs(a)>.001)),gt1=int(sum(abs(a)>.01)),gt5=int(sum(abs(a)>.05)),low=int(sum(a<-.05)),high=int(sum(a>.05)))
def report(pilot=False):
    p,*_=setup();m=readtab('hybrid_checks')
    assert len(m)==24 and m.cases.sum()==192 and m.iloc[:,3:].values.max()<1e-6
    if pilot:
        mat=read(TMP/'hybrid_counts.csv');ind=read(TMP/'pilot_hybrid_python.csv')
    else:
        mat=readtab('hybrid_counts');ind=readtab('hybrid_python')
    assert len(mat)==len(ind)==(6 if pilot else 342)*96
    for c in ('id','PairID','Hybrid','RowsThin','RowsEndpoints'):
        assert np.array_equal(mat[c],ind[c])
    dif={c:float(abs(ind[c]/mat[c]-1).max())for c in ('Full','Thin','Endpoints')}
    assert max(dif.values())<1e-9
    if pilot:print('Pilot',len(mat),dif);return
    assert np.all((mat.MatchThin==0)|ind.SameRanges)
    d=readtab('six_damages')[['id','PairID','base','target','dlc','stratum']].rename(columns={'base':'D00','target':'D11'})
    d=d.merge(p,on='PairID',validate='many_to_one').sort_values(['id','PairID']).reset_index(drop=True)
    results=dict(crosscheck=dif,cases=int(m.cases.sum()),models=len(m),check_max=m.iloc[:,3:].max().to_dict())
    for n in ['Mid','Mid4','Brace','Bar']:
        results[n]={}
        for key in ['Direct','Cone']:
            u=p[n+key].values
            results[n][key]=int(sum(u));results[n][key+'_all4']=int(sum(u.reshape(12,4).all(1)))
    peak=d.groupby(['Geometry','id'])[['D00','D11']].max()
    for n,name,lab in [(1,'Brace','D10'),(2,'Bar','D01')]:
        z=mat[mat.Hybrid==n].reset_index(drop=True)
        assert np.array_equal(z[['id','PairID']],d[['id','PairID']])
        d[lab]=z.Full
        ok=d[name+'Cone']
        assert all(z.MatchThin[ok]==1)
        g=results[name]
        g['CountsEqual']=int(z.MatchThin.sum());g['Certified']=int(ok.sum());g['RawN']=len(z)
        g['CountsEqualEndpoints']=int(z.MatchEndpoints.sum())
        for tag,v in [('End',z.Endpoints),('Thin',z.Thin),('Guard',np.where(ok,z.Thin,z.Full))]:
            f=name+tag;d[f]=v
            g[tag]=stats(d[f]/d[lab]-1)
            peak[f]=d.groupby(['Geometry','id'])[f].max()
        peak[lab]=d.groupby(['Geometry','id'])[lab].max()
        for tag in ['End','Thin','Guard']:g[tag+'Peak']=stats(peak[name+tag]/peak[lab]-1)
        assert g['Guard']['peakabs']<1e-9
    own=d.Group=='lattice_brace'
    d['Local']=np.where(own,d.D10,d.D01)/d.D00-1
    d['Remote']=np.where(own,d.D01,d.D10)/d.D00-1
    d['Both']=d.D11/d.D00-1
    d['Interaction']=d.D11*d.D00/(d.D10*d.D01)-1
    d['High']=d.groupby('PairID').D00.rank(method='first',ascending=False)<=86
    assert len(d)==16416 and d.High.sum()==4128
    peak['Both']=peak.D11/peak.D00-1
    peak['Brace']=peak.D10/peak.D00-1
    peak['Bar']=peak.D01/peak.D00-1
    peak['High']=peak.groupby(level=0).D00.rank(method='first',ascending=False)<=86
    assert len(peak)==4104 and sum(peak.High)==1032
    extra=[]
    for section,m0 in [('all',d),('high',d[d.High])]:
        for group,d0 in [('all',m0),('brace',m0[m0.Group=='lattice_brace']),('bar',m0[m0.Group=='lattice_crossbar'])]:
            for col in ['Local','Remote','Both','Interaction']:
                v=stats(d0[col])
                n=d0[abs(d0[col])>.05]
                extra.append(dict(subset=section,group=group,metric=col,**v,locations=n.PairID.nunique(),geometries=n.Geometry.nunique(),records=n.id.nunique()))
    for section,m0 in [('all',peak),('high',peak[peak.High])]:
        for v in ['Both','Brace','Bar']:
            results[section+'Peak'+v]=stats(m0[v])
    write('hybrid_limits.csv',p);write('hybrid_effect.csv',d)
    write('hybrid_peak.csv',peak.reset_index());write('hybrid_summary.csv',pd.DataFrame(extra));summary('hybrid_stats.json',results)
    print('PASS',dif)
    print(pd.DataFrame(extra).iloc[[1,3,13,15]].to_string(index=False))
if __name__=='__main__':
    if '--summary' not in sys.argv:run_check('--pilot'in sys.argv)
    if '--run' not in sys.argv:report('--pilot'in sys.argv)

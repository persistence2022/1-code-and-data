"""Check recomputed tables against the distributed numerical results."""
from common import *
def main():
    results=U/'projection/results'
    summary_rows=[]
    for file in sorted(results.glob('*.csv')):
        table=read(OUT/file.name); reference=read(file)
        assert table.shape==reference.shape and table.columns.equals(reference.columns),file.name
        for key in table:
            a=table[key];b=reference[key]
            exact=pd.api.types.is_integer_dtype(b) or pd.api.types.is_bool_dtype(b) or not pd.api.types.is_numeric_dtype(b)
            if exact:
                assert a.equals(b),(file.name,key)
                gap=0.
            else:
                x=a.to_numpy(float);y=b.to_numpy(float)
                assert np.isfinite(x).all() and np.isfinite(y).all(),(file.name,key)
                # Use relative accuracy for raw damage even when it is extremely small.
                strict=key in ('D00','D10','D01','D11','target','target130','base','Truth','Peak','Full','SelectedTrue','PredictedPeak','Damage1','Damage130')
                atol=0. if strict else 2e-12
                tol=atol+1e-10*np.maximum(abs(x),abs(y))
                gap=float(np.max(abs(x-y)))
                assert (abs(x-y)<=tol).all(),(file.name,key,gap)
            summary_rows.append([file.name,key,len(a),gap,exact])
    assert len(set(row[0] for row in summary_rows))==28
    write('numeric_comparison.csv',pd.DataFrame(summary_rows,columns=['Table','Column','Rows','MaxAbsDifference','ExactRequired']))
    jnt=read(OUT/'joint_response.csv').merge(read(OUT/'sample_points.csv'),on=['id','PairID'],validate='one_to_one')
    assert len(jnt)==16416 and (jnt.Rows==jnt.N).all()
    assert (jnt.Damage1/jnt.Truth-1).abs().max()<1e-10
    assert jnt.CountError.max()<1.e-10 and jnt.MaxRelativeError.max()<1.e-10
    assert jnt.Checks.sum()==123684 and (jnt.Interior<=jnt.Retained).all()
    assert (jnt.Retained<=jnt.Interior+4).all()
    group=read(OUT/'sample_groups.csv').sort_values(['id','Geometry'])
    assert np.array_equal(jnt.Stored.to_numpy().reshape(-1,4),np.repeat(group.Kept.to_numpy()[:,None],4,axis=1))
    q=read(OUT/'rank_summary.csv')
    v=q[(q.Method=='Covariance')&(q.Subset=='top_quarter')].iloc[0]
    assert (v.Cases,v.Different,v.PeakAbove05)==(1032,0,16)
    m=read(OUT/'branch_diagnostics.csv').merge(read(OUT/'residuals.csv'),on=['id','Critical'],validate='one_to_one')
    t=m[m.High & (abs(m.PeakError)>.05)]
    assert len(t)==16 and t.id.nunique()==13 and t.Geometry.nunique()==3
    assert (abs(t.PureCubicError)>.05).all()and (abs(t.ClosedError)>.05).sum()==14
    j=read(OUT/'verify_monotone.csv')
    assert j.cone_eligible.sum()==16416 and j.eligible.sum()==16074
    assert read(OUT/'verify_ranking.csv').iloc[:,1:].values.max()<1e-9
    assert read(OUT/'verify_order.csv').relative_gap.max()<1e-12
    assert read(OUT/'verify_six.csv').EqualMarginals.eq(1026).all()
    assert len(read(OUT/'hybrid_python.csv'))==32832
    assert read(OUT/'hybrid_counts.csv').MatchThin.sum()==31953
    assert len(read(OUT/'threshold_shortcut.csv'))==191
    assert len(read(OUT/'record_check.csv'))==342
    summary('verification.json',dict(status='PASS',tables=28,columns=len(summary_rows),midpoint_record_locations=16416,single_group_record_locations=32832,paired_analyses=4104,covariance_high_errors=len(t)))
    print('Projection comparisons passed:',len(summary_rows),'columns.')
if __name__=='__main__':main()

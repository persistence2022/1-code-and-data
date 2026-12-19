"""Conditional retention and damage errors, drawn from the projection tables."""
from engine import *

def tables(name,keys):
    paths=[study.parent/'projection/results',study.parent/'projection/evidence']
    if study.parent.name=='execution' and study.parent.parent.name=='checks':
        paths.append(study.parents[3]/'projection/evidence')
    root=next((p for p in paths if (p/'joint_response.csv').is_file()),None)
    if root is None:
        raise FileNotFoundError('Complete the projection analysis before drawing Figures 4 and 5.')
    frames={item:pd.read_csv(root/(item+'.csv'),float_precision='round_trip',encoding='utf-8-sig') for item in keys}
    return frames

def arrays(f,seq):
    """Save physical values in the native drawing and check the supplied arrays."""
    axes=[]
    for i,series in enumerate(seq,1):
        curves=[]
        for label,x,y in series:
            x=np.atleast_1d(np.asarray(x,dtype=float));y=np.atleast_1d(np.asarray(y,dtype=float))
            assert x.size==y.size and np.isfinite(x).all() and np.isfinite(y).all()
            curves.append(dict(type='line',Label=label,XData=x.tolist(),YData=y.tolist(),ZData=[]))
        axes.append(dict(tile=i,children=curves))
    path=dest/(f.name+'_arrays.json')
    path.write_text(json.dumps(dict(name=f.name,axes=axes),separators=(',',':'),ensure_ascii=False),encoding='utf-8')
    reference=here/'series'/(f.name+'.json')
    if reference.is_file():
        prior=json.loads(reference.read_text(encoding='utf-8'))
        assert prior['name']==f.name and len(prior['axes'])==len(axes)
        for a,b in zip(axes,prior['axes']):
            assert a['tile']==b['tile'] and len(a['children'])==len(b['children'])
            for s,t in zip(a['children'],b['children']):
                assert s['Label']==t['Label']
                for field in ('XData','YData'):
                    np.testing.assert_allclose(s[field],t[field],rtol=1.e-9,atol=5.e-11)
    f.save()

def band(f,left,y,labels,sz=KS,space=9):
    return f.leg(left+(PW+22)*.5,y,labels,sz=sz,gap=space,check=PW-24)

def barpair(f,x0,x1,ytop,yend,span,labels,values,formats,markers):
    a=Ax(f,(x0,ytop,x1-x0,yend-ytop),span[0],(0,3))
    a.frame(span[1],[],span[2],'',gx=True,xto=22,xsz=10.5)
    for i,(label,pair) in enumerate(zip(labels,values)):
        y=a.Y(2.5-i)
        f.text(x0-8,y,label,9.8,ink,'right')
        if i:f.line(x0-78,a.Y(3-i),x1,a.Y(3-i),grid,hair)
        for j,((col,sym,face),num) in enumerate(zip(markers,pair)):
            xx=a.X(num);yy=y+(-6.3 if not j else 6.3)
            f.line(x0,yy,xx,yy,col,lw)
            f.sym(xx,yy,sym,col,2.43,face,.95)
            f.text(xx+5.2,yy,formats.format(num),9.65,col,'left','b')

def F04():
    f=Fig('F04',362)
    f.source={'a':'../projection/results/order_example.csv','b':'../projection/results/increment_trace.csv','c':'../projection/results/hybrid_limits.csv','d':'../projection/results/baseline_by_geometry.csv and baseline_peak.csv'}
    data=tables(f.name,'order_example increment_trace hybrid_limits baseline_by_geometry baseline_peak'.split())
    d=data['order_example'];trace=data['increment_trace'];lim=data['hybrid_limits']
    seq=[[] for _ in range(4)]
    assert np.array_equal(d['sample'],np.arange(9))
    f.panel(1,0,0,PW,175)
    for letter,xl in [('A',56),('B',163)]:
        f.text(xl+44,8,'Order '+letter,10.9,ink,'center','b')
    for j,(n,col,lbl) in enumerate([('x',teal,'Load 1'),('y',blue,'Load 2'),('target',orange,'Difference')]):
        yy=51+46*j
        f.group('a / '+lbl)
        f.text(1.6,yy-12,lbl,9.15,ink,'left')
        for letter,xl in [('A',56),('B',163)]:
            z=d[letter+'_'+n].to_numpy()
            seq[0].append((letter+' '+lbl,d['sample'].values,z))
            f.line(xl,yy,xl+88,yy,grey,.63);f.line(xl,yy-26,xl,yy,grey,.63)
            f.text(xl-4,yy-25,'1' if j==2 else '6',8.85,slate,'right')
            f.text(xl-4,yy,'0',8.85,slate,'right')
            coords=[(xl+i*11,yy-(25 if j==2 else 25/6)*v) for i,v in enumerate(z)]
            f.path(coords,col,1.18)
            for i,(x,y) in enumerate(coords):
                if i in (2,6):
                    f.sym(x,y,'o',col,1.92,paper,.95)
                    if j==0:f.text(x-3.4,y-6.8,str(z[i]),8.9,col,'center','b')
                else:f.circ(x,y,1.35,col)
                if j==2 and i%2==0:
                    f.line(x,yy+1,x,yy+3,slate,.6)
                    f.text(x,yy+9,str(i),9.2)
    f.text(154,165,'Sample index',10.6)
    left=PW+GW
    f.panel(2,left,0,PW,175)
    band(f,left,8,[('Bounds',green,None,'whisker'),('Midpoint',blue,'o','point'),('Retain sample',orange,'^','point')],9.7,11)
    a=Ax(f,[307,25,212,118],(.25,20.75),(-.6,.6))
    a.frame([1,4,8,12,16,20],[-.6,-.3,0,.3,.6],'Increment ending at sample','Stress increment (MPa)',xto=22,yto=32)
    a.hline(0,slate,.85,dot)
    for c in ['MinMPa','MaxMPa','MidMPa','Retain']:
        seq[1].append((c,trace.Increment.values,trace[c].values))
    assert trace.loc[trace.Retain,'Increment'].to_list()==[7,15,16]
    for j in trace.itertuples():
        x=a.X(j.Increment);top=a.Y(j.MaxMPa);bottom=a.Y(j.MinMPa)
        assert -.6<j.MinMPa<=j.MidMPa<=j.MaxMPa<.6
        f.line(x,top,x,bottom,green,1.12)
        for y in [top,bottom]:f.line(x-3,y,x+3,y,green,1)
        f.circ(x,a.Y(j.MidMPa),1.50,blue,paper,.32)
        if j.Retain:
            f.sym(x,a.Y(.478),'^',orange,2.4,orange,.65)
            f.line(x,a.Y(.415),x,top-4,orange,.75,dot)
    # Show the sign ambiguity at the sixteenth increment in kPa.
    j=trace.iloc[15];assert j.Increment==16 and j.MinMPa<0<j.MaxMPa
    xm=a.X(11);f.text(xm,a.Y(.43),'Sample 16 (kPa)',9.7,ink,'center','b')
    x=lambda value:xm+8.3*(value+2.1)
    ymin=a.Y(.265);xleft=x(1000*j.MinMPa);xright=x(1000*j.MaxMPa)
    f.line(xleft,ymin,xright,ymin,green,1.3)
    f.line(x(0),ymin-6,x(0),ymin+6,slate,.85,dot)
    for m,n in [(xleft,j.MinMPa),(xright,j.MaxMPa)]:
        f.line(m,ymin-3,m,ymin+3,green,1)
        f.text(m,ymin+9,clean(f'{n*1000:+.2f}'),9.25,ink)
    f.circ(x(j.MidMPa*1000),ymin,1.65,blue,paper,.28)
    f.panel(3,0,185,PW,177)
    band(f,0,193,[('Inside box',green,'s','point'),('With positive scaling',blue,'o','point',paper)],9.95,12)
    counts=[[int(lim[key+test].sum())for test in ['Direct','Cone']] for key in ['Mid','Brace','Bar']]
    assert counts==[[47,48],[0,26],[0,27]]
    barpair(f,80,235,210,331,[(0,48),[0,12,24,36,48],'Covered locations (out of 48)'],['Midpoint','Braces only','Crossbars only'],counts,'{:d}',[(green,'s',green),(blue,'o',paper)])
    for k,n in enumerate(['Direct','Positive scaling']):
        seq[2].append((n,[1,2,3],np.array(counts)[:,k]))
    f.panel(4,left,185,PW,177)
    band(f,left,193,[('N',blue,'o','point',paper),('X3',orange,'^','point'),('Median, range',slate,'o','whisker'),('±5%',green,None,dot)],9.7,10)
    a=Ax(f,[307,210,212,121],(.5,6.5),(-6,6))
    a.frame([1,2,3,4,5,6],[-6,-3,0,3,6],'Tower configuration','Change at original peak (%)',xtl=['G01','G02','G03','G04','G05','G06'],yto=31,xto=22)
    a.hline(0,slate,.83,None)
    for b in (-5,5):a.hline(b,green,.9,dot)
    b=data['baseline_peak'];r=b[b.BaselinePeakHigh].groupby('Geometry').Remote.agg(['size','min','median','max']).reset_index()
    pd.testing.assert_frame_equal(r,data['baseline_by_geometry'],rtol=2.e-13,atol=1.e-15)
    for family in ('N','X3'):
        z=r[r.Geometry.str.startswith(family+'_')];assert len(z)==6
        for val in ['min','median','max']:seq[3].append((family+' '+val,np.arange(1,7),100*z[val].values))
    for k in r.itertuples():
        n=int(k.Geometry[-2:]);N=k.Geometry.startswith('N_')
        assert -6<100*k.min<=100*k.median<=100*k.max<6 and k.size==86
        color=blue if N else orange;x=a.X(n)+(-4.9 if N else 4.9)
        f.line(x,a.Y(100*k.min),x,a.Y(100*k.max),color,1.10)
        for val in [k.min,k.max]:f.line(x-3,a.Y(100*val),x+3,a.Y(100*val),color,.95)
        f.sym(x,a.Y(100*k.median),'o' if N else '^',color,2.1,paper if N else color,.9 if N else .53)
    arrays(f,seq)

def F05():
    f=Fig('F05',362)
    f.source={'a':'../projection/results/six_effect.csv','b':'../projection/results/rank_summary.csv','c':'../projection/results/ranks.csv','d':'../projection/results/branch_diagnostics.csv and residuals.csv'}
    seq=[[] for j in range(4)]
    d=tables(f.name,'six_effect ranks rank_summary branch_diagnostics residuals'.split())
    fx=d['six_effect'];rank=d['ranks'];rs=d['rank_summary'];cov=rank[rank.Method=='Covariance']
    both=d['branch_diagnostics'].merge(d['residuals'],on=['id','Critical'],validate='one_to_one')
    hit=both[both.High & (both.PeakError.abs()>.05)].sort_values('PeakError')
    all0=fx[fx.Subset=='all'].set_index('PairID')
    high=fx[fx.Subset=='top_quarter'].set_index('PairID')
    assert len(hit)==16 and len(all0)==len(high)==48 and len(cov)==4104 and cov.High.sum()==1032
    f.panel(1,0,0,PW,175)
    band(f,0,8,[('N',blue,'o','point',paper),('X3',orange,'^','point'),('Equality',slate,None,dash),('5%',green,None,dot)],9.85,11)
    a=Ax(f,(39,25,210,118),(.20,45),(.015,45),True,True)
    a.frame([.2,.5,1,2,5,10,20,40],[.02,.1,.5,2,10,40],'Minimax error, all records (%)','Minimax error, top quarter (%)',xto=22,yto=33,tx=9.2,ty=9.2)
    f.line(a.X(.2),a.Y(.2),a.X(45),a.Y(45),slate,refw,dash)
    a.hline(5,green,.91,dot);a.vline(5,green,.91,dot)
    for key,c,m,face in [('N',blue,'o',paper),('X3',orange,'^',orange)]:
        block=all0.loc[all0.Topology==key]
        xx=100*block.BestWorstError.values;yy=100*high.loc[block.index].BestWorstError.values
        seq[0].append((key,xx,yy))
        for x,y in zip(xx,yy):
            assert .2<x<45 and .015<y<45 and y<=x+1.e-10
            f.sym(a.X(x),a.Y(y),m,c,2.15,face,.95 if m=='o' else .58)
    left=PW+GW
    f.panel(2,left,0,PW,175)
    band(f,left,8,[('Different location',green,'s','point'),('Absolute peak error > 5%',blue,'o','point')],9.4,9)
    keys=['Driver','Diagonal','Covariance']
    r=rs[rs.Subset=='all'].set_index('Method').loc[keys]
    counts=r[['Different','PeakAbove05']].to_numpy()*100/4104
    for j,n in enumerate(['Different location','Peak error above 5 percent']):seq[1].append((n,[1,2,3],counts[:,j]))
    barpair(f,349,518,25,143,[(0,33),[0,5,10,15,20,25,30],'Share of 4,104 comparisons (%)'],['One coefficient','Variances only','Full covariance'],counts,'{:.2f}',[(green,'s',green),(blue,'o',blue)])
    f.panel(3,0,185,PW,177)
    lightdots='#A8BDCB'
    band(f,0,193,[('Others',lightdots,'o','point'),('Top 86, ≤5%',blue,'o','point'),('Top 86, >5%',orange,'^','point')],9.65,8)
    a=Ax(f,(39,210,210,121),(6e-15,2.5e-4),(-20,40),True,False)
    a.frame(tk([-14,-12,-10,-8,-6,-4]),[-20,-10,0,10,20,30,40],'Peak damage per record','Peak damage error (%)',xto=22,yto=32)
    sets=[(cov[~cov.High],.73,lightdots,'o','Other'),(cov[cov.High & (cov.PeakError.abs()<=.05)],.81,blue,'o','Top 86 at or below 5 percent'),(cov[cov.High & (cov.PeakError.abs()>.05)],1.93,orange,'^','Top 86 above 5 percent')]
    for block,r,c,m,key in sets:
        seq[2].append((key,block.Peak.values,block.PeakError.values*100))
        for k in block.itertuples():
            assert -20<100*k.PeakError<40 and 6e-15<k.Peak<2.5e-4
            f.sym(a.X(k.Peak),a.Y(100*k.PeakError),m,c,r,c,.18)
        if key=='Other':
            for v in [-5,5]:a.hline(v,green,.84,dot)
    f.panel(4,left,185,PW,177)
    band(f,left,193,[('Two slopes',blue,'o','point'),('Cubic',orange,'s','point',paper),('Closed block',purple,'^','point')],9.8,12)
    a=Ax(f,(307,210,212,121),(.32,16.68),(-10,34))
    a.frame([1,4,8,12,16],[-10,0,10,20,30],'Rank by signed two-slope error','Damage error (%)',yto=31,xto=22)
    for val in [-5,5]:a.hline(val,green,.85,dot)
    for field,offset,color,marker,face,rad,wd in [('ClosedError',-3.85,purple,'^',purple,1.73,.4),('PeakError',0,blue,'o',blue,1.64,.38),('PureCubicError',3.85,orange,'s',paper,1.68,.8)]:
        seq[3].append((field,np.arange(1,17),100*hit[field].values))
        for j,val in enumerate(hit[field],1):
            assert -10<100*val<34
            f.sym(a.X(j)+offset,a.Y(100*val),marker,color,rad,face,wd)
    arrays(f,seq)


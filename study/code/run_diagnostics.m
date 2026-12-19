function run_diagnostics(root)
[root,c]=analysis_setup(root);
assert(c.LowSlope==5 && c.HighSlope==3 && c.PrimaryDomainFactor==3);
out=fullfile(root,'results','diagnostics');
if ~isfolder(out),mkdir(out);end
v=load(fullfile(root,'results','core','prepared.mat'),'S','R');
Q=readtable(fullfile(root,'results','core','queries.csv'),'TextType','string');
assert(height(Q)==144 && numel(unique(Q.QueryID))==144);
local_checks(v.S,v.R,Q,c,out);
classify(v.S,v.R,Q,c,out);
classify_intervals(v.S,v.R,c,out);
conditioning(v.S,c,out);
recenter(root,c,out);
fprintf('Completed interval, stability and scaling analyses.\n');
end

function local_checks(S,R,Q,c,out)
requests={}; missing={}; sample={};
for ch=["My","Mz"]
 s=S([S.channel]==ch);
 dom=R([R.id]==ch+"_Domain3"); bins=R([R.id]==ch+"_Uniform3");
 sp=Q(Q.Channel==ch,:);
 D=@(a) fatigue.kernel(s.r,a,c)*s.n;
 E=@(a) (fatigue.kernel(bins.r,a,c)*bins.n)./D(a)-1;
 for radius=c.UncertaintyRadii(:)'
  n=0;pos=0;neg=0;worst=0;local=0;
  for j=1:height(sp)
   a=sp.EffectiveA(j);b=a*[1-radius,1+radius];
   if b(1)<dom.b(1) || b(2)>dom.b(2),continue;end
   n=n+1;
   key=sp.QueryID(j);three=E([b(1);a;b(2)]);
   if radius>0
    env=fatigue.damage_envelope(s.r,s.n,bins.r,bins.n,b,c);
    mi=env.minimum;ma=env.maximum;atmin=env.minAt;atmax=env.maxAt;
   else
    mi=three(2);ma=three(2);atmin=a;atmax=a;
   end
   mpos=double(max(three)<0 && ma>0);
   mneg=double(min(three)>0 && mi<0);
   assert(max(three)<=ma+1e-13 && min(three)>=mi-1e-13);
   gr=linspace(b(1),b(2),101)';ed=E(gr);
   assert(max(ed)<=ma+1e-13 && min(ed)>=mi-1e-13);
   pos=pos+mpos;neg=neg+mneg;worst=max(worst,max(abs([mi,ma])));
   local=max(local,max(abs([mi,ma]))-max(abs(three)));
   requests(end+1,:)={ch,key,radius,b(1),a,b(2),three(1),three(2),three(3),atmin,mi,atmax,ma,mpos,mneg};
   if key=="N_G01_lattice_brace_FAT_MZ_G130" && radius==.02
    x=unique([linspace(b(1),b(2),301)';env.coefficient;a]);
    ref=D(x);binned=fatigue.kernel(bins.r,x,c)*bins.n;
    for h=1:numel(x)
     sample(end+1,:)={x(h),ref(h),binned(h),binned(h)/ref(h)-1,double(x(h)==a),double(x(h)==atmax),double(any(x(h)==b)),double(any(x(h)==env.coefficient(env.other & ~env.full)))};
    end
   end
  end
  missing(end+1,:)={ch,radius,height(sp),n,pos,neg,worst,local};
 end
end
assert(~isempty(sample));
tab(out,'requests',requests,{'Channel','QueryID','Radius','Lower','Centre','Upper','ErrLower','ErrCentre','ErrUpper','MinAt','MinError','MaxAt','MaxError','MissedPositive','MissedNegative'});
tab(out,'sign_changes',missing,{'Channel','Radius','Total','Accepted','MissedPositive','MissedNegative','LargestAbsError','MaxAbsGap'});
tab(out,'torsion_detail',sample,{'Coefficient','FullDamage','BinnedDamage','SignedError','Centre','Peak','EndPoint','NewKnee'});
end

function conditioning(S,c,out)
meta={};vec={};knots={};
for ch=["My","Mz"]
 s=S([S.channel]==ch);
 r=s.r(:);n=s.n(:);a=sort(unique(s.train(:)));k=c.KneeStress;
 in=r>k/a(end) & r<k/a(1);cr=k./r;u=sort(cr(in));
 if ch=="Mz",designs=1:10;assert(numel(u)==19);else,designs=0;end
 for h=designs
  if h==0
   pts=a;
  else
   groups=2*ones(10,1);groups(h)=1;cuts=cumsum(groups);cuts=cuts(1:end-1);
   pts=[a(1);(u(cuts)+u(cuts+1))/2;a(end)];
  end
  assert(all(diff(pts)>0)&&~any(pts==cr','all'));
  G=fatigue.kernel(r,pts,c);D=G*n;L=G.*(pts*r'<k);
  z=r/max(r);m3=n.*z.^3;m5=n.*z.^5;
  C=[n'/sum(n);G.*n'./D;m3'/sum(m3);m5'/sum(m5);L.*n'./D];
  [~,Y,V]=svd(C,'econ');sv=diag(Y);rk=sum(sv>sv(1)*1e-12);
  assert((h==0 && rk==10)||(h>0 && rk==22));
  v=V(:,rk);index=find(in);[~,J]=max(abs(v(in)));i=index(J);
  eta=.1*v/v(i);nh=n.*(1+eta);
  assert(min(nh)>0 && abs(max(abs(eta(in)))-.1)<1e-13);
  gErr=(G*(nh-n))./D;lErr=(L*(nh-n))./D;
  epsilon=max(abs([gErr;lErr]));residual=max(abs(C*eta));
  e=fatigue.damage_envelope(r,n,r,nh,[pts(1) pts(end)],c);
  [amp,T]=two_knot_bound(r,n,nh,pts,c);
  assert(e.maxAbsolute<=amp*epsilon+5e-14);
  meta(end+1,:)={ch,h,numel(pts),size(C,1),rk,sv(1),sv(rk),sv(1)/sv(rk),r(i),min(nh./n),max(abs(eta(in))),residual,epsilon,e.maxAbsolute,amp,amp*epsilon};
  for j=1:numel(r),vec(end+1,:)={ch,h,r(j),n(j),double(in(j)),eta(j)};end
  for j=1:size(T,1),knots(end+1,:)=[{ch,h},num2cell(T(j,:))];end
 end
end
tab(out,'conditioning',meta,{'Channel','SingletonBand','Anchors','Rows','Rank','LargestSV','SmallestRetainedSV','SVRatio','PeakRange','MinWeightRatio','InteriorChange','ConstraintResidual','BranchResidual','DamageChange','GainBound','ErrorBound'});
tab(out,'weight_directions',vec,{'Channel','SingletonBand','Range','Count','Interior','RelativeChange'});
tab(out,'crossing_bounds',knots,{'Channel','SingletonBand','Crossing','Anchor','PowerRatio','LowShare','Gain','SignedError','ReconstructedError'});
end

function recenter(root,c,out)
s=readtable(fullfile(root,'results','archive','full','spectrum_nodes.csv'));
p=readtable(fullfile(root,'results','archive','full','domain_summary.csv'),'TextType','string');
p=p(p.a0==1 & p.rho==2,:);assert(height(p)==342 && numel(unique(p.run_id))==342);
c.KneeStress=1;c.KneeCycles=1;
alpha=2.^linspace(-1,1,c.ArchiveProbes)';j=(1+numel(alpha))/2;
records={};agg={};
for t=0:1/8:1
 A=zeros(height(p),10);
 for h=1:height(p)
  id=p.run_id(h);sel=s.run_id==id;
  r=s.range_Nm(sel);n=s.cycle_weight(sel);assert(all(diff(r)>0)&&all(n>0));
  z=r/r(end);r0=sqrt(r(1)*r(end));
  star=r(end)*sqrt(sum(n.*z.^5)/sum(n.*z.^3));
  ref=r0*(star/r0)^t;x=r/ref;
  G=fatigue.kernel(x,alpha,c);D=G*n;
  f=sum(n(x<1).*x(x<1).^5)/D(j);q=fatigue.domain(x,n,[.5 2],c);
  exact=fatigue.kernel(q.r,alpha,c)*q.n;
  ep=max(abs(exact./D-1));payload=(numel(q.r)+1)/numel(r);
  e=D(j)*alpha.^3./D-1;maxE=max(abs(e));
  assert(ep<1e-12 && abs(maxE-max(abs(e([1 end]))))<1e-12 && all(diff(e)<=1e-12));
  shares=G(j,:)'.*n/D(j);
  tau=alpha(1:j);loPart=(1-tau.^2)*f;
  high=(x>=1);v=tau*x(high)';
  moved=max(0,1-v.^2)*shares(high);
  deficit=loPart+moved;
  assert(min(deficit)>=0 && max(deficit)<1 && all(moved>=0));
  assert(max(abs(e(1:j)-deficit./(1-deficit)))<1e-12);
  assert(all((e(1:j)>1)==(deficit>.5)));
  assert(abs(e(1)-moved(1)/(1-deficit(1))-loPart(1)/(1-deficit(1)))<1e-12);
  if t==0
   assert(abs(p.positive_payload_ratio(h)-payload)<1e-12 && abs(p.max_scalar3_relative_error(h)-maxE)<1e-12);
  elseif t==1
   assert(abs(sum(n.*x.^5)/sum(n.*x.^3)-1)<2e-14);
  end
  records(end+1,:)={id,p.stratum_id(h),t,r0,star,ref,star/r0,f,e(1),e(end),maxE,payload,ep,q.countError,loPart(1),moved(1),deficit(1)};
  A(h,:)=[star/r0,f,maxE,payload,ep,q.countError,maxE>.01,loPart(1),moved(1),deficit(1)];
 end
 agg(end+1,:)={t,height(p),height(p)*numel(alpha),median(A(:,1)),median(A(:,2)),median(A(:,3)),min(A(:,3)),max(A(:,3)),median(A(:,4)),max(A(:,5)),max(A(:,6)),sum(A(:,7)),...
     median(A(:,8)),median(A(:,9)),median(A(:,10)),max(A(:,8)),min(A(:,10)),...
     sum(A(:,9)>A(:,8)),sum(A(:,8)>.5),sum(A(:,10)>.5)};
end
tab(out,'scale_records',records,{'Run','Stratum','Fraction','GeometricScale','MomentScale','ReferenceRange','ScaleRatio','CentreShare','LowerCubic','UpperCubic','MaxCubic','StorageRatio','MaxExact','CountError','LowDeficit','CrossingDeficit','TotalDeficit'});
tab(out,'scale_summary',agg,{'Fraction','Records','Probes','MedianScaleRatio','MedianCentreShare','MedianMaxCubic','SmallestMaxCubic','LargestMaxCubic','MedianStorageRatio','LargestExactError','LargestCountError','AboveOnePercent',...
 'MedianLowDeficit','MedianCrossingDeficit','MedianTotalDeficit','MaxLowDeficit','MinTotalDeficit',...
 'CrossingLarger','LowAboveHalf','TotalAboveHalf'});
end
function tab(folder,name,A,H)
T=cell2table(A,'VariableNames',H);
fatigue.write(T,fullfile(folder,[name '.csv']));
end

function classify(S,R,Q,c,out)
s=S([S.channel]=="Mz");d=R([R.id]=="Mz_Domain3");
z=Q(Q.Channel=="Mz",:);a=z.EffectiveA;
assert(all(a>=d.b(1) & a<=d.b(2)));
D=fatigue.kernel(s.r,a,c)*s.n;target=1;
ids=["Mz_Pooled","Mz_Domain3","Mz_Uniform3","Mz_Positive"+(1:5)];
rows={};values={};
for id=ids
 t=R([R.id]==id);
 y=fatigue.kernel(t.r,a,c)*t.n;
 u=fatigue.damage_envelope(s.r,s.n,t.r,t.n,d.b,c);
 lo=d.b(1);hi=d.b(2);
 assert(fatigue.kernel(t.r,lo,c)*t.n<target && fatigue.kernel(t.r,hi,c)*t.n>=target);
 for j=1:66
  m=(lo+hi)/2;
  if fatigue.kernel(t.r,m,c)*t.n>=target,hi=m;else,lo=m;end
 end
 assert(abs(fatigue.kernel(t.r,hi,c)*t.n-target)<1e-12);
 lower=y<target*(1+u.minimum);upper=y>=target*(1+u.maximum);
 assert(~any(lower & upper) && all(D(lower)<target) && all(D(upper)>=target));
 below=(D>=target & y<target);above=(D<target & y>=target);
 rows(end+1,:)={id,numel(t.r),target,numel(a),sum(D>=target),sum(y>=target),sum(below),sum(above),u.minimum,u.maximum,sum(lower),sum(upper),sum(~lower & ~upper),hi};
 for i=1:numel(a)
  values(end+1,:)={id,z.QueryID(i),a(i),D(i),y(i),double(below(i)),double(above(i)),double(lower(i)),double(upper(i))};
 end
end
tab(out,'decisions',rows,{'RepID','Ranges','Threshold','Queries','ReferenceAboveOrEqual','ComputedAboveOrEqual','CrossedDown','CrossedUp','MinError','MaxError','CertainBelow','CertainAboveOrEqual','CheckFull','ThresholdCoefficient'});
tab(out,'decision_queries',values,{'RepID','QueryID','Coefficient','ReferenceDamage','Damage','CrossedDown','CrossedUp','CertainBelow','CertainAboveOrEqual'});
end

function classify_intervals(S,R,c,out)
s=S([S.channel]=="Mz");d=R([R.id]=="Mz_Domain3");
U=readtable(fullfile(out,'requests.csv'),'TextType','string');
U=U(U.Channel=="Mz",:);
ids=["Mz_Pooled","Mz_Domain3","Mz_Uniform3","Mz_Positive"+(1:5)];
alls={};events={};
for id=ids
 t=R([R.id]==id);
 env=fatigue.damage_envelope(s.r,s.n,t.r,t.n,d.b,c);
 mn=1+env.minimum;mx=1+env.maximum;
 assert(mn>0 && mx>=mn);
 for rad=c.UncertaintyRadii(:)'
  u=U(abs(U.Radius-rad)<1e-12,:);len=height(u);
  assert(len>0 && all(u.Lower>=d.b(1) & u.Upper<=d.b(2)));
  a=[u.Lower,u.Upper];
  f=reshape(fatigue.kernel(s.r,a(:),c)*s.n,len,2);
  y=reshape(fatigue.kernel(t.r,a(:),c)*t.n,len,2);
  assert(all(f(:,2)>=f(:,1)) && all(y(:,2)>=y(:,1)));
  assert(all(f>=y/mx-1e-12 & f<=y/mn+1e-12,'all'));
  truth=sum(f>=1,2);raw=sum(y>=1,2);
  z=-ones(len,1);
  z(y(:,2)<mn)=0;
  z(y(:,1)>=mx)=2;
  z(y(:,1)<mn & y(:,2)>=mx)=1;
  need=z<0;mask=raw~=truth;
  assert(all(z(~need)==truth(~need)) && all(need(mask)));
  final=z;final(need)=truth(need);assert(isequal(final,truth));
  alls(end+1,:)={id,rad,len,sum(truth==0),sum(truth==1),sum(truth==2),...
      sum(mask),sum(need),sum(~need),sum(final~=truth)};
  for j=1:len
   events(end+1,:)={id,rad,u.QueryID(j),a(j,1),a(j,2),f(j,1),f(j,2),...
      y(j,1),y(j,2),truth(j),raw(j),z(j),final(j)};
  end
 end
end
tab(out,'interval_decisions',alls,{'RepID','Radius','Eligible','Below','Straddles','AboveOrEqual','Changed','Refer','Resolved','RemainingChanges'});
tab(out,'interval_decision_queries',events,{'RepID','Radius','QueryID','Lower','Upper','RefLower','RefUpper','PredLower','PredUpper','TruthClass','ApproxClass','ScreenClass','FinalClass'});
end

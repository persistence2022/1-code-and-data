function tail_extension(root)
[root,c]=analysis_setup(root);
assert(c.LowSlope>c.HighSlope && c.HighSlope>0);
s0=fullfile(root,'results','core');out=fullfile(root,'results','envelopes');
load(fullfile(s0,'prepared.mat'),'S','R');
Q=readtable(fullfile(s0,'queries.csv'),'TextType','string');
summary={};curve={};k=c.KneeStress;p=c.LowSlope;q=c.HighSlope;
for ch=["My","Mz"]
 s=S([S.channel]==ch);r=s.r(:);n=s.n(:);a=Q.EffectiveA(Q.Channel==ch);
 for f=c.DomainFactors(:).'
  d=R([R.id]==ch+"_Domain"+string(f));b=d.b;
  L=r<=k/b(2);H=r>=k/b(1);
  al=0;au=Inf;az=NaN;at=NaN;
  if nnz(L)>2,au=k/max(r(L));end
  if nnz(H)>2
   al=k/min(r(H));at=k/max(r(H));
   z=r(H)/max(r(H));w=n(H);wc=d.n(d.r>=k/b(1));wc=wc(:);
   assert(numel(wc)==2 && wc(1)>w(1) && wc(2)>w(end));
   dw=-w;dw([1,end])=dw([1,end])+wc;
   u=sort(1./z.^(p-q));e=min(u*z'.^p,ones(size(u))*z'.^q)*dw;
   assert(e(1)>0 && e(end-1)<0 && abs(e(end))<1e-12*sum(w));
   j=find(e(1:end-1)<=0,1);assert(~isempty(j)&&j>1);
   u0=u(j-1)+e(j-1)*(u(j)-u(j-1))/(e(j-1)-e(j));
   az=at*u0^(1/(p-q));assert(at<az && az<al);
  end
  er=@(x)(fatigue.kernel(d.r,x,c)*d.n)./(fatigue.kernel(r,x,c)*n)-1;
  assert(al<=b(1)&&au>=b(2));
  in=a>=al & a<=au;inc=a>=b(1) & a<=b(2);ye=er(a);
  assert(all(~inc | in)&&max(abs(ye(in)))<1e-12 && all(ye(a>au)<0));
  if al>0
   assert(abs(er(az))<1e-12 && all(ye(a<az)>0) && all(ye(a>az & a<al)<0));
  end
  [emin,jmin]=min(ye);nmax=nnz(a>au);nmin=nnz(a<al);
  deltas=c.UncertaintyRadii(:).'; ac=@(lo,hi)sum(a*(1-deltas)>=lo & a*(1+deltas)<=hi,1);
  counts=[ac(b(1),b(2)),ac(al,au)];assert(numel(counts)==8);
  summary(end+1,:)={ch,f,b(1),b(2),nnz(L),nnz(H),al,au,at,az,nmin,nmax,emin,a(jmin),max(abs(ye(in))),counts(1),counts(2),counts(3),counts(4),counts(5),counts(6),counts(7),counts(8)};
  if ch=="My" && any(f==[1,3])
   if f==1,lo=0.81*at;hi=1.05*al;else,lo=min(a)*.91;hi=max(a)*1.03;end
   knees=k./r;kn=knees(knees>=lo & knees<=hi);t=[al;au;at;az;b(:)];t=t(t>=lo & t<=hi);
   aq=a(a>=lo & a<=hi);x=unique([linspace(lo,hi,801)';t;kn;aq]);y=er(x);
   if f==1
    assert(all(y(x<az)>-1e-12) && all(y(x>az & x<al)<1e-12));
   else,assert(all(y(x>au)<1e-12));end
   for i=1:numel(x)
    curve(end+1,:)={ch,f,x(i),y(i),double(any(x(i)==aq)),double(any(x(i)==kn)),double(x(i)==az),double(x(i)>=al && x(i)<=au)};
   end
  end
 end
end
T=cell2table(summary,'VariableNames',{'Channel','Factor','Lower','Upper','LowRanges','HighRanges','ExactLower','ExactUpper','FirstHighKnee','IsolatedEquality','Below','Above','MinSignedQueryError','AtMin','MaxExactError','Accepted0','Accepted2','Accepted5','Accepted10','Exact0','Exact2','Exact5','Exact10'});
fatigue.write(T,fullfile(out,'tail_intervals.csv'));
fatigue.write(cell2table(curve,'VariableNames',{'Channel','Factor','EffectiveA','SignedError','Query','Knee','IsolatedEquality','ExactInterval'}),fullfile(out,'tail_curves.csv'));
fprintf('Analytical extension: %d spectra, %d illustrative evaluations.\n',height(T),size(curve,1));
end

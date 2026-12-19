function run_envelopes(root)
[root,c]=analysis_setup(root);
source=fullfile(root,'results','core');target=fullfile(root,'results','envelopes');
if ~isfolder(target),mkdir(target);end
load(fullfile(source,'prepared.mat'),'S','R');
queries=readtable(fullfile(source,'queries.csv'),'TextType','string');
summary={};events={};curves={};
for ch=["My","Mz"]
 s=S([S.channel]==ch);
 for f=c.DomainFactors(:).'
  d=R([R.id]==ch+"_Domain"+string(f));b=d.b;
  q=queries.EffectiveA(queries.Channel==ch);q=q(q>=b(1)&q<=b(2));
  assert(~isempty(q));
  for id=[ch+"_Domain"+string(f),ch+"_Uniform"+string(f),ch+"_Positive"+string(1:5)]
   t=R([R.id]==id);assert(isscalar(t));
   out=fatigue.damage_envelope(s.r,s.n,t.r,t.n,b,c);
   knots=out.coefficient;err=out.error;
   E=@(a) (fatigue.kernel(t.r,a,c)*t.n)./(fatigue.kernel(s.r,a,c)*s.n)-1;
   g=logspace(log10(b(1)),log10(b(2)),31)';g([1,end])=b(:);
   dense=logspace(log10(b(1)),log10(b(2)),1201)';dense([1,end])=b(:);
   control=knots(1:end-1)+(knots(2:end)-knots(1:end-1))*[.25,.5,.75];
   interior=reshape(E(control(:)),size(control));slack=5e-13*max(1,out.maxAbsolute);
   assert(all(interior>=min(err(1:end-1),err(2:end))-slack & interior<=max(err(1:end-1),err(2:end))+slack,'all'));
   qe=E(q);ge=E(g);de=E(dense);
   assert(max(abs([qe;ge;de]))<=out.maxAbsolute+slack);
   if t.method=="Domain",assert(out.maxAbsolute<1e-12);end
   [lo,hi]=deal(out.minAt,out.maxAt);
   if out.maxAbsolute<1e-12,lo=NaN;hi=NaN;end
   summary(end+1,:)={ch,f,id,numel(t.r),b(1),b(2),numel(q),min(qe),max(qe),out.atEnd,out.fullOnlyMin,out.fullOnlyMax,...
        max(abs(ge)),max(abs(de)),out.minimum,out.maximum,lo,hi,out.maxAbsolute};
   for k=1:numel(knots)
    events(end+1,:)={ch,f,id,knots(k),double(out.endpoint(k)),double(out.full(k)),double(out.other(k)),err(k)};
   end
   if t.method=="Uniform" && f==c.PrimaryDomainFactor
    a=unique([knots;dense;q]);y=E(a);
    for k=1:numel(a)
     curves(end+1,:)={ch,f,id,a(k),y(k),double(any(q==a(k))),double(any(knots(out.full)==a(k))),double(any(knots(out.other)==a(k)))};
    end
   end
  end
 end
end
fatigue.write(cell2table(summary,'VariableNames',{'Channel','Factor','RepID','Ranges','Lower','Upper','Queries','QueryMin','QueryMax','EndpointAbs',...
 'FullKneeMin','FullKneeMax','Grid31Abs','Grid1201Abs','SignedMin','SignedMax','AtMin','AtMax','ContinuousAbs'}),fullfile(target,'envelopes.csv'));
fatigue.write(cell2table(events,'VariableNames',{'Channel','Factor','RepID','EffectiveA','Endpoint','FullKnee','ComparisonKnee','SignedError'}),fullfile(target,'events.csv'));
fatigue.write(cell2table(curves,'VariableNames',{'Channel','Factor','RepID','EffectiveA','SignedError','Query','FullKnee','ComparisonKnee'}),fullfile(target,'binned_curves.csv'));
fprintf('Computed %d spectrum and interval pairs with %d event values.\n',size(summary,1),size(events,1));
end

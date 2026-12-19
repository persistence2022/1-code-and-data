function evaluate_spectra(root)
[root,c]=analysis_setup(root);verify_dependencies_manifest(root);
out=fullfile(root,'results','core');load(fullfile(out,'prepared.mat'),'S','R');
Q=readtable(fullfile(root,'results','geometry','new_queries.csv'),'TextType','string');
assert(height(Q)==144&&numel(unique(Q.QueryID))==144&&all(Q.EffectiveA>0));fatigue.write(Q,fullfile(out,'queries.csv'));
E={};U={};M={};
for k=1:numel(S)
 s=S(k);q=Q(Q.Channel==s.channel,:);a=q.EffectiveA;ref=fatigue.kernel(s.r,a,c)*s.n;
 for j=find([R.channel]==s.channel)
  p=R(j);policies="direct";if p.method=="Domain",policies=["direct","pooled","prefix"];end
  for pol=policies
   [d,used]=fatigue.evaluate(p,s,a,c,pol);in=a>=p.b(1)&a<=p.b(2);accepted=true(size(a));
   if p.method=="Domain"&&pol=="direct",accepted=in;end
   bytes=p.bytes;if pol=="pooled",bytes=bytes+16*numel(s.r);elseif pol=="prefix",bytes=bytes+24*numel(s.r)+24;end
   for ii=1:height(q)
    E(end+1,:)={q.QueryID(ii),p.id,p.channel,p.method,p.factor,pol,a(ii),in(ii),accepted(ii),used(ii)&&pol~="direct",ref(ii),d(ii),abs(d(ii)/ref(ii)-1),numel(p.r),p.bytes,bytes};
   end
  end
  if p.method=="Domain"
   for radius=c.UncertaintyRadii(:).'
    lo=a*(1-radius);hi=a*(1+radius);guard=lo>=p.b(1)&hi<=p.b(2);
    dl=fatigue.kernel(s.r,lo,c)*s.n;dh=fatigue.kernel(s.r,hi,c)*s.n;
    pl=fatigue.kernel(p.r,lo,c)*p.n;ph=fatigue.kernel(p.r,hi,c)*p.n;
    for ii=1:height(q)
     U(end+1,:)={q.QueryID(ii),p.id,p.channel,p.factor,radius,lo(ii),hi(ii),guard(ii),dl(ii),dh(ii),(dh(ii)-dl(ii))/ref(ii),max(abs([pl(ii)/dl(ii)-1,ph(ii)/dh(ii)-1]))};
    end
   end
  end
 end
 b=exp(mean(log(s.bounds))+[-1,1]*diff(log(s.bounds))/2*4);
 a=exp(linspace(log(b(1)),log(b(2)),1201)).';G=fatigue.kernel(s.r,a,c);D=G*s.n;
 flow=sum((a*s.r.'/c.KneeStress<1).*G.*s.n.',2)./D;
 selected=find([R.channel]==s.channel & ([R.method]=="Positive"&[R.factor]==1 | [R.method]=="Domain"&[R.factor]==c.PrimaryDomainFactor | [R.method]=="Uniform"&[R.factor]==c.PrimaryDomainFactor));
 for j=selected
  p=R(j);gh=fatigue.kernel(p.r,a,c);dh=gh*p.n;fh=sum((a*p.r.'/c.KneeStress<1).*gh.*p.n.',2)./dh;
  for ii=1:numel(a),M(end+1,:)={s.channel,p.id,p.method,a(ii),D(ii),dh(ii),dh(ii)/D(ii),flow(ii),fh(ii),2*(fh(ii)-flow(ii))};end
 end
end
T=cell2table(E,'VariableNames',{'QueryID','RepID','Channel','Method','Factor','Policy','EffectiveA','InDomain','Accepted','FallbackUsed','ReferenceDamage','Damage','RelError','CoreNodes','CoreBytes','ResidentBytes'});
T.ReturnedFiniteValue=isfinite(T.Damage);
T.WithinErrorTolerance=T.RelError<=c.RelativeTolerance;
T.DeclaredExactDomain=(T.Method=="Domain")&T.InDomain;
fatigue.write(T,fullfile(out,'evaluations.csv'));
T=cell2table(U,'VariableNames',{'QueryID','RepID','Channel','Factor','Radius','ALower','AUpper','AcceptedGuard','DamageLower','DamageUpper','RelativeWidth','EndpointRelError'});fatigue.write(T,fullfile(out,'uncertainty.csv'));
T=cell2table(M,'VariableNames',{'Channel','RepID','Method','EffectiveA','ReferenceDamage','Damage','Ratio','SourceLowFraction','RepLowFraction','LogRatioSlope'});fatigue.write(T,fullfile(out,'mechanism.csv'));
fprintf('Formal core: %d queries, %d method-query records.\n',height(Q),size(E,1));
end

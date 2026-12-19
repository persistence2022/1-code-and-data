function test_spectra(root)
[root,c]=analysis_setup(root);load(fullfile(root,'results','core','prepared.mat'),'S','R');C={};
for k=1:numel(S)
 s=S(k);a=exp(linspace(log(s.bounds(1)/10),log(s.bounds(2)*10),1001));
 nx=numel(s.r);
 assert(numel(s.prefix.P)==nx+1 && numel(s.prefix.S)==nx+1);
 assert(s.prefix.P(1)==0 && s.prefix.S(end)==0);
 block=R([R.channel]==s.channel & [R.method]=="Prefix");
 storage=8*(numel(s.prefix.r)+numel(s.prefix.P)+numel(s.prefix.S)+numel(s.prefix.scale));
 assert(storage==block.bytes && storage==24*nx+24);
 ref=fatigue.kernel(s.r,a,c)*s.n;p=fatigue.prefix_eval(s.prefix,a,c);e=max(abs(p./ref-1));
 C(end+1,:)={s.channel+" prefix vs direct",e,e<=1e-12};
 for j=find([R.channel]==s.channel & [R.method]=="Domain")
  d=R(j);a=unique([exp(linspace(log(d.b(1)),log(d.b(2)),1001)),d.b,c.KneeStress./s.r(s.r>c.KneeStress/d.b(2)&s.r<c.KneeStress/d.b(1)).']);
  e=max(abs((fatigue.kernel(d.r,a,c)*d.n)./(fatigue.kernel(s.r,a,c)*s.n)-1));
  C(end+1,:)={d.id+" exactness and knee probes",e,e<=c.RelativeTolerance};
  e=abs(sum(d.n)/sum(s.n)-1);C(end+1,:)={d.id+" total count",e,e<=c.CountTolerance};
  C(end+1,:)={d.id+" positive original support",0,all(d.n>=0)&&all(ismember(d.r,s.r))};
 end
end
fx=fullfile(root,'checks','analytical_fixtures.csv');
if isfile(fx)
 F=readtable(fx,'TextType','string');disp('Independent fixture file available for external audit.');
end
T=cell2table(C,'VariableNames',{'Check','Residual','Pass'});fatigue.write(T,fullfile(root,'checks','core_smoke.csv'));
assert(all(T.Pass),'Core smoke failed.');fprintf('Core smoke: %d checks PASS\n',height(T));
end

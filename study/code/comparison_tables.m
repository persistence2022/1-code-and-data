function comparison_tables(root)
[root,c]=analysis_setup(root);load(fullfile(root,'results','core','prepared.mat'),'S','R');
E=readtable(fullfile(root,'results','core','evaluations.csv'),'TextType','string');
dest=fullfile(root,'figure_data','data');if ~isfolder(dest),mkdir(dest);end
A={};B={};
for k=1:2
 s=S(k);ref=fatigue.kernel(s.r,s.train,c)*s.n;
 for ord=1:5
  p=R([R.channel]==s.channel&[R.method]=="Positive"&[R.factor]==ord);
  train=max(abs((fatigue.kernel(p.r,s.train,c)*p.n)./ref-1));
  z=E(E.Channel==s.channel&E.Method=="Positive"&E.Factor==ord,:);
  A(end+1,:)={s.channel,ord,numel(p.r),train,max(z.RelError),median(z.RelError),percentile90(z.RelError)};
 end
 for fac=c.DomainFactors(:).'
  d=E(E.Channel==s.channel&E.Method=="Domain"&E.Policy=="direct"&E.Factor==fac&E.Accepted==1,:);
  u=E(E.Channel==s.channel&E.Method=="Uniform"&E.Factor==fac&E.Policy=="direct",:);
  u=u(ismember(u.QueryID,d.QueryID),:);
  assert(height(d)==height(u)&&height(d)>0&&numel(unique(u.QueryID))==height(d));
  B(end+1,:)={s.channel,fac,height(d),d.CoreNodes(1),u.CoreNodes(1),max(d.RelError),max(u.RelError),median(u.RelError)};
 end
end
A=cell2table(A,'VariableNames',{'Channel','Order','Nodes','TrainingMaxRelError','NewMaxRelError','NewMedianRelError','NewP90RelError'});
B=cell2table(B,'VariableNames',{'Channel','Factor','CommonQueries','DomainNodes','UniformOccupiedNodes','DomainMaxError','UniformMaxError','UniformMedianError'});
fatigue.write(A,fullfile(root,'figure_data','data','F09_positive_ordering.csv'));fatigue.write(B,fullfile(root,'figure_data','data','F09_common_query_comparison.csv'));
end
function p=percentile90(x)
x=sort(x(:));v=0.9*(numel(x)-1);i=floor(v);
p=x(i+1)+(v-i)*(x(min(i+2,numel(x)))-x(i+1));
end

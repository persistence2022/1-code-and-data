function compare_prepared(source,work)
a=load(fullfile(source,'results','core','prepared.mat'),'S','R','c');b=load(fullfile(work,'results','core','prepared.mat'),'S','R','c');rows={};walk(a,b,'prepared');
T=cell2table(rows,'VariableNames',{'Field','Elements','MaximumAbsoluteDifference','MaximumScaledDifference','Pass'});writetable(T,fullfile(work,'checks','prepared_value_equivalence.csv'));assert(all(T.Pass),'Analysis:PreparedChanged','Prepared scientific values differ from reference results');
fprintf('PREPARED_VALUE_EQUIVALENCE_PASS %d fields\n',height(T));
 function walk(x,y,where)
  assert(strcmp(class(x),class(y))&&isequal(size(x),size(y)),'Analysis:PreparedShape','Type/size changed: %s',where);
  if isstruct(x)
   assert(isequal(fieldnames(x),fieldnames(y)),'Analysis:PreparedFields','Fields changed: %s',where);names=fieldnames(x);
   for j=1:numel(x),for k=1:numel(names),walk(x(j).(names{k}),y(j).(names{k}),sprintf('%s(%d).%s',where,j,names{k}));end,end
  elseif isnumeric(x)
   special=isequal(isnan(x),isnan(y))&&isequal(isinf(x),isinf(y))&&isequal(sign(x(isinf(x))),sign(y(isinf(y))));v=isfinite(x)&isfinite(y);d=abs(x(v)-y(v));scale=max(abs(x(v)),abs(y(v)));den=max(scale,realmin);ok=special&&all(d<=1e-12*scale+1e-14,'all');rows(end+1,:)={where,numel(x),max(d,[],'all','includemissing'),max(d./den,[],'all','includemissing'),ok};
  else
   rows(end+1,:)={where,numel(x),0,0,isequaln(x,y)};
  end
 end
end

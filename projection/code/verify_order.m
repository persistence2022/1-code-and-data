function verify_order(mode)
% Independent generation of paired load sequences, including stored reversal times.
if nargin==0,mode='all';end
here=fileparts(fileparts(mfilename('fullpath')));
out=fullfile(here,'evidence');
cf=readtable(fullfile(out,'order_counterexample.csv'),'VariableNamingRule','preserve','TextType','string');
v=[1 0;0 1;1 1;1 -2;-1 2;-1 -3;2 1;2 -5;3 -1;1 8;-3 1;4 -7];
ids=[2 3 4 8 16 32 64 100];outvalues=[];
if strcmp(mode,'pilot'),ids=ids(1:2);end
for k=ids
 for q=["level","rising"]
  y=[(1:k+1)*4*k,0];
  m=(k+1)^2;
  H=2*k*ones(1,k);
  if q=="rising",H=k+(1:k);end
  A=zeros(m,2);B=A;
  for j=1:k
   ii=1+(j-1)*(k+2)+(1:k+2);
   A(ii,:)=[y',y'];B(ii,:)=[y',y'];
   idx=ii(j);B(idx,1)=B(idx,1)+H(j);
   if j==1,A(ii(1:k),1)=A(ii(1:k),1)+H';end
  end
  assert(isequal(sortrows(A),sortrows(B))&&isequal(A'*A,B'*B))
  for i=1:size(v,1)
   u=A*v(i,:)';z=B*v(i,:)';
   ca=rainflow(u);cb=rainflow(z);
   assert(isequal(ca,cb)&&sum(ca(:,1))==k)
   ai=[1;find(diff(sign(diff(u)))~=0)+1;m];bi=[1;find(diff(sign(diff(z)))~=0)+1;m];
   assert(isequal(ai,bi)&&isequal(u(ai),z(bi)))
  end
  ra=rainflow((A(:,1)-A(:,2))/(2*k));rb=rainflow((B(:,1)-B(:,2))/(2*k));
  assert(sum(ra(:,1))==1&&sum(rb(:,1))==k)
  rows=cf(cf.blocks==k&cf.profile==q,:);assert(height(rows)==5)
  for i=1:5
   a=rows.scale(i);X=expect(ra,a);Y=expect(rb,a);
   gap=max(abs([X/rows.A_normalized(i)-1,Y/rows.B_normalized(i)-1,Y/X/rows.ratio(i)-1]));
   if q=="level",assert(abs(Y/X-k)<1e-10);end
   outvalues(end+1,:)=[k q=="rising" a X Y gap];
  end
 end
end
assert(max(outvalues(:,6))<1e-12);
TT=array2table(outvalues,'VariableNames',{'blocks','rising','scale','A_normalized','B_normalized','relative_gap'});
if strcmp(mode,'pilot'),writetable(TT,fullfile(here,'work','order_pilot.csv'));else,writetable(TT,fullfile(out,'verify_order.csv'));end
fprintf('PASS: %d comparisons, %d pair by direction checks. Relative discrepancy %.4g.\n',height(TT),2*numel(ids)*size(v,1),max(outvalues(:,6)))
end
function d=expect(c,a)
s=c(:,2)*a;
value=s.^3;value(s<1)=s(s<1).^5;
d=c(:,1)'*value;
end

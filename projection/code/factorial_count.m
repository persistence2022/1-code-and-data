function factorial_count(mode)
% Same two unmodified endpoint archives, two combinations of the two member groups.
if nargin==0,mode='all';end
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'evidence');work=fullfile(root,'work');
rd=@(p)readtable(fullfile(out,p+".csv"),'VariableNamingRule','preserve','TextType','string');
M=rd("record_check");K=sortrows(rd("six_positions"),{'stage','PairID'});H=rd("hybrid_positions");G=rd("sample_groups");
assert(isequal(H.PairID,repmat((1:48)',2,1))&&isequal(H.Hybrid,repelem((1:2)',48))&&isequal(K.PairID,H.PairID))
a=K{K.stage==1,3:8};b=K{K.stage==2,3:8};c=H{:,3:8};
lo=min(a,b);hi=max(a,b);
ids=1:342;if strcmp(mode,'pilot'),ids=[1 62 124 214 302 342];end
f=fopen(fullfile(work,'actions.f64'),'r','ieee-le');assert(f>0)
guard=onCleanup(@()fclose(f));off=[0;cumsum(M.rows(1:end-1))]*48;
result=zeros(96*numel(ids),10);ctr=0;tk=tic;
for h=ids
 assert(fseek(f,off(h),'bof')==0)
 x=fread(f,[6,M.rows(h)],'double=>double')';y=(x*c')/1e6;
 keep=rule(diff(x),lo,hi);s=x*[a;b]';g=G(G.id==h,:);
 for j=1:12
  pair=4*(j-1)+(1:4);ii=any(keep(:,pair),2);old=turns(s(:,[pair pair+48]));
  assert(sum(ii)==g.Kept(j)&&sum(old)==g.EndKept(j))
  for p=[pair pair+48]
   full=rainflow(y(:,p));thin=rainflow(y(ii,p));ends=rainflow(y(old,p));
   ctr=ctr+1;
   result(ctr,:)=[h H.PairID(p) H.Hybrid(p) damage(full) damage(thin) damage(ends) isequal(full(:,1:3),thin(:,1:3)) isequal(full(:,1:3),ends(:,1:3)) sum(ii) sum(old)];
  end
 end
 if mod(h,60)==0,fprintf('Hybrids, record %d of 342. %.1f s.\n',h,toc(tk));end
end
assert(ctr==size(result,1)&&min(result(:,4:6),[],'all')>0)
T=array2table(result,'VariableNames',{'id','PairID','Hybrid','Full','Thin','Endpoints','MatchThin','MatchEndpoints','RowsThin','RowsEndpoints'});
T=sortrows(T,{'id','PairID','Hybrid'});
if strcmp(mode,'pilot'),out=work;end
writetable(T,fullfile(out,'hybrid_counts.csv'))
fprintf('Checked %d combinations, %d exact full counts with fixed selection.\n',ctr,sum(T.MatchThin));
end
function k=rule(v,lo,hi)
lower=max(v,0)*lo'+min(v,0)*hi';upper=max(v,0)*hi'+min(v,0)*lo';
tol=64*eps*abs(v)*max(abs(lo),abs(hi))';
pos=lower>tol;neg=upper< -tol;
omit=(pos(1:end-1,:)&pos(2:end,:))|(neg(1:end-1,:)&neg(2:end,:));
k=[true(1,size(lo,1));~omit;true(1,size(lo,1))];
end
function k=turns(x)
k=false(size(x,1),1);k([1 end])=true;
for i=1:size(x,2)
 idx=find([true;diff(x(:,i))~=0]);
 u=sign(diff(x(idx,i)));
 k(idx(find(diff(u)~=0)+1))=true;
end
end
function z=damage(c)
s=c(:,2)/(45*.2^(1/3));k=3+2*(s<1);
z=sum(c(:,1).*s.^k)/1e7;
end

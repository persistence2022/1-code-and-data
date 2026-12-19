function verify_monotone(mode)
% Independent interval test using signed increments multiplied by box endpoints.
% Input paths and comparison arrays originate in the same study folder.
if nargin==0,mode='all';end
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'evidence');work=fullfile(root,'work');
rd=@(p) readtable(fullfile(out,p+".csv"),'VariableNamingRule','preserve','TextType','string');
K=rd("six_positions");P=rd("mid_positions");r=rd("record_check");D=rd("sample_points");G=rd("sample_groups");
assert(height(K)==96&&height(P)==48&&height(D)==16416&&height(G)==4104)
k0=K{K.stage==1,3:end};k1=K{K.stage==2,3:end};m=P{:,2:7};
assert(isequal(K.PairID(K.stage==1),P.PairID)&&isequal(P.PairID,(1:48)'))
lo=min(k0,k1);hi=max(k0,k1);
wide_lo=lo-0.1*(hi-lo);wide_hi=hi+0.1*(hi-lo);
a=all(m>=lo&m<=hi,2);b=all(m>=wide_lo&m<=wide_hi,2);
% A single positive multiple inside the original box certifies the same direction.
scales=zeros(48,1);
for i=1:48
 L=0;H=Inf;
 for j=1:6
  c=m(i,j);
  if c>0,L=max(L,lo(i,j)/c);H=min(H,hi(i,j)/c);
  elseif c<0,L=max(L,hi(i,j)/c);H=min(H,lo(i,j)/c);
  else,assert(lo(i,j)<=0&&hi(i,j)>=0);end
 end
 assert(H>L);scales(i)=(H+L)/2;
end
assert(all(scales>0)&&all(m.*scales>=lo & m.*scales<=hi,'all'))
f=fopen(fullfile(work,'actions.f64'),'r','ieee-le');assert(f>0)
guard=onCleanup(@()fclose(f));off=[0;cumsum(r.rows(1:end-1))]*48;
ids=1:342;
if strcmp(mode,'pilot'),ids=[1,95,165,215,302,342];end
result=zeros(numel(ids),10);tk=tic;
for j=1:numel(ids)
 h=ids(j);
 assert(fseek(f,off(h),'bof')==0)
 x=fread(f,[6,r.rows(h)],'double=>double')';
 v=diff(x);z=x*m'/1e6;
 keep=rule(v,lo,hi);wide=rule(v,wide_lo,wide_hi);
 d=D(D.id==h,:);g=G(G.id==h,:);
 assert(isequal(d.PairID,(1:48)')&&height(g)==12)
 assert(isequal(sum(keep,1)',d.K)&&isequal(sum(wide,1)',d.Kw))
 rx=turns(x);ext=[x*k0',x*k1'];rowsloss=0;
 R=zeros(48,5);stats=0;gs=0;nc=0;
 for k=1:12
  pos=4*(k-1)+(1:4);i0=any(keep(:,pos),2);i1=any(wide(:,pos),2);
  old=turns(ext(:,[pos,pos+48]));
  assert(sum(i0)==g.Kept(k)&&sum(i1)==g.WideKept(k)&&sum(old)==g.EndKept(k)&&sum(rx)==g.RawKept(k))
  for p=pos
   y=z(:,p);full=rainflow(y);
   R(p,1)=damage(full);
   R(p,2)=damage(rainflow(y(rx)));
   R(p,3)=damage(rainflow(y(old)));
   C=rainflow(y(i0));
   assert(isequal(C(:,1:3),full(:,1:3)))
   gs=max(gs,abs(damage(C)/R(p,1)-1));nc=nc+1;
   if a(p)
    stats=stats+1;R(p,4)=damage(C);
   else,R(p,4)=R(p,1);end
   if b(p)
    C=rainflow(y(i1));
    assert(isequal(C(:,1:3),full(:,1:3)))
    R(p,5)=damage(C);
   else,R(p,5)=R(p,1);end
  end
 end
 gap=max(abs(R./d{:,{'Truth','RawTurns','EndTurns','Guard','WideGuard'}}-1),[],1);
 result(j,:)=[h stats gap sum(any(keep,2)) nc gs];
 if mod(j,70)==0,fprintf('Record %d. Elapsed %.1f s.\n',h,toc(tk));end
end
assert(max(result(:,3:7),[],'all')<1e-9&&max(result(:,10))<1e-10&&min(result(:,9))==48)
T=array2table(result,'VariableNames',{'id','eligible','direct_rel','raw_rel','end_rel','guard_rel','wide_rel','union48','cone_eligible','cone_error'});
if strcmp(mode,'pilot'),writetable(T,fullfile(work,'monotone_pilot.csv'));else,writetable(T,fullfile(out,'verify_monotone.csv'));end
fprintf('Recounted %d records. Exact range-mean counts at %d covered conditions. Maximum comparison gap = %.5g.\n',height(T),sum(T.eligible),max(result(:,3:7),[],'all'));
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

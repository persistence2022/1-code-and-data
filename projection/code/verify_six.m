function verify_six(mode)
% Independently recount every projected stress and each time-order control.
if nargin==0,mode="all";end
root=fileparts(fileparts(mfilename('fullpath')));
out=fullfile(root,'evidence');work=fullfile(root,'work');
rd=@(n) readtable(fullfile(out,n+".csv"),'VariableNamingRule','preserve','TextType','string');
p=rd("six_positions");m=rd("record_check");D=rd("six_damages");R=rd("six_effect");
assert(height(p)==96&&height(m)==342&&height(D)==48*342&&height(R)==48*3)
assert(license('test','Signal_Toolbox'))
ids=1:48;if string(mode)=="pilot",ids=[1 14 43];end
f=fopen(fullfile(work,'actions.f64'),'r','ieee-le');assert(f>0)
guard=onCleanup(@()fclose(f));off=[0;cumsum(m.rows(1:end-1))]*48;
E=zeros(numel(ids),10);sk=45*(2e6/1e7)^(1/3);tk=tic;
raw=zeros(342,3);
for k=1:numel(ids)
 i=ids(k);d=D(D.PairID==i,:);r=R(R.PairID==i,:);
 assert(isequal(d.id,(1:342)')&&isequal(r.Subset,["all";"top_quarter";"normal_operation"]))
 K=p{p.PairID==i,3:end}';assert(isequal(p.stage(p.PairID==i),[1;2]))
 X=zeros(342,13);
 for h=1:342
  assert(fseek(f,off(h),'bof')==0)
  u=fread(f,[6,m.rows(h)],'double=>double')';
  if k==1
   for j=[1 5 6]
    C=rainflow(u(:,j)); Cr=rainflow(flipud(u(:,j)));
    assert(isequal(sortrows(repelem(C(:,2:3),round(2*C(:,1)),1)),sortrows(repelem(Cr(:,2:3),round(2*Cr(:,1)),1))))
    raw(h,1+(j==5)+2*(j==6))=1;
   end
  end
  A=u*K/1e6;L=rainflow(A(:,1));T=rainflow(A(:,2));
  ur=u;ur(:,6)=flipud(u(:,6));V=rainflow(ur*K(:,2)/1e6);
  ur=u;ur(:,[1 5])=flipud(u(:,[1 5]));W=rainflow(ur*K(:,2)/1e6);
  ur=u;ur(:,[1 5])=-u(:,[1 5]);Z=rainflow(ur*K(:,2)/1e6);
  X(h,:)=[value(L,[1,r.RatioDriver(1),r.OptimalRatio'],sk),value(T,[1 1.3],sk),value(V,[1 1.3],sk),value(W,[1 1.3],sk),value(Z,[1 1.3],sk)];
 end
 ref=d{:,{'base','predicted','fit','target','target130','revz','revxy','flipxy'}};
 em=abs(X(:,[1,2,3,6,7,8,10,12])./ref-1);
 Q=X(:,[6 6 6 7 7 7]);U=X(:,[8 10 12 9 11 13]);
 b=abs(Q-U)./(Q+U);
 eg=max(abs(b-d{:,{'Lz','Lxy','Lflip','Lz130','Lxy130','Lflip130'}}),[],'all');
 [~,high]=maxk(X(:,6),86);
 ix={1:342,sort(high),find(string(m.dlc)=="1.2")};
 wb=0;imbalance=0;err=0;
 assert(isequal(find(string(d.top_quarter)=="True"|string(d.top_quarter)=="1"|string(d.top_quarter)=="true"),sort(high)))
 for j=1:3
  sub=ix{j};assert(numel(sub)==r.N(j))
  rr=X(:,2+j)./X(:,6)-1;u=rr(sub);
  assert(ismember(r.LowerWitness(j),sub)&&ismember(r.UpperWitness(j),sub))
  worst=max(abs(u));
  wb=max(wb,max(abs([rr(r.LowerWitness(j))+worst,rr(r.UpperWitness(j))-worst])));
  imbalance=max(imbalance,abs(max(u)+min(u)));
  err=max(err,abs(worst-r.BestWorstError(j)));
 end
 E(k,:)=[i,max(em(:,[1 4 5]),[],'all'),max(em(:,[2 3]),[],'all'),max(em(:,6:8),[],'all'),eg,wb,imbalance,err,342,sum(sum(raw))];
 if mod(k,12)==0,fprintf('Position %d / %d. %.1f s.\n',k,numel(ids),toc(tk));end
end
T=array2table(E,'VariableNames',{'PairID','ActualRelative','PredictedRelative','CounterfactualRelative','BoundGap','WitnessGap','BalanceGap','ErrorGap','Nrecords','EqualMarginals'});
if string(mode)=="pilot",writetable(T,fullfile(work,'verify_six_pilot.csv'));
else,writetable(T,fullfile(out,'verify_six.csv'));end
fprintf('Max relative damage difference %.5g, bound gaps %.5g. Matched marginal pairs %d\n',max(E(:,2:4),[],'all'),max(E(:,5:8),[],'all'),sum(raw,'all'))
assert(max(E(:,2:8),[],'all')<1e-9)
end
function val=value(c,a,sk)
r=c(:,2)*a/sk;
N=1e7*r.^-3;
sel=r<1;
N(sel)=1e7*r(sel).^-5;
val=sum(c(:,1)./N,1);
end

function verify_ranking(mode)
if nargin==0,mode="all";end
root=fileparts(fileparts(mfilename('fullpath')));
out=fullfile(root,'evidence');work=fullfile(root,'work');
rd=@(n)readtable(fullfile(out,n+".csv"),'VariableNamingRule','preserve','TextType','string');
p=rd("six_positions");m=rd("record_check");D=rd("rank_points");Q=rd("ranks");R=rd("six_effect");
assert(height(p)==96&&height(m)==342&&height(D)==48*342&&height(R)==48*3)
assert(license('test','Signal_Toolbox'))
ids=1:342;if string(mode)=="pilot",ids=[1 22 56 160 215 315];end
f=fopen(fullfile(work,'actions.f64'),'r','ieee-le');assert(f>0)
guard=onCleanup(@()fclose(f));off=[0;cumsum(m.rows(1:end-1))]*48;
E=zeros(numel(ids),5);sk=45*(2e6/1e7)^(1/3);tk=tic;
P=sortrows(p,{'PairID','stage'});
k0=P{1:2:end,3:end}';k1=P{2:2:end,3:end}';
r=sortrows(R(R.Subset=="all",:),'PairID');assert(isequal(r.PairID,(1:48)'))
for k=1:numel(ids)
 h=ids(k);
 d=D(D.id==h,:);assert(isequal(d.PairID,(1:48)'))
 assert(fseek(f,off(h),'bof')==0)
 u=fread(f,[6,m.rows(h)],'double=>double')';
 v=std(u);
 scores=zeros(48,4);rat=zeros(48,2);
 for i=1:48
  y=u*k0(:,i)/1e6;z=u*k1(:,i)/1e6;
  rat(i,:)=[norm(v*kdiag(k1(:,i)))/norm(v*kdiag(k0(:,i))),std(z)/std(y)];
  rf=rainflow(y);scores(i,1:3)=value(rf,[r.RatioDriver(i),rat(i,:)],sk);
  scores(i,4)=value(rainflow(z),1,sk);
 end
 dg=max(abs(rat./[d.DiagRatio,d.CovRatio]-1),[],'all');
 eg=max(abs(scores./[d.Driver,d.Diagonal,d.Covariance,d.Truth]-1),[],'all');
 [peak,ind]=max(reshape(scores,[4 12 4]),[],1);
 peak=squeeze(peak);ind=squeeze(ind)+(0:11)'*4;
 s=Q(Q.id==h,:);assert(isequal(s.Method,repmat(["Driver";"Diagonal";"Covariance";"Projected"],12,1)))
 j=reshape(ind',[],1);assert(isequal(j,s.Selected)&&isequal(repelem(ind(:,4),4,1),s.Critical))
 loss=1-scores(j,4)./repelem(peak(:,4),4,1);
 val=reshape(peak',[],1)./repelem(peak(:,4),4,1)-1;
 E(k,:)=[h,dg,eg,max(abs(loss-s.Shortfall)),max(abs(val-s.PeakError))];
 if mod(k,100)==0,fprintf('Record %d. %.1f s.\n',h,toc(tk));end
end
T=array2table(E,'VariableNames',{'id','RatioRelative','DamageRelative','LossGap','PeakGap'});
if string(mode)=="pilot",writetable(T,fullfile(work,'ranking_pilot.csv'));
else,writetable(T,fullfile(out,'verify_ranking.csv'));end
fprintf('Checked %d rankings. Max difference %.5g.\n',48*numel(ids),max(E(:,2:end),[],'all'))
assert(max(E(:,2:end),[],'all')<1e-9)
end
function d=kdiag(x)
d=diag(x);
end
function v=value(c,a,sk)
x=c(:,2)*a/sk;
v=sum(c(:,1).*min(x.^5,x.^3)/1e7,1);
end

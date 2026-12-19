function residuals(mode)
% Diagnostic at the actual winner among the four preselected candidates.
% Open-record decomposition keeps every half cycle, as in the paper.
% A rotated, closed block is a sensitivity test only.
if nargin==0,mode="all";end
root=fileparts(fileparts(mfilename('fullpath')));
out=fullfile(root,'evidence');work=fullfile(root,'work');
rd=@(n)readtable(fullfile(out,n+".csv"),'VariableNamingRule','preserve','TextType','string');
p=rd("six_positions");m=rd("record_check");Q=rd("branch_diagnostics");
assert(height(Q)==4104&&height(p)==96&&height(m)==342)
f=fopen(fullfile(work,'actions.f64'),'r','ieee-le');assert(f>0)
guard=onCleanup(@()fclose(f));off=[0;cumsum(m.rows(1:end-1))]*48;
P=sortrows(p,{'PairID','stage'});
k0=P{1:2:end,3:end}';k1=P{2:2:end,3:end}';
if string(mode)=="pilot",Q=Q(ismember(Q.id,[1 78 169 199 215 342]),:);end
E=zeros(height(Q),16);tk=tic;oldid=0;maxdiff=0;
for n=1:height(Q)
 h=Q.id(n);
 if h~=oldid
  assert(fseek(f,off(h),'bof')==0)
  u=fread(f,[6,m.rows(h)],'double=>double')';oldid=h;
 end
 j=Q.Critical(n);
 y=u*k0(:,j)/1e6;z=u*k1(:,j)/1e6;
 a=std(z)/std(y);
 [full0,half0,circ0,cubic0,fifth0,hi0]=terms(y*a);
 [full1,half1,circ1,cubic1,fifth1,hi1]=terms(z);
 target=full1+half1;score=full0+half0;
 gaps=[target/Q.Peak(n)-1,score/target-1-Q.ActualPointError(n),...
      cubic0/cubic1-1-Q.PureCubicError(n),fifth0/fifth1-1-Q.PureFifthError(n)];
 maxdiff=max(maxdiff,max(abs(gaps)));
 assert(abs((half0-half1)/target+(full0-full1)/target-(score/target-1))<1e-10)
 E(n,:)=[h,j,target,score,full1,half1,full0,half0,(full0-full1)/target,(half0-half1)/target,half1/target,circ1,circ0,circ0/circ1-1,hi1,hi0];
end
tab=array2table(E,'VariableNames',{'id','Critical','Actual','Estimate','Full1','Half1','Full0','Half0','FullPart','HalfPart','HalfShare','ClosedActual','ClosedEstimate','ClosedError','HighHalfCount','EstimatedHighHalfCount'});
if string(mode)=="pilot",writetable(tab,fullfile(work,'residuals_pilot.csv'));else,writetable(tab,fullfile(out,'residuals.csv'));end
fprintf('Checked %d selected points in %.1f s. Maximum gap %.5g\n',height(tab),toc(tk),maxdiff);
assert(maxdiff<1e-8)
end
function [F,H,T,P,Q,N]=terms(y)
sk=45*(2e6/1e7)^(1/3);
c=rainflow(y);
r=c(:,2)/sk;
w=c(:,1);
v=w.*min(r.^5,r.^3)/1e7;
F=sum(v(w==1));H=sum(v(w==0.5));P=sum(w.*r.^3);Q=sum(w.*r.^5);N=sum(w(r>=1&w==.5));
[~,i]=max(y);
z=[y(i:end);y(1:i)];
d=rainflow(z);
s=d(:,2)/sk;
T=sum(d(:,1).*min(s.^5,s.^3)/1e7);
end

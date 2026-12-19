function o=domain(r,n,b,c)
r=r(:);n=n(:);assert(all(diff(r)>0)&&all(r>0)&&all(n>0));
assert(0<b(1)&&b(1)<b(2));
L=r<=c.KneeStress/b(2);H=r>=c.KneeStress/b(1);I=~L&~H;
[il,wl]=tail(r,n,find(L),c.LowSlope);[ih,wh]=tail(r,n,find(H),c.HighSlope);
idx=[il;find(I);ih];w=[wl;n(I);wh];[idx,j]=sort(idx);w=w(j);
o=struct('r',r(idx),'n',w,'b',b,'internal',nnz(I),...
 'lowMoment',sum(n(L).*r(L).^c.LowSlope),'highMoment',sum(n(H).*r(H).^c.HighSlope),...
 'countError',abs(sum(w)/sum(n)-1));
assert(all(w>=0)&&o.countError<=c.CountTolerance);
end
function [ix,w]=tail(r,n,ix,p)
if isempty(ix),w=[];return;end
if numel(ix)==1,w=n(ix);return;end
C=sum(n(ix));z=(r(ix)/r(ix(end))).^p;f=(sum(n(ix).*z)/C-z(1))/(z(end)-z(1));
assert(f>=-1e-14&&f<=1+1e-14);f=min(1,max(0,f));ix=[ix(1);ix(end)];w=C*[1-f;f];
keep=w>0;ix=ix(keep);w=w(keep);
end

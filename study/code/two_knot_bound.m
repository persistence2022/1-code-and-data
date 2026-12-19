function [gain,T]=two_knot_bound(r,n,nhat,t,c)
r=r(:);n=n(:);nhat=nhat(:);t=t(:);
assert(numel(r)==numel(n)&&numel(n)==numel(nhat)&&all(isfinite([r;n;nhat;t])));
assert(all(r>0)&&all(diff(r)>0)&&all(n>0)&&all(nhat>=0));
assert(numel(t)>1&&all(t>0)&&all(diff(t)>0));
sk=c.KneeStress;v=c.LowSlope-c.HighSlope;
assert(sk>0&&c.KneeCycles>0&&min(c.LowSlope,c.HighSlope)>0&&v~=0);
x=sk./r;assert(~any(x==t','all'),'TwoKnot:Anchor','Place anchors away from crossings.');
G=fatigue.kernel(r,t,c);L=G.*(t*r'<sk);D=G*n;
s=L*n./D;E=G*(nhat-n)./D;B=L*(nhat-n)./D;
T=zeros(0,7);gain=1;
for j=1:numel(t)-1
 y=sort(x(x>t(j)&x<t(j+1)));
 assert(numel(y)<=2,'TwoKnot:Count','More than two crossings between anchors.');
 for h=1:numel(y)
  if numel(y)==1,k=[j;j+1];else,k=j+h-1;end
  ratio=(y(h)./t(k)).^v;
  denom=1+(ratio-1).*s(k);
  mult=(1+abs(ratio-1))./denom;
  pred=(E(k)+(ratio-1).*B(k))./denom;
  Gy=fatigue.kernel(r,y(h),c);observed=Gy*(nhat-n)/(Gy*n);
  assert(all(abs(observed-pred)<5e-13*max(1,abs(observed))));
  [m,i]=min(mult);gain=max(gain,m);
  T(end+1,:)=[y(h),t(k(i)),ratio(i),s(k(i)),m,observed,pred(i)];
 end
end
assert(all(abs(T(:,6))<=gain*max(abs([E;B]))+5e-13*max(1,max(abs([E;B])))));
end

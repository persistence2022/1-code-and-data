function test_envelopes()
k=struct('LowSlope',5,'HighSlope',3,'KneeStress',1,'KneeCycles',1);
envelope=@fatigue.damage_envelope;
r=[.95,1.05];n=[1,1];b=[1/1.05,1/.95];
s=envelope(r,n,1,2,b,k);
assert(numel(s.coefficient)==3&&s.maxAt==1&&s.maximum>0&&s.fullOnlyMax<0&&s.maximum>s.atEnd);
assert(abs(s.maximum-(2/(.95^5+1.05^3)-1))<1e-14);
t=envelope(1,2,r,n,b,k);assert(t.minAt==1&&abs((1+t.minimum)*(1+s.maximum)-1)<1e-14);
a=envelope([1,.5,1,10],[1,2,3,0],[1,.5],[8,4],[.1,4],k);
assert(max(abs(a.error-1))<1e-14);
k.LowSlope=3;
u=envelope(r,n,1,2,[.01,100],k);assert(max(u.error)-min(u.error)<1e-14);
k.LowSlope=2.5;k.HighSlope=4.5;
v=envelope(r,n,1,2,b,k);assert(v.minAt==1&&v.minimum<0);
k.LowSlope=5;k.HighSlope=3;
for j=1:6
 fail=false;
 try
  switch j
   case 1,envelope(r,[1,-1],1,2,b,k);
   case 2,envelope(r,[0,0],1,2,b,k);
   case 3,envelope(r,n,0,2,b,k);
   case 4,envelope(r,n,1,2,[1,1],k);
   case 5,envelope(r,n,Inf,1,b,k);
   case 6,envelope(r,n,1,2,[-1,2],k);
  end
 catch
  fail=true;
 end
 assert(fail);
end
end

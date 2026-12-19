function test_two_knot_bound()
rng(31415,'twister');c.KneeStress=1;c.KneeCycles=10;
N=0;
for pair=[5 3;3 5;4.2 2.6;2.6 4.2]'
 c.LowSlope=pair(1);c.HighSlope=pair(2);
 for k=0:2
  r=[.1;1./flipud(linspace(1.2,1.8,k)');2];t=[1;2];
  for j=1:20
   n=1+rand(size(r));nh=n.*(0.01+rand(size(n))*1.98);
   [bound,Y]=two_knot_bound(r,n,nh,t,c);assert(size(Y,1)==k);
   G=fatigue.kernel(r,t,c);L=G.*(t*r'<1);D=G*n;
   epsa=max(abs([G*(nh-n)./D;L*(nh-n)./D]));
   env=fatigue.damage_envelope(r,n,r,nh,t,c);
   assert(env.maxAbsolute<=bound*epsa+1e-12);N=N+1;
  end
 end
end
c.LowSlope=5;c.HighSlope=3;
r=[.55;.65;.85];n=ones(3,1);t=[1;2];v=cross(r.^3,r.^5);nh=n+.5*v/max(abs(v));
G=fatigue.kernel(r,t,c);L=G.*(t*r'<1);env=fatigue.damage_envelope(r,n,r,nh,t,c);
assert(max(abs([G;L]*(nh-n)))<1e-13&&env.maxAbsolute>1e-5);
caught=false;
try,two_knot_bound(r,n,nh,t,c);catch e,caught=strcmp(e.identifier,'TwoKnot:Count');end
assert(caught);fprintf('Verified %d two-knot checks and one excluded three-crossing example.\n',N);
end

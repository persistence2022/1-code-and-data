function calibration_design(root)
[root,c]=analysis_setup(root);out=fullfile(root,'results','envelopes');
if ~isfolder(out),mkdir(out);end
load(fullfile(root,'results','core','prepared.mat'),'S');
rs={};ps={};ev={};tracks={};cases={};
for ch=["My","Mz"]
 s=S([S.channel]==ch);r=s.r;n=s.n;orig=unique(s.train(:));edges=[min(orig),max(orig)];
 k=c.KneeStress;cross=k./r;inside=cross>edges(1)&cross<edges(2);
 knots=sort(cross(inside));assert(all(knots~=orig','all'));
 for j=1:numel(knots),ev(end+1,:)={ch,j,knots(j)};end
 N=numel(r);u=((1:N)'-.5)/N;h=cos(2*pi*u)+.5*sin(6*pi*u);
 z=r/max(r);m3=n.*z.^3;m5=n.*z.^5;
 if ch=="My",methods="Original";limit=0;else,methods=["Crossings","Linear","Log"];limit=9;end
 for rule=methods
  for extra=0:limit
   switch rule
    case "Original",t=orig;
    case "Linear",t=linspace(edges(1),edges(2),extra+2)';
    case "Log",t=exp(linspace(log(edges(1)),log(edges(2)),extra+2))';t([1,end])=edges;
    case "Crossings"
     jj=(2:2:2*extra)';cut=(knots(jj)+knots(jj+1))/2;t=[edges(1);cut(:);edges(2)];
   end
   assert(all(cross~=t','all')&&all(diff(t)>0));
   B=histcounts(knots,t);
   for j=1:numel(t)
    m=-1;if j<numel(t),m=B(j);end
    ps(end+1,:)={ch,rule,extra,j,t(j),m};
   end
   g=fatigue.kernel(r,t,c);d=g*n;L=g.*(t*r'<k);
   C=[n'/sum(n);g.*n'./d;m3'/sum(m3);m5'/sum(m5);L.*n'./d];
   [~,S0,V]=svd(C);sv=diag(S0);rk=sum(sv>sv(1)*1e-12);
   Z=V(:,rk+1:end);p=Z*(Z'*h);nh=n.*(1+.8*p/norm(p,Inf));
   lo=cross>edges(2);hi=cross<edges(1);
   tails=max(nnz(lo)-2,0)+max(nnz(hi)-2,0);
   diffRank=max(0,sum(max(B-2,0))-(tails==0));
   calcRank=N-max(sum(max(B-2,0))+tails-1,0);
   assert(rk==calcRank&&all(nh>=n*(.2-1e-12)));
   agreement=max([abs(sum(nh)/sum(n)-1);abs(g*nh./d-1);abs(L*(nh-n)./d);abs((z.^3)'*nh/sum(m3)-1);abs((z.^5)'*nh/sum(m5)-1)]);
   assert(agreement<1e-11);
   answ=fatigue.damage_envelope(r,n,r,nh,edges,c);
   if diffRank==0,assert(answ.maxAbsolute<1e-12);end
   rs(end+1,:)={ch,rule,extra,rk,diffRank,max(B),min(nh./n),agreement,answ.maxAbsolute};
   for j=1:N,cases(end+1,:)={ch,rule,extra,r(j),n(j),nh(j)};end
   if ch=="Mz" && extra==9
    x=unique([knots;t;linspace(edges(1),edges(2),501)']);
    G=fatigue.kernel(r,x,c);err=(G*nh)./(G*n)-1;
    for j=1:numel(x),tracks(end+1,:)={ch,rule,extra,x(j),err(j),double(any(x(j)==t)),double(any(x(j)==knots))};end
   end
  end
 end
end
fatigue.write(cell2table(rs,'VariableNames',{'Channel','Design','Added','ConstraintRank','Unresolved','MaxPerBand','MinRatio','ConstraintResidual','MaxError'}),fullfile(out,'calibration.csv'));
fatigue.write(cell2table(ps,'VariableNames',{'Channel','Design','Added','Point','Coefficient','CrossingsToNext'}),fullfile(out,'placements.csv'));
fatigue.write(cell2table(ev,'VariableNames',{'Channel','Index','Coefficient'}),fullfile(out,'crossings.csv'));
fatigue.write(cell2table(cases,'VariableNames',{'Channel','Design','Added','Range','Original','Adjusted'}),fullfile(out,'calibration_weights.csv'));
fatigue.write(cell2table(tracks,'VariableNames',{'Channel','Design','Added','Coefficient','SignedError','Calibration','Knee'}),fullfile(out,'calibration_curves.csv'));
end

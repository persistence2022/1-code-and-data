function prepare_spectra(root)
[root,c]=analysis_setup(root);out=fullfile(root,'results','core');
T=readtable(fullfile(root,'inputs','core','markov_normalized_long.csv'),'TextType','string');
Q=readtable(fullfile(root,'inputs','core','development_queries.csv'),'TextType','string');
S=struct([]);R=struct([]);qc={};nodes={};dom={};spec={};prefixRows={};
for ch=["My","Mz"]
 B=T(T.Channel==ch,:);keep=B.Cycles>0;
 assert(all(isfinite(B.Cycles))&&all(B.Cycles>=0));assert(all(B.Range_Nm(keep)>0));
 rr=B.Range_Nm(keep);nn=B.Cycles(keep);[r,~,ix]=unique(rr);n=accumarray(ix,nn);
 a=abs(Q.Transfer_MPa_per_Nm(Q.Channel==ch)).*Q.GammaM(Q.Channel==ch);
 fit=Q.Channel==ch & Q.PrimaryTraining==1 & Q.GammaM==1;
 train=abs(Q.Transfer_MPa_per_Nm(fit));bounds=[min(a),max(a)];mid=mean(log(bounds));hw=diff(log(bounds))/2;
 s=struct('channel',ch,'r',r,'n',n,'rawR',rr,'rawN',nn,'train',train,'bounds',bounds,'prefix',fatigue.prefix(r,n,c));
 S=[S,s];
 for j=1:numel(r),prefixRows(end+1,:)={ch,r(j),s.prefix.P(j+1),s.prefix.S(j),s.prefix.scale};end
 qc(end+1,:)={ch,height(B),numel(rr),numel(r),sum(nn),min(rr),max(rr),bounds(1),bounds(2),numel(train)};
 for j=1:numel(r),spec(end+1,:)={ch,r(j),n(j)};end
 R=[R,rep(ch+"_Raw",ch,"Raw",NaN,rr,nn,[-Inf,Inf],16*numel(rr))];
 R=[R,rep(ch+"_Pooled",ch,"Pooled",NaN,r,n,[-Inf,Inf],16*numel(r))];
 R=[R,rep(ch+"_Prefix",ch,"Prefix",NaN,r,n,[-Inf,Inf],24*numel(r)+24)];
 orders={(1:numel(r)).',flipud((1:numel(r)).')};
 for seed=[11 29 47],rng(seed,'twister');orders{end+1}=randperm(numel(r)).';end
 for oi=1:numel(orders)
  p=fatigue.positive(r,n,train,c,orders{oi});assert(p.accepted);
  R=[R,rep(ch+"_Positive"+oi,ch,"Positive",oi,p.range,p.weights,[-Inf,Inf],16*p.nodes)];
 end
 for f=c.DomainFactors(:).'
  b=exp(mid+[-1,1]*hw*f);p=fatigue.domain(r,n,b,c);
  id=ch+"_Domain"+string(f);R=[R,rep(id,ch,"Domain",f,p.r,p.n,b,16*numel(p.r)+16)];
  dom(end+1,:)={id,ch,f,b(1),b(2),p.internal,p.lowMoment,p.highMoment,p.countError,numel(p.r),16*numel(p.r)+16};
  u=fatigue.uniform(r,n,numel(p.r));R=[R,rep(ch+"_Uniform"+string(f),ch,"Uniform",f,u.r,u.n,[-Inf,Inf],16*numel(u.r))];
 end
end
for k=1:numel(R)
 for j=1:numel(R(k).r),nodes(end+1,:)={R(k).id,R(k).channel,R(k).method,R(k).factor,R(k).r(j),R(k).n(j)};end
end
fatigue.write(cell2table(prefixRows,'VariableNames',{'Channel','Range','PrefixLow','SuffixHigh','Scale'}),fullfile(out,'prefix_payload.csv'));
fatigue.write(cell2table(spec,'VariableNames',{'Channel','Range','Count'}),fullfile(out,'spectra.csv'));
fatigue.write(cell2table(qc,'VariableNames',{'Channel','RawCells','PositiveCells','UniqueRanges','TotalCount','MinRange','MaxRange','DevelopmentLower','DevelopmentUpper','TrainingFunctions'}),fullfile(out,'source_qc.csv'));
fatigue.write(cell2table(nodes,'VariableNames',{'RepID','Channel','Method','Factor','Range','Count'}),fullfile(out,'nodes.csv'));
fatigue.write(cell2table(dom,'VariableNames',{'RepID','SourceChannel','Factor','ALower','AUpper','InternalNodes','LowerTailMoment','UpperTailMoment','CountRelativeError','CoreNodes','CoreBytes'}),fullfile(out,'domains.csv'));
fid=fopen(fullfile(out,'sn_config.json'),'w');fprintf(fid,'%s',jsonencode(c,PrettyPrint=true));fclose(fid);
save(fullfile(out,'prepared.mat'),'S','R','c','-v7');test_spectra(root);
end
function o=rep(id,ch,m,f,r,n,b,bytes)
o=struct('id',id,'channel',ch,'method',m,'factor',f,'r',r,'n',n,'b',b,'bytes',bytes);
end

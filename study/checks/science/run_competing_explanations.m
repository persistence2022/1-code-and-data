function run_competing_explanations(stageRoot)
if nargin<1,stageRoot=fileparts(fileparts(fileparts(mfilename('fullpath'))));end
out=fullfile(stageRoot,'checks','science');inp=fullfile(out,'inputs');
S=readtable(fullfile(inp,'spectra.csv'),'TextType','string');
Q=readtable(fullfile(inp,'development_queries.csv'),'TextType','string');
QC=readtable(fullfile(inp,'source_qc.csv'),'TextType','string');
PN=readtable(fullfile(out,'competing_explanations_nodes.csv'),'TextType','string');
PS=readtable(fullfile(out,'competing_explanations_summary.csv'),'TextType','string');
knee=45*.2^(1/3);nr={};sr={};cr={};
labels=["count_and_training","count_training_and_global_moments","count_training_global_moments_and_branch_share"];
for ch=["My","Mz"]
 p=S(S.Channel==ch,:);r=p.Range;n=p.Count;N=numel(r);
 train=abs(Q.Transfer_MPa_per_Nm(Q.Channel==ch&Q.PrimaryTraining==1&Q.GammaM==1));
 q=QC(QC.Channel==ch,:);b=[q.DevelopmentLower,q.DevelopmentUpper];
 events=knee./r;events=events(events>=b(1)&events<=b(2));
 a=unique([logspace(log10(b(1)),log10(b(2)),501)';train;events]);
 G=kernel(r,a,knee);D=G*n;GT=kernel(r,train,knee);DT=GT*n;
 base=[n'/sum(n);GT.*n'./DT];z=r/max(r);m3=n.*z.^3;m5=n.*z.^5;
 direction=cos(2*pi*((1:N)'-.5)/N)+.5*sin(6*pi*((1:N)'-.5)/N);
 for level=1:3
  A=base;
  if level>=2,A=[A;m3'/sum(m3);m5'/sum(m5)];end
  if level>=3,A=[A;(GT.*(train*r'<knee)).*n'./DT];end
  [~,sv,V]=svd(A);s=diag(sv);rk=sum(s>1e-12*s(1));Z=V(:,rk+1:end);
  delta=Z*(Z'*direction);delta=.8*delta/max(abs(delta));nh=n.*(1+delta);
  DH=G*nh;f=(G.*(a*r'<knee))*n./D;fh=(G.*(a*r'<knee))*nh./DH;
  countError=abs(sum(nh)/sum(n)-1);trainError=max(abs(GT*nh./DT-1));
  moment3=abs(sum(nh.*z.^3)/sum(m3)-1);moment5=abs(sum(nh.*z.^5)/sum(m5)-1);
  LG=GT.*(train*r'<knee);branchError=max(abs(LG*nh./(GT*nh)-LG*n./DT));
  expected=PN(PN.Channel==ch&PN.Control==labels(level),:);expected=sortrows(expected,'Range');
  weightDifference=max(abs(nh-expected.ConstructedCount)./n);
  predictedPython=kernel(r,a,knee)*expected.ConstructedCount;
  crossDamage=max(abs(DH./predictedPython-1));
  assert(min(nh./n)>=.2-1e-12&&countError<1e-11&&trainError<1e-11);
  if level>=2,assert(max([moment3,moment5])<1e-11);end
  if level>=3,assert(branchError<1e-11);end
  assert(weightDifference<1e-8&&crossDamage<1e-10);
  hull=a>=min(train)&a<=max(train);err=max(abs(DH./D-1));hullerr=max(abs(DH(hull)./D(hull)-1));
  ex=PS(PS.Channel==ch&PS.Control==labels(level),:);assert(abs(err-ex.MaxDomainRelError)<1e-9);
  for j=1:N,nr(end+1,:)={ch,labels(level),r(j),n(j),nh(j),delta(j)};end
  for j=1:numel(a),cr(end+1,:)={ch,labels(level),a(j),D(j),DH(j),DH(j)/D(j)-1,f(j),fh(j),2*(fh(j)-f(j)),ismember(a(j),train)};end
  sr(end+1,:)={ch,labels(level),N,size(A,1),rk,N-rk,numel(train),min(train),max(train),b(1),b(2),min(nh./n),countError,trainError,moment3,moment5,branchError,hullerr,err,weightDifference,crossDamage};
 end
end
writetable(cell2table(nr,'VariableNames',{'Channel','Control','Range','ObservedCount','ConstructedCount','RelativePerturbation'}),fullfile(out,'matlab_competing_explanations_nodes.csv'));
writetable(cell2table(cr,'VariableNames',{'Channel','Control','EffectiveA','ReferenceDamage','ConstructedDamage','SignedRelativeError','SourceLowFraction','ConstructedLowFraction','LogRatioSlope','IsTraining'}),fullfile(out,'matlab_competing_explanations_curves.csv'));
T=cell2table(sr,'VariableNames',{'Channel','Control','SourceNodes','ConstraintRows','ConstraintRank','Nullity','TrainingQueries','TrainingLower','TrainingUpper','DevelopmentLower','DevelopmentUpper','MinWeightRatio','CountRelError','MaxTrainingRelError','Global3MomentRelError','Global5MomentRelError','MaxTrainingBranchShareAbsError','MaxTrainingHullRelError','MaxDomainRelError','CrossWeightDifferenceRelativeToOriginal','CrossDamageRelError'});
writetable(T,fullfile(out,'matlab_competing_explanations_summary.csv'));disp(T(:,{'Channel','Control','MaxTrainingHullRelError','MaxDomainRelError','CrossDamageRelError'}));
f=fopen(fullfile(out,'matlab_competing_explanations_report.json'),'w');cleanup=onCleanup(@()fclose(f));
fprintf(f,'%s',jsonencode(struct('Status','PASS','MATLAB',version,'Cases',height(T),'MaximumCrossLanguageDamageRelError',max(T.CrossDamageRelError),'MaximumCrossWeightDifferenceRelativeToOriginal',max(T.CrossWeightDifferenceRelativeToOriginal),'Direction','One fixed rank-periodic direction, no direction search','IndependentPython','audit_competing_explanations.py'),'PrettyPrint',true));
end
function G=kernel(r,a,k)
q=a(:)*r(:)'/k;G=q.^3/1e7;lo=q<1;G(lo)=q(lo).^5/1e7;
end

function check_cycles(dataRoot,outDir)
% Independent MATLAB rainflow totals on the three angular test records.
root=fileparts(fileparts(mfilename('fullpath')));
if nargin<1, dataRoot=fileparts(root); end
if nargin<2, outDir=fullfile(root,'rebuilt'); end
assert(license('test','Signal_Toolbox'))
rd=@(file) readtable(fullfile(outDir,file),'TextType','string','VariableNamingRule','preserve');
M=readtable(fullfile(dataRoot,'raw','original_file_manifest.csv'),'TextType','string','VariableNamingRule','preserve');
P=sortrows(rd('sites.csv'),{'Geometry','ID'});
Q=rd('site_damage.csv'); W=rd('grid_summary.csv'); A=rd('x3_end_coefficients.csv');
names=["Fx","Fy","Fz","Mx","My","Mz"];
slots=compose("D%02d",1:18);
summary=cell(0,1);
for id=[194 150 156]
    r=M(M.run_id==id,:);
    archive=java.util.zip.ZipFile(char(fullfile(dataRoot,'raw','histories',r.volume)));
    closeArchive=onCleanup(@()archive.close());
    handle=archive.getInputStream(archive.getEntry(char(r.archive_member)));
    scanner=java.util.Scanner(handle,'US-ASCII');
    closeScanner=onCleanup(@()scanner.close());
    for k=1:4, scanner.nextLine(); end
    scanner.useDelimiter('\A');
    X=sscanf(char(scanner.next()),'%f',[55,Inf])';
    clear closeScanner closeArchive
    U=X(:,[53 54 55 50 51 52]);
    T=sortrows(Q(Q.id==id,:),'Geometry');
    assert(isequal(repelem(T.Geometry,18),P.Geometry))
    values=T{:,slots}'; expected=values(:);
    direct=calc(U,P{:,names});
    siteGap=max(abs(direct./expected-1));
    G=W(W.id==id & W.angles==32,:);
    mask=A.Element==G.Element & A.End==G.End;
    assert(nnz(mask)==1)
    phi=(0:31)'*2*pi/32;
    B=A{mask,"a_"+names}+cos(phi)*A{mask,"b_"+names}+sin(phi)*A{mask,"c_"+names};
    grid=calc(U,B);
    L=rd("grid_damage_"+string(id)+".csv");
    target=L{mask,compose("D%02d",0:31)}';
    gridGap=max(abs(grid./target-1));
    [peak,loc]=max(grid);
    assert(loc-1==G.index && abs(peak/G.Dgrid-1)<1e-8)
    assert(siteGap<1e-8 && gridGap<1e-8)
    summary{end+1}=table(id,size(U,1),numel(expected),numel(target),siteGap,gridGap,...
        'VariableNames',{'id','samples','candidateEntries','anglesAtWinningEnd','candidateGap','angleGap'});
end
results=vertcat(summary{:});
disp(results)
writetable(results,fullfile(outDir,'cycle_checks.csv'));
end

function D=calc(U,K)
s=45*(2e6/1e7)^(1/3);
D=zeros(size(K,1),1);
for i=1:size(K,1)
    q=rainflow(U*K(i,:)'/1e6);
    z=q(:,2)/s;
    D(i)=sum(q(:,1).*min(z.^5,z.^3))/1e7;
end
end


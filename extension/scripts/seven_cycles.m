function gaps=seven_cycles(dataRoot,outDir)

root=fileparts(fileparts(mfilename('fullpath')));
if nargin<1, dataRoot=fileparts(root); end
if nargin<2, outDir=fullfile(root,'rebuilt'); end
assert(license('test','Signal_Toolbox'))
rd=@(file) readtable(fullfile(outDir,file),'TextType','string','VariableNamingRule','preserve');
M=readtable(fullfile(dataRoot,'raw','original_file_manifest.csv'),'TextType','string','VariableNamingRule','preserve');
P=rd('seven_sites.csv'); Q=readmatrix(fullfile(outDir,'seven_cycle_inputs.csv'));
assert(isequal(size(Q),[9 1288]) && height(P)==1288)
nt=maxNumCompThreads(1);
cleanup=onCleanup(@() maxNumCompThreads(nt));
names=["Fx","Fy","Fz","Mx","My","Mz"];
ids=[73 107 128 148 150 156 194 259 275];
G=zeros(9,3);
for j=1:length(ids)
    id=ids(j);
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
    computed=calc(U,P{:,names});
    relerr=max(abs(computed./Q(j,:)'-1));
    G(j,:)=[id,numel(computed),relerr];
    assert(relerr<1e-8)
end
gaps=array2table(G,'VariableNames',{'id','entries','max_error'});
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


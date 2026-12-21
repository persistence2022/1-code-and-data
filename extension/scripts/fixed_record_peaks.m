function fixed_record_peaks(dataRoot,outDir,sitesDir)
ext=fileparts(fileparts(mfilename('fullpath')));
if nargin<1, dataRoot=fileparts(ext); end
if nargin<2, outDir=fullfile(ext,'rebuilt'); end
if nargin<3, sitesDir=fullfile(ext,'results'); end
assert(license('test','Signal_Toolbox'))
rd=@(file) readtable(file,'TextType','string','VariableNamingRule','preserve');
M=rd(fullfile(dataRoot,'raw','original_file_manifest.csv'));
P=rd(fullfile(sitesDir,'seven_sites.csv'));
A=rd(fullfile(outDir,'grid_models.csv'));
V=rd(fullfile(outDir,'fixed_record_profiles.csv'));
W=rd(fullfile(outDir,'fixed_record_grid.csv'));
names=["Fx","Fy","Fz","Mx","My","Mz"];
phi=(0:31)'*2*pi/32;
rows=cell(0,1);
maxerror=0;
for id=29:57:314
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
    for g=["N_G04","X3_G03","N_G03"]
        G=W(W.Geometry==g & W.id==id,:);
        assert(height(G)==1)
        mask=A.Geometry==g & A.Element==G.Element & A.End==G.End;
        assert(nnz(mask)==1)
        B=A{mask,"a_"+names}+cos(phi)*A{mask,"b_"+names}+sin(phi)*A{mask,"c_"+names};
        D=calc(U,B);
        L=V(V.Geometry==g & V.id==id,:);
        assert(height(L)==1 && L.Element==G.Element && L.End==G.End)
        target=L{1,compose("D%02d",0:31)}';
        maxerror=max(maxerror,max(abs(D./target-1)));
        assert(abs(D(1+G.angle_deg*32/360)/max(D)-1)<1e-8)
        assert(abs(max(D)/G.Dgrid-1)<1e-8)
        Q=P(P.Geometry==g,:);
        K=calc(U,Q{:,names});
        h=find(Q.selectionStage==2);
        [~,ix]=unique(Q.ID(h),'stable');
        assert(numel(ix)==14 && abs(max(K(h(ix)))/G.First7-1)<1e-8)
        [peak,k]=max(K(h));
        loc=Q(h(k),:);
        assert(abs(peak/G.Revised7-1)<1e-8)
        unionPeak=max(max(K),G.PeakAll);
        assert(abs(unionPeak/G.Extended-1)<1e-8)
        deg=mod(rad2deg(loc.theta),360);
        if min(deg,360-deg)<1e-9, deg=0; end
        rows{end+1}=table(g,id,loc.rule,loc.element,loc.endID,deg,peak,...
            'VariableNames',{'Geometry','id','rule','Element','End','angle_deg','Revised7'});
    end
end
assert(maxerror<1e-8)
fprintf('Largest relative difference across the 32 angles: %.12g\n',maxerror)
writetable(vertcat(rows{:}),fullfile(outDir,'fixed_record_locations.csv'));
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

function render_native(buildFolder,selection)
if nargin<1 || isempty(buildFolder),buildFolder=fullfile(fileparts(mfilename('fullpath')),'drawings');end
if nargin<2,selection=[compose("F%02d",2:11),compose("S%02d",1:8)];end
for id=reshape(string(selection),1,[])
    fn=fullfile(buildFolder,id+".json");s=jsondecode(fileread(fn));
    factor=1.5;W=s.w;H=s.h;
    f=figure('Visible','off','Name',id,'NumberTitle','off','Units','points',...
        'Color','w','Position',[10 10 W*factor H*factor],'Renderer','painters',...
        'InvertHardcopy','off','PaperUnits','points','PaperSize',[W*factor H*factor],...
        'PaperPosition',[0 0 W*factor H*factor],'ToolBar','none','MenuBar','none');
    a=axes('Parent',f,'Units','normalized','Position',[0 0 1 1],'Visible','off',...
        'XLim',[0 W],'YLim',[0 H],'YDir','reverse','Clipping','off','NextPlot','add',...
        'SortMethod','childorder','Tag','Illustration');
    gi=0;prev="";groups=0;N=numel(s.ops);ntext=0;
    for ix=1:N
        if iscell(s.ops),d=s.ops{ix};else,d=s.ops(ix);end
        key=string(d.panel)+" "+string(d.g)+" "+string(d.role);
        if key~=prev
            groups=groups+1;gi=hggroup('Parent',a,'Tag',strtrim(key),'DisplayName',strtrim(key));prev=key;
        end
        tag=char(string(d.kind)+"_"+string(ix));
        if strcmp(d.kind,'text')
            ntext=ntext+1;
            v=char(d.t);v=regexprep(v,'~([^~]+)~','{\\it $1}');v=regexprep(v,'\*([^\*]+)\*','{\\bf $1}');
            wgt='normal';if contains(d.f,'b'),wgt='bold';end
            text('Parent',gi,'Position',[d.x d.y 0],'String',v,'Interpreter','tex',...
                'FontName','Times New Roman','FontSize',factor*d.z,'FontWeight',wgt,...
                'HorizontalAlignment',d.al,'VerticalAlignment','middle',...
                'Rotation',-d.rot,'Color',rgbval(d.c),'Clipping','off','Tag',tag);
            continue
        end
        shape='-';if ~isempty(d.ds)
            if numel(d.ds)>2,shape='-.';elseif d.ds(1)<2,shape=':';else,shape='--';end
        end
        wid=max(.22,d.width*factor);
        switch d.kind
            case 'rect'
                xy=[d.x d.y;d.x+d.w d.y;d.x+d.w d.y+d.h;d.x d.y+d.h];
            case 'circ'
                ang=linspace(0,2*pi,45)';xy=[d.x+d.r*cos(ang),d.y+d.r*sin(ang)];
            case 'path'
                xy=d.pts;
                if d.closed,xy=[xy;xy(1,:)];end
            otherwise
                error('Unknown object type')
        end
        if ~isempty(d.fill)||strcmp(d.kind,'rect')
            z=patch('Parent',gi,'XData',xy(:,1),'YData',xy(:,2),'EdgeColor',rgbval(d.stroke),...
             'FaceColor',rgbval(d.fill),'LineWidth',wid,'LineStyle',shape,'Tag',tag,'Clipping','off');
        else
            z=line('Parent',gi,'XData',xy(:,1),'YData',xy(:,2),'Color',rgbval(d.stroke),...
             'LineWidth',wid,'LineStyle',shape,'Tag',tag,'Clipping','off');
        end
        assert(max(abs(z.XData(:)-xy(:,1)))<=1e-8 && max(abs(z.YData(:)-xy(:,2)))<=1e-8)
    end
    dat=fullfile(fileparts(mfilename('fullpath')),'series',id+".json");
    series=jsondecode(fileread(dat));f.UserData=struct('Identifier',id,'Sources',s.source,...
        'Series',series,'CoordinateSystem','Points from upper left. Numeric series use the source units.','PanelBoxes',s.panels);
    drawnow;target=fullfile(buildFolder,id+".fig");savefig(f,target);
    close(f);
    g=openfig(target,'new','invisible');drawnow;
    nn=numel(findall(g,'-regexp','Tag','^text_[0-9]+$'));
    np=numel(findall(g,'-regexp','Tag','^(rect|circ|path)_[0-9]+$'));
    assert(isequal(nn,ntext)&&nn+np==N && strcmp(g.UserData.Identifier,id))
    assert(numel(fieldnames(g.UserData.PanelBoxes))==numel(fieldnames(s.panels)))
    fprintf('%s: %d geometry, %d text objects, %d groups, %d panels verified\n',id,np,nn,groups,numel(fieldnames(s.panels)))
    print(g,fullfile(buildFolder,id+"_matlab.png"),'-dpng','-r96','-painters');
    close(g);
end
end
function c=rgbval(u)
if isempty(u),c='none';else,c=sscanf(char(u(2:end)),'%2x%2x%2x',[1,3])/255;end
end


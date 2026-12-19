function [T,S]=geo_extract(model,result,id)
E=result.EndActions;E.Group=string(E.Group);E.Case=string(E.Case);
E=sortrows(E(startsWith(E.Group,'lattice_'),:),{'Case','Element','End'});
r=height(E);D=zeros(r,1);t=D;node=D;a=D;b=D;c=D;tau=D;x=D;y=D;z=D;
for i=1:r
 el=model.elements(E.Element(i));D(i)=el.outer_diameter_m;t(i)=el.thickness_m;
 A=pi*(D(i)^2-(D(i)-2*t(i))^2)/4;I=pi*(D(i)^4-(D(i)-2*t(i))^4)/64;
 s=2*E.End(i)-3;a(i)=s*E.Fx_N(i)/A;b(i)=-s*E.Mz_Nm(i)*D(i)/2/I;c(i)=s*E.My_Nm(i)*D(i)/2/I;
 tau(i)=s*E.Mx_Nm(i)*D(i)/2/(2*I);if E.End(i)==1,node(i)=el.n1;else,node(i)=el.n2;end
 xyz=model.nodes(node(i),:);x(i)=xyz(1);y(i)=xyz(2);z(i)=xyz(3);
end
k=abs(a)+hypot(b,c);theta=atan2(c,b)+pi*(a<0);signed=a+b.*cos(theta)+c.*sin(theta);
assert(max(abs(abs(signed)-k))<1e-11*max(k));
T=table(repmat(string(id),r,1),E.Case,E.Group,E.Panel,E.Parent,E.Element,E.End,node,x,y,z,D,t,a,b,c,tau,k,theta,signed,...
 'VariableNames',{'Geometry','Case','Group','Panel','Parent','Element','End','Node','x_m','y_m','z_m','D_m','t_m','a_Pa_per_Nm','b_Pa_per_Nm','c_Pa_per_Nm','tau_Pa_per_Nm','k_peak_Pa_per_Nm','theta_rad','signed_at_peak_Pa_per_Nm'});
rows={};groups=["lattice_brace","lattice_crossbar","lattice_leg"];
for g=groups,for ch=unique(T.Case,'stable')'
 q=T(T.Group==g&T.Case==ch,:);assert(~isempty(q));[~,ix]=max(q.k_peak_Pa_per_Nm);one=q(ix,:);
 one.Role=string('primary');if g=="lattice_leg",one.Role="diagnostic";end
 rows{end+1}=one;
end,end
S=vertcat(rows{:});
end

function run_three_cases
root=fileparts(mfilename('fullpath'));out=fullfile(root,'results');if ~exist(out,'dir'),mkdir(out);end
diary(fullfile(out,'run.log'));started=tic;
knots=[0 0 0 0 1 1 1 1];degree=3;tau=linspace(0,1,10);
straight=[-1 0;-1/3 0;1/3 0;1 0];
crossing=[-1 -.5;1.6 1.4;-1.6 1.4;1 -.5];
cases={struct('name','variable_radius','ctrl',straight,'r',.06+.24*tau),...
 struct('name','crossing_constant','ctrl',crossing,'r',.12*ones(size(tau))),...
 struct('name','crossing_variable','ctrl',crossing,'r',.06+.16*tau)};
[X,Y]=meshgrid(linspace(-1.3,1.3,81),linspace(-.8,1.25,81));Q=[X(:),Y(:)];
opts=struct('nSamples',100,'maxIt',8,'tol',1e-10);
rows=zeros(3,10);
for c=1:3
 cfg=cases{c};sp=spmak(knots,cfg.ctrl');rsp=spapi(3,tau,cfg.r);
 fprintf('\nCase %d: %s\n',c,cfg.name);
 [dNewton,tNewton]=gridBsplineDistance2D(cfg.ctrl,knots,degree,1,1,1,opts,Q);
 radiusNewton=fnval(rsp,tNewton);phiNewton=radiusNewton(:)-dNewton(:);
 [dCoarse,~]=global_polyline_projection(sp,Q,4001);
 [dRef,tRef]=global_polyline_projection(sp,Q,8001);
 radiusRef=fnval(rsp,tRef);phiRef=radiusRef(:)-dRef(:);
 [pgCoarse,~]=component_boundary_polygons(cfg.ctrl(:,1),cfg.ctrl(:,2),cfg.r',...
  {knots},degree,tau,1,1,1001);
 [pgFine,geometry]=component_boundary_polygons(cfg.ctrl(:,1),cfg.ctrl(:,2),cfg.r',...
  {knots},degree,tau,1,1,2001);
 [sdfCoarse,~]=polygon_signed_distances(pgCoarse,Q,80);
 [sdfBoundary,~]=polygon_signed_distances(pgFine,Q,80);
 if c==1
  exact=sqrt(Q(:,2).^2+max(abs(Q(:,1))-1,0).^2);assert(max(abs(dRef-exact))<1e-12);
 end
 projectionError=dNewton-dRef;geometryError=phiRef-sdfBoundary;totalError=phiNewton-sdfBoundary;
 near=abs(sdfBoundary)<.05;away=abs(sdfBoundary)>1e-5;
 mismatch=away & ((phiRef>=0)~=(sdfBoundary>=0));
 rows(c,:)=[max(abs(projectionError)),sqrt(mean(projectionError.^2)),max(abs(dRef-dCoarse)),...
  max(abs(phiNewton-phiRef)),max(abs(geometryError)),sqrt(mean(geometryError(near).^2)),...
  100*sum(mismatch)/sum(away),max(abs(sdfBoundary-sdfCoarse)),...
  mean(phiRef>=0),mean(sdfBoundary>=0)];
 f=figure('Visible','off','Position',[100 100 1450 820]);tl=tiledlayout(f,2,3,'TileSpacing','compact');
 ax=nexttile(tl);plot(ax,pgFine{1},'FaceColor',[.8 .9 .8]);hold(ax,'on');uu=linspace(0,1,501);P=fnval(sp,uu)';plot(ax,P(:,1),P(:,2),'m-','LineWidth',1.5);title(ax,'Explicit ribbon and centerline');axis(ax,'equal');
 ax=nexttile(tl);plot(ax,uu,fnval(rsp,uu),'LineWidth',1.5);xlabel(ax,'t');ylabel(ax,'R(t)');title(ax,'Radius profile');grid(ax,'on');
 ax=nexttile(tl);imagesc(ax,X(1,:),Y(:,1),reshape(abs(projectionError),size(X)));set(ax,'YDir','normal');colorbar(ax);axis(ax,'equal','tight');title(ax,'Centerline distance error: Newton vs global');
 ax=nexttile(tl);contourf(ax,X,Y,reshape(sdfBoundary,size(X)),25,'LineStyle','none');hold(ax,'on');contour(ax,X,Y,reshape(sdfBoundary,size(X)),[0 0],'k','LineWidth',1);colorbar(ax);axis(ax,'equal','tight');title(ax,'Reference boundary signed distance');
 ax=nexttile(tl);contour(ax,X,Y,reshape(sdfBoundary,size(X)),[0 0],'k','LineWidth',2);hold(ax,'on');contour(ax,X,Y,reshape(phiRef,size(X)),[0 0],'r--','LineWidth',1.4);contour(ax,X,Y,reshape(phiNewton,size(X)),[0 0],'b:','LineWidth',1);axis(ax,'equal','tight');title(ax,'Zero contours: boundary black / field red / Newton blue');
 ax=nexttile(tl);contourf(ax,X,Y,reshape(geometryError,size(X)),25,'LineStyle','none');colorbar(ax);axis(ax,'equal','tight');title(ax,'Geometric error: R(t_global)-d_global minus boundary SDF');
 title(tl,strrep(cfg.name,'_',' '));exportgraphics(f,fullfile(out,[cfg.name '.png']),'Resolution',160);close(f);
 save(fullfile(out,[cfg.name '.mat']),'cfg','knots','tau','opts','Q','X','Y','dNewton','tNewton','dRef','tRef','phiNewton','phiRef','sdfBoundary','projectionError','geometryError','totalError','mismatch','geometry','pgFine');
 if c>1
  tc=[(1-sqrt(1-8/11.6))/2,(1+sqrt(1-8/11.6))/2];
  fprintf('Crossing t = %.8f, %.8f; radius = %.8f, %.8f\n',tc,fnval(rsp,tc));
 end
end
names=cellfun(@(s)s.name,cases,'UniformOutput',false)';
T=array2table(rows,'VariableNames',{'projection_max','projection_RMSE','projection_reference_refinement',...
 'field_projection_max','geometric_field_max','geometric_near_boundary_RMSE','sign_mismatch_percent',...
 'boundary_reference_refinement','field_grid_solid_fraction','boundary_grid_solid_fraction'});
T=addvars(T,names,'Before',1,'NewVariableNames','case');writetable(T,fullfile(out,'summary.csv'));disp(T);
fprintf('Total time %.2f seconds\n',toc(started));diary off;
end
function [distance,tstar]=global_polyline_projection(sp,Q,n)
t=linspace(0,1,n);P=fnval(sp,t)';best=inf(size(Q,1),1);tstar=zeros(size(best));
for j=1:n-1
 e=P(j+1,:)-P(j,:);den=sum(e.^2);if den<1e-28,continue;end
 rel=Q-P(j,:);s=max(0,min(1,(rel*e')/den));delta=rel-s.*e;d2=sum(delta.^2,2);
 take=d2<best;best(take)=d2(take);tstar(take)=t(j)+s(take)*(t(j+1)-t(j));
end
distance=sqrt(best);
end

function [D, T, Xproj, Yproj] = gridBsplineDistance2D(ctrl, knots, p, lelx, lely, kkts, opts, pmid)
if nargin < 7 || isempty(opts), opts = struct; end
nSamples = getdef(opts,'nSamples',400);
maxIt    = getdef(opts,'maxIt',8);
tol      = getdef(opts,'tol',1e-10);
ctrl  = double(ctrl);
[n1,d]= size(ctrl);  assert(d==2);
n = n1-1;
knots = knots(:).';
assert(numel(knots) == (n + p + 2),'knots 长度必须为 n+p+2');
coefs = ctrl.';                    % 2 x (n+1)
sp = spmak(knots, coefs);          % B-SPLINE
sp1 = fnder(sp,1);
sp2 = fnder(sp,2);
umin = knots(1+p);        % U_p
umax = knots(end-p);      % U_{m-p}
pmid(:,1) = pmid(:,1) / lelx;
pmid(:,2) = pmid(:,2) / lely;
Ny = length(pmid); Nx = 1;
P  = [pmid(:,1), pmid(:,2)];
tt  = linspace(umin, umax, nSamples);
C   = fnval(sp, tt);
idx = knnsearch(C.', P);
t   = tt(idx).';
for it = 1:maxIt
    X   = fnval(sp,  t).';
    X1  = fnval(sp1, t).';
    X2  = fnval(sp2, t).';
    R   = X - P;
    g   = sum(R.*X1,2);
    gp  = sum(X1.*X1,2) + sum(R.*X2,2);
    step = g ./ max(gp, eps);
    tnew = t - step;
    tnew = min(umax, max(umin, tnew));
    if max(abs(tnew - t)) < tol, t = tnew; break; end
    t = tnew;
end
Xmid = fnval(sp, t).';             % K x 2
d2   = sum((Xmid - P).^2,2);
P0 = fnval(sp, umin).'; d20 = sum((P0 - P).^2,2);
P1 = fnval(sp, umax).'; d21 = sum((P1 - P).^2,2);
choose0 = d20 < d2 & d20 <= d21;
choose1 = d21 < d2 & d21 <  d20;
if any(choose0)
    t(choose0)      = umin;
    Xmid(choose0,:) = repmat(P0, nnz(choose0), 1);
end
if any(choose1)
    t(choose1)      = umax;
    Xmid(choose1,:) = repmat(P1, nnz(choose1), 1);
end
d  = sqrt(sum((Xmid - P).^2,2));
endpointHit = (abs(t-umin)<1e-12) | (abs(t-umax)<1e-12);
if ~isempty(kkts) && kkts~=1
    d(endpointHit) = kkts * d(endpointHit);
end
D     = reshape(d,        Ny, Nx);
T     = reshape(t,        Ny, Nx);
Xproj = reshape(Xmid(:,1),Ny, Nx);
Yproj = reshape(Xmid(:,2),Ny, Nx);
end
function val=getdef(s,field,defaultVal)
if isfield(s,field)&&~isempty(s.(field)),val=s.(field);else,val=defaultVal;end
end

function [regions,geometry] = component_boundary_polygons(x,y,r,knots,p,tau,rs,h,nSamples)
nc=size(x,2);regions=cell(nc,1);geometry=cell(nc,1);
for j=1:nc
 sp=spmak(knots{j},[x(:,j),y(:,j)]');dsp=fnder(sp,1);
 if abs(rs-1)<1e-12,rsp=spapi(3,tau,r(:,j)');else,rsp=csaps(tau,r(:,j)',rs);end
 a=knots{j}(p+1);b=knots{j}(end-p);u=linspace(a,b,nSamples)';R=fnval(rsp,u)';R=R(:);
 cross=find(R(1:end-1).*R(2:end)<0);
 roots=zeros(numel(cross),1);
 for k=1:numel(cross),roots(k)=fzero(@(v) fnval(rsp,v),[u(cross(k)),u(cross(k)+1)]);end
 u=unique([u;roots]);R=fnval(rsp,u)';R=R(:);R(abs(R)<1e-12)=0;
 active=R>0;beg=find(diff([false;active])==1);fin=find(diff([active;false])==-1);
 region=polyshape();raw={};
 for k=1:numel(beg)
  first=beg(k);last=fin(k);
  if first>1,first=first-1;end;if last<numel(u),last=last+1;end
  uu=u(first:last);rr=max(0,R(first:last));X=fnval(sp,uu')';T=fnval(dsp,uu')';speed=vecnorm(T,2,2);
  if any(speed<=1e-12),error('Curve %d: degenerate tangent in active region; boundary cannot be defined.',j);end
  T=T./speed;N=[-T(:,2),T(:,1)];plus=X+h*rr.*N;minus=X-h*rr.*N;
  theta=linspace(-pi/2,pi/2,501)';
  if uu(end)==b && rr(end)>0
   endcap=X(end,:)+h*rr(end)*(cos(theta)*T(end,:)+sin(theta)*N(end,:));
   endcap(1,:)=minus(end,:);endcap(end,:)=plus(end,:);
  else,endcap=X(end,:);end
  theta=linspace(pi/2,3*pi/2,501)';
  if uu(1)==a && rr(1)>0
   startcap=X(1,:)+h*rr(1)*(cos(theta)*T(1,:)+sin(theta)*N(1,:));
   startcap(1,:)=plus(1,:);startcap(end,:)=minus(1,:);
  else,startcap=X(1,:);end
  outline=[plus;flipud(endcap);flipud(minus);flipud(startcap)];
  raw{end+1}=outline; %#ok<AGROW>
  pieces=cell(2*(size(plus,1)-1)+2,1);count=0;
  for m=1:size(plus,1)-1
   triangles={ [plus(m,:);minus(m,:);plus(m+1,:)], [minus(m,:);minus(m+1,:);plus(m+1,:)] };
   for z=1:2
    q=triangles{z};v=q(2,:)-q(1,:);w=q(3,:)-q(1,:);
    if abs(v(1)*w(2)-v(2)*w(1))>1e-18
     count=count+1;pieces{count}=polyshape(q(:,1),q(:,2),'Simplify',false);
    end
   end
  end
  if size(startcap,1)>2,count=count+1;pieces{count}=polyshape(startcap(:,1),startcap(:,2),'Simplify',false);end
  if size(endcap,1)>2,count=count+1;pieces{count}=polyshape(endcap(:,1),endcap(:,2),'Simplify',false);end
  if count>0,region=union(region,balanced_union(pieces(1:count)));end
 end
 regions{j}=region;
 geometry{j}=struct('u',u,'radius',R,'raw_outlines',{raw},'polygon_vertices',region.Vertices,...
  'area_normalized',area(region),'num_regions',region.NumRegions,'num_holes',region.NumHoles);
end
end
function pg=balanced_union(parts)
while numel(parts)>1
 next=cell(ceil(numel(parts)/2),1);
 for i=1:2:numel(parts)
  if i<numel(parts),next{(i+1)/2}=union(parts{i},parts{i+1});else,next{(i+1)/2}=parts{i};end
 end
 parts=next;
end
pg=parts{1};
end

function [fields,ks] = polygon_signed_distances(regions,points,rho)
fields=-inf(size(points,1),numel(regions));
for j=1:numel(regions)
 pg=regions{j};if isempty(pg.Vertices),continue;end
 v=pg.Vertices;separators=[0;find(any(isnan(v),2));size(v,1)+1];
 d2=inf(size(points,1),1);
 for ring=1:numel(separators)-1
  q=v(separators(ring)+1:separators(ring+1)-1,:);if size(q,1)<2,continue;end
  q=[q;q(1,:)];
  for k=1:size(q,1)-1
   A=q(k,:);e=q(k+1,:)-A;den=sum(e.^2);if den<1e-28,continue;end
   rel=points-A;s=max(0,min(1,(rel*e')/den));
   delta=rel-s.*e;d2=min(d2,sum(delta.^2,2));
  end
 end
 dist=sqrt(d2);inside=isinterior(pg,points);dist(~inside)=-dist(~inside);fields(:,j)=dist;
end
valid=any(isfinite(fields),1);if ~any(valid),error('All components are inactive; no zero-level boundary exists.');end
m=max(fields(:,valid),[],2);ks=m+log(sum(exp(rho*(fields(:,valid)-m)),2))/rho;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This Matlab code was written by ZC. Zhuang, SZ. Xu and Y.M. Xie         %
% Centre for Innovative Structures and Materials, Hohai & RMIT University %
% Please send your comments to: zhuanginhongkong@outlook.com              %
%                                                                         %
% Disclaimer:                                                             %
% The authors reserve all rights but do not guarantee that the code is    %
% free from errors. Furthermore, we shall not be liable in any event.     %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
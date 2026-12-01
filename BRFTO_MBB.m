function BRFTO_MBB(lelx, lely, vol_con)
%% PARAMETERS DEFINITION
scale = 1; h = 1;
lelx = 240*scale; lely =80*scale;
BDY = [0, 0; lelx, lely] ;
vol_con = 0.5;
E0 = 10; nu = 0.3;
D = E0/(1-nu^2)*[1  nu  0;  nu  1  0;  0  0  (1-nu)/2] ;
Meshdiff = 15*h; d1 = 0.5*h; d2 = 1.0*h;
%% INITIAL MESHING
[xn, yn] = meshgrid(0: h : lelx, 0: h : lely) ;
[p, t, ~, ~, Ve, pmid, K] = GenerateMesh(xn, yn, h, BDY, D, []) ;
n_p    = 10;             % CONTROL POINT NUMBER FOR EACH CURVE
n_comp = 14;             % THE NUMBER OF CURVES
n_rp = 10;               % RADIUS POINT NUMBER FOR EACH CURVE
opts.nSamples = 400;
opts.maxit    = 8;
opts.tol      = 1e-10;
kkts          = 1;
%% Heaviside & KS AGGREGATION（BOOLEAN PLUS）
rhoKS = 80;
eta   = 0.5;
beta  = 32;
prj  = @(v,eta,beta) (tanh(beta*eta)+tanh(beta*(v-eta)))./...
    (tanh(beta*eta)+tanh(beta*(1-eta)));
dprj = @(v,eta,beta) beta*(1-tanh(beta*(v-eta)).^2)./...
    (tanh(beta*eta)+tanh(beta*(1-eta)));
%% INITIAL DESIGN VARIABLES (CONTROL POINTS)
nx = ceil(n_comp/3);
ny = n_comp - nx;
x_h = repmat(linspace(0, h, n_p).', h, nx);
y_h = repmat(linspace(0, h, nx),    n_p, h);
x_v = repmat(linspace(0, h, ny),    n_p, h);
y_v = repmat(linspace(0, h, n_p).', h, ny);
x = [x_h, x_v];
y = [y_h, y_v];
x = 0.1 + (1-0.1)*x; % Initial centerlines only; no permanent exclusion
initial_x=x; initial_y=y; save('initial_layout.mat','initial_x','initial_y');
%% INITIAL RADIUS FIELD AT CONTROL POINTS
tau  = linspace(0,1,n_rp);             % INITIAL:0-1
r0   = repmat(0.02,n_rp,1);            % INITIAL:0.51
r    = repmat(r0(:),1,n_comp);         % n_r x n_comp
knots_all = cell(n_comp,1); % KNOT VECTOR
pP = 3;
for nn = 1:n_comp
    nP = numel(x(:,nn)) - 1;
    if nP == pP
        knots = [zeros(1,pP+1), ones(1,pP+1)];
    else
        inner = (1:(nP-pP)) / (nP-pP+1);
        knots = [zeros(1,pP+1), inner, ones(1,pP+1)];
    end
    knots_all{nn} = knots;
end
%% MMA-1 (B-SPLINE CONTROL POINTS)
m_xy = 1;
nxy = n_p*n_comp;
n1 = 2*nxy;
move_xy = 0.2;
xval0_xy = [x(:); y(:)];
xmin0_xy = [0 * ones(nxy,1); 0 * ones(nxy,1)];
xmax0_xy = [h * ones(nxy,1); h * ones(nxy,1)];
xlow_xy  = xmin0_xy;
xupp_xy  = xmax0_xy;
xold1_xy = xval0_xy;
xold2_xy = xold1_xy;
a0_xy    = 1;
a_xy     = zeros(m_xy,1);
c_xy     = 5000*ones(m_xy,1);
d_xy     = zeros(m_xy,1);
%% MMA-2 (RADIUS FIELD)
m_r     = 1;
n_rvar  = n_rp*n_comp;
move_r  = 0.012;
xold1_r = r(:);
xold2_r = xold1_r;
xmin0_r = -0.49*ones(n_rvar,1);
xmax0_r = 0.3*ones(n_rvar,1);
xlow_r  = xmin0_r;
xupp_r  = xmax0_r;
a0_r    = 1;
a_r     = zeros(m_r,1);
c_MMA_r = 5000*ones(m_r,1);
d_r     = zeros(m_r,1);
%% PRE-ALLOCATIONS
rr   = zeros(length(t), n_comp);
ddn        = zeros(length(t), n_comp);
phi        = zeros(length(t), n_comp);
dphi_ddd   = zeros(length(t), n_comp);
dphi_drr   = zeros(length(t), n_comp);
Dgrid      = cell(n_comp,1);
Tcell      = cell(n_comp,1);
XprojC     = cell(n_comp,1);
YprojC     = cell(n_comp,1);
Jrt_cell   = cell(n_comp,1);
drdt_cell  = cell(n_comp,1);
dc_dx  = zeros(n_p, n_comp);
dc_dy  = zeros(n_p, n_comp);
dc_dr  = zeros(n_rp,n_comp);
dv_dx  = zeros(n_p, n_comp);
dv_dy  = zeros(n_p, n_comp);
dv_dr  = zeros(n_rp,n_comp);
xPhys_vec = ones(length(t),1);
%% MAIN LOOP
loop = 0 ; loopbeta = 0; maxitr = 200; change = 1;
while loop < maxitr
    loop = loop + 1 ; loopbeta = loopbeta + 1;
    rs = 0.3;
    for nn = 1:n_comp
        ctrl = [x(:,nn), y(:,nn)];   % CONTROL POINTS
        [dd, Tn, Xpn, Ypn] = gridBsplineDistance2D(ctrl, knots_all{nn}, pP, lelx, lely, kkts, opts, pmid);
        Dgrid{nn}    = dd;
        Tcell{nn}    = Tn;
        XprojC{nn}   = Xpn;
        YprojC{nn}   = Ypn;
        [rr(:,nn), drr_dt, Jrt_r, ~] = lin_interp_and_jacs(Tn(:), tau, r(:,nn),rs);
        Jrt_cell{nn}  = Jrt_r;      % nele x n_r
        drdt_cell{nn} = drr_dt(:);    % nele x 1
        ddn(:,nn) = dd(:)/h;
        phi(:,nn)       = rr(:,nn) - ddn(:,nn) + eta;
        dphi_ddd(:,nn)  = -1/h;          % ∂φ/∂d
        dphi_drr(:,nn)  = 1;        % ∂φ/∂rr
    end
    [phi2, dphi2_dphi] = ks_max_agg(phi, rhoKS);
    xPhys_vec = prj(phi2,eta,beta);
    dxPhys_dphi2 = dprj(phi2,eta,beta);
    %% 3D visualization of the aggregated level-set field phi2
    fig1 = figure(1);
    clf(fig1);
    colormap summer;
    patch( 'Faces', t, 'Vertices', p, 'FaceVertexCData', xPhys_vec, 'FaceColor', 'flat') ;
    hold on ; axis off equal tight ; set(gca,'YDir','reverse');
    drawnow;
    [dCe, J0] = FEA(t, p, BDY, xPhys_vec, K) ;
    dVe = Ve./sum(Ve); % SENSITIVITY OF VOLUME
    dc_dxPhys = dCe(:) ;
    dv_dxPhys = dVe(:) ;
    for nn = 1:n_comp
        ctrl  = [x(:,nn), y(:,nn)];
        dd    = Dgrid{nn};          % nely x nelx
        Tn    = Tcell{nn};          % nely x nelx
        Xproj = XprojC{nn};
        Yproj = YprojC{nn};
        Jrt_r = Jrt_cell{nn};       % (nele x n_r)
        drr_dt = drdt_cell{nn};      % (nele x 1)
        [ddd_dx, ddd_dy, dTdx, dTdy] = gridBsplineDistance2D_sens(ctrl, knots_all{nn}, pP, lelx, lely, dd, Tn, Xproj, Yproj, kkts, opts, pmid);
        dc_ddd  = dc_dxPhys .* dxPhys_dphi2 .* dphi2_dphi(:,nn) .* dphi_ddd(:,nn);
        dv_ddd  = dv_dxPhys .* dxPhys_dphi2 .* dphi2_dphi(:,nn) .* dphi_ddd(:,nn);
        dc_drr  = dc_dxPhys .* dxPhys_dphi2 .* dphi2_dphi(:,nn) .* dphi_drr(:,nn);
        dv_drr  = dv_dxPhys .* dxPhys_dphi2 .* dphi2_dphi(:,nn) .* dphi_drr(:,nn);
        dc_dx_d  = ddd_dx.' * dc_ddd;      % (n_p x 1)
        dc_dy_d  = ddd_dy.' * dc_ddd;      % (n_p x 1)
        dv_dx_d  = ddd_dx.' * dv_ddd;
        dv_dy_d  = ddd_dy.' * dv_ddd;
        dc_dT  = dc_drr  .* drr_dt;      % (nele x 1)
        dv_dT  = dv_drr  .* drr_dt;
        dc_dx_T  = dTdx.' * dc_dT;      % (n_p x 1)
        dc_dy_T  = dTdy.' * dc_dT;
        dv_dx_T  = dTdx.' * dv_dT;
        dv_dy_T  = dTdy.' * dv_dT;
        dc_dx(:,nn)  = dc_dx_d  + dc_dx_T;
        dc_dy(:,nn)  = dc_dy_d  + dc_dy_T;
        dv_dx(:,nn)  = dv_dx_d  + dv_dx_T;
        dv_dy(:,nn)  = dv_dy_d  + dv_dy_T;
        dc_dr(:,nn)  = Jrt_r.' * dc_drr;
        dv_dr(:,nn)  = Jrt_r.' * dv_drr;
    end
    %% MMA-1: (x,y)
    xval_xy = [x(:); y(:)];
    xmin_xy = max(xmin0_xy, xval_xy - move_xy);
    xmax_xy = min(xmax0_xy, xval_xy + move_xy);
    f0val_xy = J0;
    df0dx_xy = [dc_dx(:); dc_dy(:)];
    g_vol = sum(Ve.* xPhys_vec)/(lelx * lely * vol_con) - 1;
    dg_vol_xy = [dv_dx(:); dv_dy(:)]'/(vol_con);
    fval_xy = [g_vol];
    dfdx_xy = [dg_vol_xy];
    [xmma_xy,~,~,~,~,~,~,~,~,xlow_xy,xupp_xy] = ...
        mmasub(m_xy,n1,loop,xval_xy,xmin_xy,xmax_xy, ...
        xold1_xy,xold2_xy, ...
        f0val_xy,df0dx_xy,fval_xy,dfdx_xy, ...
        xlow_xy,xupp_xy,a0_xy,a_xy,c_xy,d_xy);
    xnew_xy  = xmma_xy;
    x(:)   = xnew_xy(1:nxy);
    y(:)   = xnew_xy(nxy+1:end);
    xold2_xy = xold1_xy;
    xold1_xy = xval_xy;
    xval_r = r(:);
    xmin_r = max(xmin0_r, xval_r - move_r);
    xmax_r = min(xmax0_r, xval_r + move_r);
    f0val_r = J0;
    df0dx_r = dc_dr(:);
    dg_vol_dr = dv_dr(:)'/(vol_con);
    fval_r = [g_vol];
    dfdx_r = [dg_vol_dr];
    [xmma_r,~,~,~,~,~,~,~,~,xlow_r,xupp_r] = ...
        mmasub(m_r,n_rvar,loop,xval_r,xmin_r,xmax_r,xold1_r,xold2_r, ...
        f0val_r,df0dx_r,fval_r,dfdx_r,xlow_r,xupp_r,a0_r,a_r,c_MMA_r,d_r);
    r(:)    = xmma_r(:);
    xold2_r = xold1_r;
    xold1_r = xval_r;
    vol = sum(Ve.* xPhys_vec)/(lelx * lely) ;
    WetE = Ve .* min(abs(xPhys_vec - 0), abs(xPhys_vec - 1));
    delta = sum(WetE) / sum(Ve);
    Obj(loop) = J0;
    volc(loop) = vol;
    betac(loop) = beta;
    deltac(loop) = delta;
    if loop > 5
        change = max(abs(Obj(loop) - Obj(loop-5:loop-1))) / abs(Obj(loop));
    end
    fprintf( 'It.:%5i Obj.:%8.5f Vol.:%7.5f ch.:%7.3f 0/1:%7.3f\n', loop, J0, vol, change, delta) ;
    %% curvature
    opts.eps_abs  = 1e-6;
    kappa = zeros(opts.nSamples,n_comp);
    r_samp = zeros(opts.nSamples,n_comp);
    Xs = zeros(opts.nSamples,n_comp);
    Ys = zeros(opts.nSamples,n_comp);
    dkap_dx = cell(n_comp,1);
    dkap_dy = cell(n_comp,1);
    for nn = 1:n_comp
        [kappa(:,nn), dkap_dx{nn}, dkap_dy{nn}, uvec,Xs(:,nn),Ys(:,nn)] = bspline_curvature(x(:,nn), y(:,nn), knots_all{nn}, pP, opts);
        [r_samp(:,nn), ~, ~, ~] = lin_interp_and_jacs(uvec, tau, r(:,nn),rs);
    end
    if (loopbeta > 5) && (delta < 0.01) && (change < 0.01) && abs(vol - vol_con)/vol_con < 0.01
        fprintf('Optimization converged at iteration %d\n', loop);
        break;
    end
    if (loop >= 0 && loopbeta >= 30 && change < 0.01)
        if beta <= 512
            beta = 2*beta;
        end
        loopbeta = 0;
        fprintf('Parameter beta increased to %g.\n',beta);
        xBF = griddata(pmid(:,1), pmid(:,2), xPhys_vec , xn, yn, 'linear') ;
        xBD = griddata(pmid(:,1), pmid(:,2), xPhys_vec , xn, yn, 'nearest') ;
        xBF(isnan(xBF)) = xBD(isnan(xBF)) ;
        figure(4);set(gcf,'Visible','off');
        [ccc] = ContourPoints(contour(xn, yn, xBF, [0.5 0.5]), d1, d2) ;
        close(4)
        [p,t,t1,t2,Ve,pmid,K] = GenerateMesh(xn, yn, h, BDY, D, ccc, xBF, Meshdiff);
        xPhys_vec = ones(length(t),1);
        xPhys_vec (1:length(t1)) = 0;
        rr   = zeros(length(t), n_comp);
        ddn         = zeros(length(t), n_comp);
        phi         = zeros(length(t), n_comp);
        dphi_ddd    = zeros(length(t), n_comp);
        dphi_drr    = zeros(length(t), n_comp);
    end
    if rhoKS <= 128 && mod(loop,20) == 0
        rhoKS = rhoKS + 10;
    end
end
figure(4);clf;set(gcf,'Visible','off');
Meshdiff = 15*h;
xBF = griddata(pmid(:,1), pmid(:,2), xPhys_vec , xn, yn, 'linear') ;
xBD = griddata(pmid(:,1), pmid(:,2), xPhys_vec , xn, yn, 'nearest') ;
xBF(isnan(xBF)) = xBD(isnan(xBF)) ;
[ccc] = ContourPoints(contour(xn, yn, xBF, [0.5 0.5]), d1, d2) ;
close(4)
[p,t,t1,t2,Ve,pmid,K] = GenerateMesh(xn, yn, h, BDY, D, ccc, xBF, Meshdiff);
xPhys_vec = ones (length(t),1);
xPhys_vec(1:length(t1)) = 1e-9;
[dCe, J0] = FEA(t, p, BDY, xPhys_vec, K) ;
fprintf( 'It.:%5i Obj.:%8.5f Vol.:%7.5f', loop, J0, sum(Ve.* xPhys_vec)/(lelx * lely)) ;
save('HistoryMBB.mat','xn','yn','pmid','Obj','volc','betac','deltac');
end
%% FINITE ELEMENT ANALYSIS
function [dCe, J] = FEA(t, p, BDY, x, K)
NT = length(t); NDOF = 2*length(p);
elemDof = zeros(NT,6); elemDof(:,[1 3 5]) = 2*t-1; elemDof(:,[2 4 6]) = 2*t;
iK = reshape( kron( elemDof, ones(6,1))', 36*NT,1) ;
jK = reshape( kron( elemDof, ones(1,6))', 36*NT,1) ;
xPhys = 1e-9+(1-1e-9)*x.^3;
dxPhys = 3*(1-1e-9)*x.^2;
xi = repelem( xPhys, 36, 1) ;
sK = xi.*reshape( K, 36*NT, 1) ;
NK = fsparse( iK, jK, sK, [NDOF, NDOF]) ;
NK = (NK+NK')/2;
fixedNodes1 = find(p( :, 1) == BDY( 1, 1)) ;
fixedDof1 = 2*fixedNodes1 - 1 ;
fixedNodes2 = find(p(:,1) == BDY(2,1) & p(:,2) == BDY(2,2)) ;
fixedDof2 = 2*fixedNodes2 ;
fixedDof = [fixedDof1;fixedDof2] ;
forceNodes = find(p(:,1)==BDY(1,1) & p(:,2)==BDY(1,2)) ;
AllDof = 1:NDOF ;
freeDofs = setdiff( AllDof, fixedDof) ;
F = sparse( 2*forceNodes, 1, -0.5, 2*length(p), 1) ;
U = zeros(NDOF, 1) ;
U(freeDofs) = NK(freeDofs,freeDofs)\ F(freeDofs) ;
J = F' * U / 2;
dCe = deal(zeros(NT,1));
for i = 1 : NT
    dCe(i) = - dxPhys(i)*U(elemDof(i,:))'*K(:,6*i-5:6*i)*U(elemDof(i,:)) ;
end
end
%% FIND POINTS ON THE CONTOUR
function [c] = ContourPoints(c,d1,d2)
num = 1; col = 1;
while col < size(c,2)
    idx = col+1:col+c(2,col);
    s(num).ck = c(:,idx);
    s(num).sed = norm(s(num).ck(:,1)-s(num).ck(:,end));
    s(num).isopen = s(num).sed>1e-12;
    num = num+1; col = col+c(2,col)+1;
end
c = [];
for k = 1:num-1
    ck = s(k).ck;
    if length(ck)>4
        ndist = vecnorm(diff(ck,1,2),2,1);
        ck(:,find(ndist < d1) +1) = 0.5*(ck(:,ndist < d1)+ck(:,find(ndist < d1) +1));  % REMOVE TOO-CLOSE NODES
        ck(:,ndist < d1) = [];
        if s(k).sed < d1
            ck(:, end) = [];
        end
        if ~isempty(ck)
            if ~s(k).isopen && ~isempty(ck)
                ck = [ck ck(:,1)];
            end
            ndist = vecnorm(diff(ck,1,2),2,1);
            ct = ck; ck = ct(:,1);
            for i = 1:length(ndist)
                if  ndist(i) > d2
                    ck = [ck 0.5*(ct(:,i)+ct(:,(i+1))) ct(:,i+1)]; % INCLUDE ADDITIONAL NODES
                else
                    ck = [ck ct(:,i+1)];
                end
            end
        end
        c = [c; ck(:,1:end-(~s(k).isopen))'];
    end
end
end
%% BODY FITTED MESH GENERATOR
function [p,t,t1,t2,Ve,pmid,K] = GenerateMesh(xn, yn, h, BDY, D, c, dN, Meshdiff)
if isempty(c) == 1
    [x,y] = meshgrid(BDY(1,1):h: BDY(2,1), BDY(1,2):h: BDY(2,2)) ;
    x(2:2:end,:)=x(2:2:end,:)+0.5*h; pi=[x(:),y(:)];
    pi(:,1) = min(BDY(2,1),max(BDY(1,1),pi(:,1))); pi(:,2) = min(BDY(2,2),max(BDY(1,2),pi(:,2)));
    p = [ BDY(2,1) BDY(1,2); BDY(1,1) BDY(2,2); BDY(1,1) BDY(1,2); BDY(2,1) BDY(2,2); BDY(2,1),(BDY(1,2)+BDY(2,2))/2; pi];
    p = unique( p, 'rows', 'stable');
    t = delaunay(p);
    t1 = [] ; t2 = [] ;
else
    [x,y] = meshgrid(BDY(1,1): h: BDY(2,1), BDY(1,2): sqrt(3)/2*h : BDY(2,2)) ;
    x(2:2:end,:)=x(2:2:end,:)+0.5*h; pi=[x(:),y(:)];
    dist = min(pdist2(pi, c), [], 2);
    d = rescale(dist, h, Meshdiff*h);
    r0 = 1./d.^2;
    pfix=[c; BDY(2,1) BDY(1,2); BDY(1,1) BDY(2,2); BDY(1,1) BDY(1,2); BDY(2,1) BDY(2,2); BDY(2,1),(BDY(1,2)+BDY(2,2))/2];
    pfix = unique(pfix,'rows','stable');
    load('randommatrixmc.mat','ranmatrix');   % LOAD SAVED RANDOM MATRIX
    p=[pfix; pi(ranmatrix(1:size(pi,1))<r0./max(r0),:)];  % DELETE NODES USING REJECTION METHOD
    p(:,1) = min(BDY(2,1),max(BDY(1,1),p(:,1))); p(:,2) = min(BDY(2,2),max(BDY(1,2),p(:,2)));
    L1xy = reshape(sqrt(min((xn(:) - c(:,1)').^2 + (yn(:) - c(:,2)').^2, [], 2)),size(xn));
    L1xy = rescale(L1xy, h, Meshdiff*h); % DESIRED EDGE LENGTH L1
    p1 = 0;
    for i = 1:200
        if max(sum((p-p1).^2,2))>0.1*h
            p = unique(p,'rows','stable');
            t = delaunay(p);  % DELAUNAY TRIANGULATION
            edges = unique(sort([t(:,[1,2]);t(:,[1,3]);t(:,[2,3])],2),'rows') ;
            p1 = p;
        end
        L = sqrt(sum((p(edges(:,1),:)-p(edges(:,2),:)).^2,2));
        pm = (p(edges(:,1),:)+p(edges(:,2),:))/2;
        L1 = interp2(xn,yn,L1xy,pm(:,1),pm(:,2),'cubic');  % INTERPOLATE DENSITY INTO EDGE CENTROIDS
        L0 = 1.2*L1*sqrt(sum(L.^2)/sum(L1.^2));
        Fb = max(L0-L,0)./L *[1,1].*(p(edges(:,1),:)-p(edges(:,2),:));
        Fp = full(sparse(edges(:,[1,1,2,2]),ones(size(L1))*[1,2,1,2],[Fb,-Fb],size(p,1),2));
        Fp(1:size(pfix,1),:) = 0 ;
        p = p + 0.2*Fp ;  % MOVE NODE ACCORDING TO VIRTUAL FORCE
        p(:,1) = min(BDY(2,1),max(BDY(1,1),p(:,1))) ;
        p(:,2) = min(BDY(2,2),max(BDY(1,2),p(:,2))) ;
        if max(sum(0.2*Fp,2))<0.05*h, break; end
    end
    x1 = p(t(:,1),1); y1 = p(t(:,1),2);
    x2 = p(t(:,2),1); y2 = p(t(:,2),2);
    x3 = p(t(:,3),1); y3 = p(t(:,3),2);
    detJ = (x1-x3).*(y2-y3)-(x2-x3).*(y1-y3);
    Ve = 0.5 * detJ;
    t(Ve == 0,:) = [];
    pmid = (p(t(:,1),:)+p(t(:,2),:)+p(t(:,3),:))/3;
    dE = interp2(xn,yn,dN,pmid(:,1),pmid(:,2),'cubic');  % INTERPOLATE DENSITY INTO ELEMENT CENTROIDS
    t1 = [t(dE<0.5,:)]; t2 = t(dE>=0.5,:); t = [t1;t2];
end
pmid = (p(t(:,1),:)+p(t(:,2),:)+p(t(:,3),:))/3;
Ve = zeros(length(t),1) ;
for i = 1:length(t)
    J = [p(t(i,1),1)-p(t(i,3),1) p(t(i,1),2)-p(t(i,3),2) ; p(t(i,2),1)-p(t(i,3),1) p(t(i,2),2)-p(t(i,3),2)];
    Ve(i) = 0.5.*det(J);  % ELEMENT VOLUME
    Be = 1/det(J)*[J(2,2) 0 -J(1,2) 0 -J(2,2)+J(1,2) 0; 0 -J(2,1) 0 J(1,1) 0 J(2,1)-J(1,1); -J(2,1) J(2,2) J(1,1) -J(1,2) J(2,1)-J(1,1) -J(2,2)+J(1,2)];
    K(:,6*i-5:6*i) = det(J)/2*Be'*D*Be;
end
end
%% SOLVE Bspline SDF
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
C   = fnval(sp, tt);               % 2 x nSamples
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
function [dDa, dDb, dTdx, dTdy] = gridBsplineDistance2D_sens( ...
    ctrl, knots, p, lelx, lely, D, T, Xproj, Yproj, kkts, opts, pmid)
if nargin < 11 || isempty(opts), opts = struct; end
eps_end = getdef(opts,'eps_end',1e-12);
tiny    = 1e-15;
ctrl = double(ctrl);
[n1, d] = size(ctrl);  assert(d==2,'当前函数为 2D 版本');
n = n1 - 1;
knots = knots(:).';
assert(numel(knots) == (n + p + 2), 'knots 长度必须为 n+p+2');
assert(issorted(knots), 'knots 必须非降');
k = p + 1;
umin = knots(1+p);
umax = knots(end-p);
pmid(:,1) = pmid(:,1) / lelx;
pmid(:,2) = pmid(:,2) / lely;
Ny = length(pmid); Nx = 1;
K  = Ny * Nx;
P  = [pmid(:,1), pmid(:,2)];
Xp  = [Xproj(:), Yproj(:)];
dv       = Xp - P;                                   % K x 2
dlenGeom = max(sqrt(sum(dv.^2,2)), tiny);            % ||Xp-P||
ux       = dv(:,1) ./ dlenGeom;
uy       = dv(:,2) ./ dlenGeom;
uvec = T(:);
maskEnd = (uvec <= umin + eps_end) | (uvec >= umax - eps_end);
srow = ones(K,1);
if ~isempty(kkts) && kkts ~= 1
    srow(maskEnd) = kkts;
end
[u_sorted, order] = sort(uvec);
[u_unique, ~, ic] = unique(u_sorted, 'stable');
u_unique = min(umax, max(umin, u_unique));
tau2 = repelem(u_unique, 2);
C = spcol(knots, k, tau2);
Nu = numel(u_unique);
rows_val = 1:2:(2*Nu);
rows_der = 2:2:(2*Nu);
N_unique   = C(rows_val, :);
N1_unique  = C(rows_der, :);
N_sorted  = N_unique(ic, :);
N1_sorted = N1_unique(ic, :);
Nmat  = zeros(K, n+1);
Nmat1 = zeros(K, n+1);
Nmat(order,  :) = N_sorted;
Nmat1(order, :) = N1_sorted;
dDa = (srow .* ux) .* Nmat;         % (K×1).*(K×(n+1)) => K×(n+1)
dDb = (srow .* uy) .* Nmat;
sp  = spmak(knots, ctrl.');
sp1 = fnder(sp, 1);
X1  = fnval(sp1, uvec).';           % K x 2
if p >= 2
    sp2 = fnder(sp, 2);
    X2  = fnval(sp2, uvec).';       % K x 2
else
    X2  = zeros(K,2);
end
gp = sum(X1.*X1,2) + sum(dv.*X2,2);
gp = sign(gp) .* max(abs(gp), tiny);
num_x = Nmat .* X1(:,1) + Nmat1 .* dv(:,1);   % K x (n+1)
num_y = Nmat .* X1(:,2) + Nmat1 .* dv(:,2);   % K x (n+1)
dTdx = - (num_x ./ gp);                       % K x (n+1)
dTdy = - (num_y ./ gp);
if any(maskEnd)
    dTdx(maskEnd, :) = 0;
    dTdy(maskEnd, :) = 0;
end
end
function val = getdef(s, field, defaultVal)
if isstruct(s) && isfield(s, field) && ~isempty(s.(field))
    val = s.(field);
else
    val = defaultVal;
end
end
function [rt, drdt, Jrt_r, drtdr] = lin_interp_and_jacs(t, tau, r, s)
tau = double(tau(:));
r   = double(r(:));
t   = double(t(:));
K = numel(tau);
assert(all(diff(tau)>0), 'tau 必须严格递增');
t_eval = min(max(t, tau(1)), tau(end));
if abs(s-1) < 1e-12
    order = 3;
    sp  = spapi(order, tau, r.');
else
    sp  = csaps(tau, r.', s);
end
rt  = fnval(sp,  t_eval).';
rt  = rt(:);
spd  = fnder(sp, 1);
drdt = fnval(spd, t_eval).';
if abs(s-1) < 1e-12
    spB = spapi(order, tau, eye(K));
else
    spB = csaps(tau, eye(K), s);
end
Y     = fnval(spB, t_eval);   % K×M
Jrt_r = Y.';                  % M×K
spBd  = fnder(spB, 1);
Yd    = fnval(spBd, t_eval);  % K×M
drtdr = Yd.';                 % M×K
end
function [phis, w] = ks_max_agg(phi, rho)
m = max(phi, [], 2);
Z = phi - m;
S = sum(exp(rho .* Z), 2);
phis = m + (1/rho) * log(S);
w = exp(rho .* Z) ./ S;   % (nele x n_comp), sum_j w = 1
end
function [xmma,ymma,zmma,lam,xsi,eta,mu,zet,s,low,upp] = mmasub(m,n,iter,xval,xmin,xmax,xold1,xold2,f0val,df0dx,fval,dfdx,low,upp,a0,a,c,d)
epsimin = 10^(-7);
raa0 = 0.00001;
move = 0.1;%0.0001;%0.0018;%0.00078125;%0.05
albefa = 0.1;
asyinit = 0.5;%0.5
asyincr = 1.2;
asydecr = 0.7;
eeen = ones(n,1);
eeem = ones(m,1);
zeron = zeros(n,1);
if iter < 2.5
    low = xval - asyinit*(xmax-xmin);
    upp = xval + asyinit*(xmax-xmin);
else
    zzz = (xval-xold1).*(xold1-xold2);
    factor = eeen;
    factor(find(zzz > 0)) = asyincr;
    factor(find(zzz < 0)) = asydecr;
    low = xval - factor.*(xold1 - low);
    upp = xval + factor.*(upp - xold1);
    lowmin = xval - 10*(xmax-xmin);
    lowmax = xval - 0.01*(xmax-xmin);
    uppmin = xval + 0.01*(xmax-xmin);
    uppmax = xval + 10*(xmax-xmin);
    low = max(low,lowmin);
    low = min(low,lowmax);
    upp = min(upp,uppmax);
    upp = max(upp,uppmin);
end
zzz1 = low + albefa*(xval-low);
zzz2 = xval - move*(xmax-xmin);
zzz  = max(zzz1,zzz2);
alfa = max(zzz,xmin);
zzz1 = upp - albefa*(upp-xval);
zzz2 = xval + move*(xmax-xmin);
zzz  = min(zzz1,zzz2);
beta = min(zzz,xmax);
xmami = xmax-xmin;
xmamieps = 0.00001*eeen;
xmami = max(xmami,xmamieps);
xmamiinv = eeen./xmami;
ux1 = upp-xval;
ux2 = ux1.*ux1;
xl1 = xval-low;
xl2 = xl1.*xl1;
uxinv = eeen./ux1;
xlinv = eeen./xl1;
p0 = zeron;
q0 = zeron;
p0 = max(df0dx,0);
q0 = max(-df0dx,0);
pq0 = 0.001*(p0 + q0) + raa0*xmamiinv;
p0 = p0 + pq0;
q0 = q0 + pq0;
p0 = p0.*ux2;
q0 = q0.*xl2;
P = sparse(m,n);
Q = sparse(m,n);
P = max(dfdx,0);
Q = max(-dfdx,0);
PQ = 0.001*(P + Q) + raa0*eeem*xmamiinv';
P = P + PQ;
Q = Q + PQ;
P = P * spdiags(ux2,0,n,n);
Q = Q * spdiags(xl2,0,n,n);
b = P*uxinv + Q*xlinv - fval ;
%%% Solving the subproblem by a primal-dual Newton method
[xmma,ymma,zmma,lam,xsi,eta,mu,zet,s] = subsolv(m,n,epsimin,low,upp,alfa,beta,p0,q0,P,Q,a0,a,b,c,d);
end
function [xmma,ymma,zmma,lamma,xsimma,etamma,mumma,zetmma,smma] = subsolv(m,n,epsimin,low,upp,alfa,beta,p0,q0,P,Q,a0,a,b,c,d)
een = ones(n,1);
eem = ones(m,1);
epsi = 1;
epsvecn = epsi*een;
epsvecm = epsi*eem;
x = 0.5*(alfa+beta);
y = eem;
z = 1;
lam = eem;
xsi = een./(x-alfa);
xsi = max(xsi,een);
eta = een./(beta-x);
eta = max(eta,een);
mu  = max(eem,0.5*c);
zet = 1;
s = eem;
itera = 0;
while epsi > epsimin
    epsvecn = epsi*een;
    epsvecm = epsi*eem;
    ux1 = upp-x;
    xl1 = x-low;
    ux2 = ux1.*ux1;
    xl2 = xl1.*xl1;
    uxinv1 = een./ux1;
    xlinv1 = een./xl1;
    plam = p0 + P'*lam ;
    qlam = q0 + Q'*lam ;
    gvec = P*uxinv1 + Q*xlinv1;
    dpsidx = plam./ux2 - qlam./xl2 ;
    rex = dpsidx - xsi + eta;
    rey = c + d.*y - mu - lam;
    rez = a0 - zet - a'*lam;
    relam = gvec - a*z - y + s - b;
    rexsi = xsi.*(x-alfa) - epsvecn;
    reeta = eta.*(beta-x) - epsvecn;
    remu = mu.*y - epsvecm;
    rezet = zet*z - epsi;
    res = lam.*s - epsvecm;
    residu1 = [rex' rey' rez]';
    residu2 = [relam' rexsi' reeta' remu' rezet res']';
    residu = [residu1' residu2']';
    residunorm = sqrt(residu'*residu);
    residumax = max(abs(residu));
    ittt = 0;
    while residumax > 0.9*epsi & ittt < 200
        ittt=ittt + 1;
        itera=itera + 1;
        ux1 = upp-x;
        xl1 = x-low;
        ux2 = ux1.*ux1;
        xl2 = xl1.*xl1;
        ux3 = ux1.*ux2;
        xl3 = xl1.*xl2;
        uxinv1 = een./ux1;
        xlinv1 = een./xl1;
        uxinv2 = een./ux2;
        xlinv2 = een./xl2;
        plam = p0 + P'*lam ;
        qlam = q0 + Q'*lam ;
        gvec = P*uxinv1 + Q*xlinv1;
        GG = P*spdiags(uxinv2,0,n,n) - Q*spdiags(xlinv2,0,n,n);
        dpsidx = plam./ux2 - qlam./xl2 ;
        delx = dpsidx - epsvecn./(x-alfa) + epsvecn./(beta-x);
        dely = c + d.*y - lam - epsvecm./y;
        delz = a0 - a'*lam - epsi/z;
        dellam = gvec - a*z - y - b + epsvecm./lam;
        diagx = plam./ux3 + qlam./xl3;
        diagx = 2*diagx + xsi./(x-alfa) + eta./(beta-x);
        diagxinv = een./diagx;
        diagy = d + mu./y;
        diagyinv = eem./diagy;
        diaglam = s./lam;
        diaglamyi = diaglam+diagyinv;
        if m < n
            blam = dellam + dely./diagy - GG*(delx./diagx);
            bb = [blam' delz]';
            Alam = spdiags(diaglamyi,0,m,m) + GG*spdiags(diagxinv,0,n,n)*GG';
            AA = [Alam     a
                a'    -zet/z ];
            solut = AA\bb;
            dlam = solut(1:m);
            dz = solut(m+1);
            dx = -delx./diagx - (GG'*dlam)./diagx;
        else
            diaglamyiinv = eem./diaglamyi;
            dellamyi = dellam + dely./diagy;
            Axx = spdiags(diagx,0,n,n) + GG'*spdiags(diaglamyiinv,0,m,m)*GG;
            azz = zet/z + a'*(a./diaglamyi);
            axz = -GG'*(a./diaglamyi);
            bx = delx + GG'*(dellamyi./diaglamyi);
            bz  = delz - a'*(dellamyi./diaglamyi);
            AA = [Axx   axz
                axz'  azz ];
            bb = [-bx' -bz]';
            solut = AA\bb;
            dx  = solut(1:n);
            dz = solut(n+1);
            dlam = (GG*dx)./diaglamyi - dz*(a./diaglamyi) + dellamyi./diaglamyi;
        end
        dy = -dely./diagy + dlam./diagy;
        dxsi = -xsi + epsvecn./(x-alfa) - (xsi.*dx)./(x-alfa);
        deta = -eta + epsvecn./(beta-x) + (eta.*dx)./(beta-x);
        dmu  = -mu + epsvecm./y - (mu.*dy)./y;
        dzet = -zet + epsi/z - zet*dz/z;
        ds   = -s + epsvecm./lam - (s.*dlam)./lam;
        xx  = [ y'  z  lam'  xsi'  eta'  mu'  zet  s']';
        dxx = [dy' dz dlam' dxsi' deta' dmu' dzet ds']';
        stepxx = -1.01*dxx./xx;
        stmxx  = max(stepxx);
        stepalfa = -1.01*dx./(x-alfa);
        stmalfa = max(stepalfa);
        stepbeta = 1.01*dx./(beta-x);
        stmbeta = max(stepbeta);
        stmalbe  = max(stmalfa,stmbeta);
        stmalbexx = max(stmalbe,stmxx);
        stminv = max(stmalbexx,1);
        steg = 1/stminv;
        xold   =   x;
        yold   =   y;
        zold   =   z;
        lamold =  lam;
        xsiold =  xsi;
        etaold =  eta;
        muold  =  mu;
        zetold =  zet;
        sold   =   s;
        itto = 0;
        resinew = 2*residunorm;
        while resinew > residunorm & itto < 50
            itto = itto+1;
            x   =   xold + steg*dx;
            y   =   yold + steg*dy;
            z   =   zold + steg*dz;
            lam = lamold + steg*dlam;
            xsi = xsiold + steg*dxsi;
            eta = etaold + steg*deta;
            mu  = muold  + steg*dmu;
            zet = zetold + steg*dzet;
            s   =   sold + steg*ds;
            ux1 = upp-x;
            xl1 = x-low;
            ux2 = ux1.*ux1;
            xl2 = xl1.*xl1;
            uxinv1 = een./ux1;
            xlinv1 = een./xl1;
            plam = p0 + P'*lam ;
            qlam = q0 + Q'*lam ;
            gvec = P*uxinv1 + Q*xlinv1;
            dpsidx = plam./ux2 - qlam./xl2 ;
            rex = dpsidx - xsi + eta;
            rey = c + d.*y - mu - lam;
            rez = a0 - zet - a'*lam;
            relam = gvec - a*z - y + s - b;
            rexsi = xsi.*(x-alfa) - epsvecn;
            reeta = eta.*(beta-x) - epsvecn;
            remu = mu.*y - epsvecm;
            rezet = zet*z - epsi;
            res = lam.*s - epsvecm;
            residu1 = [rex' rey' rez]';
            residu2 = [relam' rexsi' reeta' remu' rezet res']';
            residu = [residu1' residu2']';
            resinew = sqrt(residu'*residu);
            steg = steg/2;
        end
        residunorm=resinew;
        residumax = max(abs(residu));
        steg = 2*steg;
    end
    if ittt > 198
    end
    epsi = 0.1*epsi;
end
xmma   =   x;
ymma   =   y;
zmma   =   z;
lamma =  lam;
xsimma =  xsi;
etamma =  eta;
mumma  =  mu;
zetmma =  zet;
smma   =   s;
end
function [kappa_abs, dkabs_dcx, dkabs_dcy, uvec, Xs, Ys, kappa] = ...
    bspline_curvature(cx, cy, knots, p, opts)
if nargin < 5, opts = struct; end
if ~isfield(opts, 'nSamples') || isempty(opts.nSamples)
    nSamples = 80;
else
    nSamples = opts.nSamples;
end
if ~isfield(opts, 'eps_abs') || isempty(opts.eps_abs)
    eps_abs = 1e-6;
else
    eps_abs = opts.eps_abs;
end
cx = cx(:);  cy = cy(:);
n_p = numel(cx);
assert(numel(cy) == n_p, 'cx, cy 长度必须一致');
knots = knots(:).';
k     = p + 1;
umin = knots(1+p);
umax = knots(end-p);
uvec = linspace(umin, umax, nSamples).';
uvec = min(umax, max(umin, uvec));   % clamp
K    = numel(uvec);
tau3 = repelem(uvec, 3);   % u1,u1,u1, u2,u2,u2, ...
C    = spcol(knots, k, tau3);   % (3K x n_p)
rows0 = 1:3:(3*K);
rows1 = 2:3:(3*K);
rows2 = 3:3:(3*K);
N0 = C(rows0, :);    % N(u)
N1 = C(rows1, :);    % N'(u)
N2 = C(rows2, :);    % N''(u)
Xs  = N0 * cx;    % K x 1
Ys  = N0 * cy;
Xp  = N1 * cx;
Yp  = N1 * cy;
Xpp = N2 * cx;
Ypp = N2 * cy;
tiny   = 1e-14;
s      = max(Xp.^2 + Yp.^2, tiny);
sqrt_s = sqrt(s);
denom  = s .* sqrt_s;                % s^(3/2)
num    = Xp .* Ypp - Yp .* Xpp;
kappa  = num ./ denom;               % K x 1
dnum_dcx = diag(Ypp) * N1 - diag(Yp)  * N2;   % K x n_p
dnum_dcy = diag(Xp)  * N2 - diag(Xpp) * N1;   % K x n_p
ds_dcx = 2 * diag(Xp) * N1;                   % K x n_p
ds_dcy = 2 * diag(Yp) * N1;
dden_ds  = (3/2) * sqrt_s;                    % K x 1
dden_dcx = diag(dden_ds) * ds_dcx;            % K x n_p
dden_dcy = diag(dden_ds) * ds_dcy;
Den   = repmat(denom, 1, n_p);                % K x n_p
Den2  = Den.^2;
Num   = repmat(num,   1, n_p);
dkappa_dcx = (dnum_dcx .* Den - dden_dcx .* Num) ./ Den2;   % K x n_p
dkappa_dcy = (dnum_dcy .* Den - dden_dcy .* Num) ./ Den2;
kappa2    = kappa.^2;
kappa_abs = sqrt(kappa2 + eps_abs^2);     % K x 1
scale     = kappa ./ kappa_abs;           % K x 1
S         = repmat(scale,1,n_p);          % K x n_p
dkabs_dcx = S .* dkappa_dcx;              % K x n_p
dkabs_dcy = S .* dkappa_dcy;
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

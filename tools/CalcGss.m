function varargout = CalcGss(fn,varargin)
% Rearranged code from make_stressG_ss.m.
  [varargout{1:nargout}] = feval(fn,varargin{:});

function Make(pm,nhe,nve,rerr,savefn)
  g = CalcGss('Init',pm,nhe,nve);
  CalcGss('Compress',g,rerr,savefn);
  
function g = Init(pm,nhe,nve)
  pm(:,1:3)=1000*pm(:,1:3);
  pm(:,6:7)=1000*pm(:,6:7);
  
  %calculate patch centers
  strike=90-pm(:,5);
  centerx=pm(:,6)-.5*pm(:,2).*cos(pm(:,4)*pi/180).*cos(strike*pi/180);
  centery=pm(:,7)+.5*pm(:,2).*cos(pm(:,4)*pi/180).*sin(strike*pi/180);
  centerz=pm(:,3)-.5*pm(:,2).*sin(pm(:,4)*pi/180);
  g.Xcenter=[centerx';centery';-centerz'];
  
  %calculate patch normals
  g.strikevec=[cos(strike*pi/180) sin(strike*pi/180) zeros(size(strike))];
  dipvec=[pm(:,6) pm(:,7) -pm(:,3)]-[centerx centery -centerz];
  vecnorm=sqrt(dipvec(:,1).^2+dipvec(:,2).^2+dipvec(:,3).^2);
  vecnorm=repmat(vecnorm,1,3);
  dipvec=dipvec./vecnorm;
  g.normal=cross(g.strikevec,dipvec,2);
  
  g.pm = pm;
  g.mu = 3e10;
  g.dipvec = [pm(:,6) pm(:,7) -pm(:,3)]-[centerx centery -centerz];
  g.nhe = nhe;
  g.nve = nve;

function GssT1 = Fn(g,rs,cs)
  GssT1 = zeros(length(rs),length(cs));
  for(i = 1:length(cs))
    k = cs(i);
    
    mss=[g.pm(k,:) 1 0 0]';
    [U,D,Sss,flag]=disloc3d(mss,g.Xcenter(:,rs),g.mu,.25);
    
    normal = g.normal(rs,:);
    T1ss=Sss(1,:)'.*normal(:,1) + Sss(2,:)'.*normal(:,2) + Sss(3,:)'.*normal(:,3);
    T2ss=Sss(2,:)'.*normal(:,1) + Sss(4,:)'.*normal(:,2) + Sss(5,:)'.*normal(:,3);
    T3ss=Sss(3,:)'.*normal(:,1) + Sss(5,:)'.*normal(:,2) + Sss(6,:)'.*normal(:,3);
    
    %component along strikevec
    strikevec = g.strikevec(rs,:);
    GssTsv=T1ss.*strikevec(:,1)+T2ss.*strikevec(:,2)+T3ss.*strikevec(:,3);
    %component along dipvec
    % dipvec = g.dipvec(rs,:);
    % GssTdv=T1ss.*dipvec(:,1)+T2ss.*dipvec(:,2)+T3ss.*dipvec(:,3);
    
    GssT1(:,i) = GssTsv;
  end
  GssT1 = -GssT1; % negative indicated in setup_SanSimeon_perturb.m
  
function bs = Compress(g,rerr,savefn)
  % g.pm is arranged so that each column goes from shallow to deep. Get cell
  % boundaries in horizontal (slow stride) and vertical (fast stride)
  % directions:
  %   cell centers
  vs = sum(uvec(g.dipvec(1:g.nve,:)').*g.Xcenter(:,1:g.nve));
  hs = sum(uvec(g.strikevec(1:g.nve:end,:)').*g.Xcenter(:,1:g.nve:end));

  G = @(rs,cs)Fn(g,rs,cs);
  if (false) % hmmvp0.0
    %   cell boundaries
    dv = vs(2) - vs(1);
    vs = [vs-dv/2 vs(end)+dv/2];
    dh = hs(2) - hs(1);
    hs = [hs-dh/2 hs(end)+dh/2];

    % Spatial decomposition
    ddr = 0.5;
    encourage_squares = 1;
    r_le_c = 1;
    bs = hmrl2d_hd(hs,vs,ddr,encourage_squares,r_le_c);
    hm('Compress',bs,G,rerr,savefn,'method','both','mtype','fro');
  else % hmmvp0.12
    [X Y] = ndgrid(vs,hs);
    n = length(X(:));
    X = [X(:) Y(:) zeros(n,1)]';
    [bs p q] = hmcc_hd(X,X);

    t = tic();
    n = length(p);
    eBfro = hm('EstBfroLowBndCols',G,p,q,1:n,1:n);
    savefn_tmp = [savefn '.tmp'];
    hm('Compress',bs,p,q,G,1e-5*rerr,savefn_tmp,'Bfro',eBfro);
    et = toc(t);
    [id hnnz] = hm_mvp('init',savefn_tmp);
    in = hm('HmatInfo',savefn_tmp);
    cf = in.m*in.n/hnnz;
    Bfro = sqrt(hm_mvp('fronorm2',id));
    [ce re] = hm('CondEstFro',id,struct('reltol',0.05));
    hm_mvp('cleanup',id);
    fprintf(1,'et: %1.1f  cf: %1.1f  ||B||_F: %1.1e %1.1e  ce: %1.1e\n',...
	    et,cf,eBfro,Bfro,ce);
    
    if (false)
      t = tic();
      hm('Compress',bs,p,q,G,rerr,savefn,...
	 'old_hmat_fn',savefn_tmp,'tol_method','BinvFro','BinvFro',ce/Bfro);
      [id hnnz] = hm_mvp('init',savefn);
      hm_mvp('cleanup',id);
      cf = in.m*in.n/hnnz;
      fprintf(1,'et: %1.1f  cf: %1.1f\n',toc(t),cf);
    else
      system(sprintf('mv %s %s',savefn_tmp,savefn));
    end
  end
  
function v = uvec(v)
  v = v./repmat(sqrt(sum(v.^2)),size(v,1),1);

function app = writeapp(app,filename,endian)

checkconformalinterface(app);

appname = 0;
if isfield(app, 'physicsparamwarmstart') == 0, app.physicsparamwarmstart = 0; end
if isfield(app, 'builtinmodelID') == 0, app.builtinmodelID = 0; end
if isfield(app, 'frontendgenerated') == 0, app.frontendgenerated = 1; end
if isfield(app, 'uniformrefinementlevel') == 0, app.uniformrefinementlevel = 0; end
if isfield(app, 'stgchem') == 0, app.stgchem = 0; end
if isfield(app, 'NewtonGMRESfirst') == 0, app.NewtonGMRESfirst = 0; end
if isfield(app, 'NewtonGMRESgrowth') == 0, app.NewtonGMRESgrowth = 0; end
% [nonmatching] Fixed zero-based problem slot 34 (the 35th value): 0 conformal, 1 non-matching.
if isfield(app, 'interfacetype') == 0 || isempty(app.interfacetype), app.interfacetype = 0; end
if ~isnumeric(app.interfacetype) || ~isscalar(app.interfacetype) || ~isreal(app.interfacetype) || ...
        ~any(app.interfacetype == [0 1])
    error('interfacetype must be the integer 0 (conformal) or 1 (non-matching).');
end
if isfield(app, 'ibs') == 0 || isempty(app.ibs), app.ibs = 0; end
if isfield(app, 'saveSolBouLoc') == 0 || isempty(app.saveSolBouLoc), app.saveSolBouLoc = 0; end
if isfield(app, 'nsurfq') == 0, app.nsurfq = 0; end
if ~isscalar(app.saveSolBouLoc) || ~any(app.saveSolBouLoc == [0 1])
    error('saveSolBouLoc must be 0 (face nodes) or 1 (face Gauss points).');
end
% ibs may be a scalar or a vector of boundaries. The problem row keeps only the
% first entry (a vector there would shift every later slot); the full list goes
% into the trailing bououtparam = [saveSolBouLoc, ibs_1, ..., ibs_k] vector.
ibslist = app.ibs(:);
ibslist = ibslist(ibslist > 0);
if isempty(ibslist), ibs1 = 0; else, ibs1 = ibslist(1); end
bououtparam = [app.saveSolBouLoc; ibslist];
%app.stgNmode = size(app.stgdata,1);
app.flag   = [app.tdep app.wave app.linearproblem app.debugmode app.matvecorder app.GMRESortho...  
              app.preconditioner app.precMatrixType app.NLMatrixType app.runmode app.tdfunc app.sourcefunc ...
              app.modelnumber app.extFhat app.extUhat app.extStab app.subproblem app.saveParaview ...
              app.physicsparamwarmstart app.builtinmodelID app.frontendgenerated app.flag];
app.problem  = [app.hybrid appname app.temporalscheme app.torder app.nstage app.convStabMethod...
               app.diffStabMethod app.rotatingFrame app.viscosityModel app.SGSmodel app.ALE app.AV...
               app.linearsolver app.NLiter app.linearsolveriter app.GMRESrestart app.RBdim ...
               app.saveSolFreq app.saveSolOpt app.timestepOffset app.stgNmode app.saveSolBouFreq ibs1 ...
               app.dae_steps app.saveResNorm app.AVsmoothingIter app.frozenAVflag app.ppdegree ...
               app.coupledinterface app.coupledcondition app.coupledboundarycondition app.AVdistfunction ...
               app.stgchem app.uniformrefinementlevel app.interfacetype app.problem];
app.factor = [app.time app.dae_alpha app.dae_beta app.dae_gamma app.dae_epsilon app.factor];           
% Optional Newton GMRES schedule: a marked trailer [first, growth, -9876543] after any
% user extras, written only when configured (backend/Solution/newton_gmres_cap.hpp).
ngtrailer = [];
if app.NewtonGMRESfirst ~= 0 || app.NewtonGMRESgrowth ~= 0
    ngtrailer = [app.NewtonGMRESfirst app.NewtonGMRESgrowth -9876543];
end
app.solversparam = [app.NLtol app.linearsolvertol app.matvectol app.NLparam app.solversparam(:)' ngtrailer];

ndims = zeros(40,1);
ndims(1) = app.mpiprocs;  % number of processors
ndims(2) = app.nd;
ndims(3) = 0;
ndims(4) = 0;
ndims(5) = 0;
ndims(6) = app.nc;
ndims(7) = app.ncu;
ndims(8) = app.ncq;
ndims(9) = app.ncp;
ndims(10) = app.nco;
ndims(11) = app.nch;
ndims(12) = app.ncx;
ndims(13) = app.nce;
ndims(14) = app.ncw;
ndims(15) = app.nsca; 
ndims(16) = app.nvec; 
ndims(17) = app.nten;
ndims(18) = app.nbqoi; 
ndims(19) = app.nvqoi;
ndims(20) = app.ncm;
ndims(21) = app.nsurfq; % SurfaceQuantities components
if ~isfield(app,'compositehdg'), app.compositehdg = 0; end
if ~isfield(app,'compositebatchsize'), app.compositebatchsize = 1024; end
assert((isnumeric(app.compositehdg) || islogical(app.compositehdg)) && isreal(app.compositehdg) && isscalar(app.compositehdg) && any(app.compositehdg == [0 1]), 'pde.compositehdg must be 0 or 1');
assert(isnumeric(app.compositebatchsize) && isreal(app.compositebatchsize) && isscalar(app.compositebatchsize) && isfinite(app.compositebatchsize) && app.compositebatchsize >= 1 && app.compositebatchsize <= 2147483647 && fix(app.compositebatchsize) == app.compositebatchsize, 'pde.compositebatchsize must be a positive integer within int32 range');
ndims(24) = app.compositehdg;
ndims(25) = app.compositebatchsize;
if ~isfield(app,'compositebc'), app.compositebc = []; end
bc = app.compositebc;
assert(isnumeric(bc) && isreal(bc) && (isempty(bc) || isvector(bc)) && all(isfinite(bc(:))) && all(bc(:) >= 1 & bc(:) <= 2147483647 & fix(bc(:)) == bc(:)), 'pde.compositebc must be a positive int32 code or vector; use [] for none');
bc = unique(double(bc(:)));
ndims(26) = numel(bc);
ndims = [ndims; bc];

% if app.nco ~= size(app.vindx,1)
%     error("app.nco mus be equal to size(app.vindx,1)");
% end

if ~isfield(app, 'AVcontinuationIter'), app.AVcontinuationIter = 0; end
if ~isfield(app, 'AVcontinuationLogScale'), app.AVcontinuationLogScale = 1.0; end
if ~isfield(app, 'AVcoeffStart'), app.AVcoeffStart = 0.0; end
if ~isfield(app, 'AVcoeffEnd'), app.AVcoeffEnd = 0.0; end

if ~isfield(app, 'avparam1') || isempty(app.avparam1)
  if app.AVcontinuationIter >= 2
    t = linspace(0.0, 1.0, app.AVcontinuationIter)';
    alpha = app.AVcontinuationLogScale;
    if ~all(isfinite([alpha app.AVcoeffStart app.AVcoeffEnd]))
      error('AV continuation parameters must be finite.');
    end
    if abs(alpha) <= 1.0e-14
      g1 = 1.0 - t;
      g2 = t;
    else
      den = expm1(alpha);
      g1 = expm1(alpha*(1.0-t))/den;
      g2 = expm1(alpha*t)/den;
    end
    app.avparam1 = app.AVcoeffStart*g1;
    app.avparam2 = app.AVcoeffEnd*g2;
    app.avparam1([1 end]) = [app.AVcoeffStart; 0.0];
    app.avparam2([1 end]) = [0.0; app.AVcoeffEnd];
  end
end

if numel(app.avparam1) ~= numel(app.avparam2)
  error('avparam1 and avparam2 must have the same length.');
end

avparam = [app.avparam1(:) app.avparam2(:)]';
avparam = avparam(:);
if isfield(app, 'wmModelIDs') == 0, app.wmModelIDs = []; end
if isfield(app, 'wmBoundaries') == 0, app.wmBoundaries = []; end
if isfield(app, 'wmDistances') == 0, app.wmDistances = []; end
if isfield(app, 'AVsmoothingMethod') == 0, app.AVsmoothingMethod = 0; end
if isfield(app, 'AVHelmholtzCoeff') == 0, app.AVHelmholtzCoeff = 1.0; end
avfilterparam = [app.AVsmoothingMethod; app.AVHelmholtzCoeff];
meshadaptdefaults = { ...
  'meshadaptenabled', 0; 'meshadaptfield', 1; 'meshadaptavcomponent', 1; ...
  'meshadaptsmoothingpasses', 30; 'meshadaptiterations', 1; 'meshadaptalpha', 0.25; ...
  'meshadaptqmin', 0.2; 'meshadaptqmax', 0.8; 'meshadaptHelmholtzCoeff', 0.02; ...
  'meshadapttargetexponent', 2.0; 'meshadaptpoissonratio', 0.2; ...
  'meshadaptyoungmodulus', 1.0; 'meshadaptminimumyoungmodulus', 1.0e-3; ...
  'meshadaptshearscale', 1.0; 'meshadaptvolumetricscale', 1.0; ...
  'meshadaptforcescale', 1.0; 'meshadaptdamping', 1.0; ...
  'meshadaptminimumjacobianratio', 1.0e-8; 'meshadaptHelmholtzTau', 2.0; ...
  'meshadaptelasticitytau', 1.0e3};
for i = 1:size(meshadaptdefaults,1)
  if ~isfield(app, meshadaptdefaults{i,1}), app.(meshadaptdefaults{i,1}) = meshadaptdefaults{i,2}; end
end
if ~isfield(app, 'meshadaptboundaryconditions'), app.meshadaptboundaryconditions = []; end
if ~isfield(app, 'distanceboundaryconditions'), app.distanceboundaryconditions = []; end
meshadaptparam = [app.meshadaptenabled; app.meshadaptfield; app.meshadaptavcomponent; ...
  app.meshadaptsmoothingpasses; app.meshadaptiterations; app.meshadaptalpha; ...
  app.meshadaptqmin; app.meshadaptqmax; app.meshadaptHelmholtzCoeff; ...
  app.meshadapttargetexponent; app.meshadaptpoissonratio; app.meshadaptyoungmodulus; ...
  app.meshadaptminimumyoungmodulus; app.meshadaptshearscale; app.meshadaptvolumetricscale; ...
  app.meshadaptforcescale; app.meshadaptdamping; app.meshadaptminimumjacobianratio; ...
  app.meshadaptHelmholtzTau; app.meshadaptelasticitytau];

nsize = zeros(30,1);
nsize(1) = length(ndims(:));
nsize(2) = length(app.flag(:));  % length of flag
nsize(3) = length(app.problem(:)); % length of physics
nsize(4) = length(app.externalparam(:)); 
nsize(5) = length(app.dt(:)); % number of time steps
nsize(6) = length(app.factor(:)); % length of factor
nsize(7) = length(app.physicsparam(:)); % number of physical parameters
nsize(8) = length(app.solversparam(:)); % number of solver parameters
nsize(9) = length(app.tau(:)); % number of solver parameters
nsize(10) = length(app.stgdata(:)); 
nsize(11) = length(app.stgparam(:));
nsize(12) = length(app.stgib(:));
nsize(13) = length(app.vindx(:));
nsize(14) = length(app.dae_dt(:));
nsize(15) = length(app.interfacefluxmap(:));
nsize(16) = length(avparam(:));
nsize(17) = length(app.wmModelIDs(:));
nsize(18) = length(app.wmBoundaries(:));
nsize(19) = length(app.wmDistances(:));
nsize(20) = length(avfilterparam(:));
nsize(21) = length(meshadaptparam(:));
nsize(22) = length(app.meshadaptboundaryconditions(:));
nsize(23) = length(app.distanceboundaryconditions(:));
nsize(24) = length(bououtparam(:)); % [saveSolBouLoc, ibs_1, ..., ibs_k]
interactiontable = [];
if isfield(app,'interactiontable'), interactiontable = app.interactiontable(:); end
if any(interactiontable ~= fix(interactiontable)) || any(interactiontable < 0) || any(interactiontable >= 2^31)
    error('app.interactiontable must contain nonnegative 32-bit integers.');
end
nsize(25) = length(interactiontable);

app.nsize = nsize;
app.ndims = ndims;
disp('Writing app into file...'); 
fileID = fopen(filename,'w');
fwrite(fileID,length(app.nsize(:)),'double',endian);
fwrite(fileID,app.nsize(:),'double',endian);
fwrite(fileID,app.ndims(:),'double',endian);
fwrite(fileID,app.flag(:),'double',endian);
fwrite(fileID,app.problem(:),'double',endian);
fwrite(fileID,app.externalparam(:),'double',endian);
fwrite(fileID,app.dt(:),'double',endian);
fwrite(fileID,app.factor(:),'double',endian);
fwrite(fileID,app.physicsparam(:),'double',endian);
fwrite(fileID,app.solversparam(:),'double',endian);
fwrite(fileID,app.tau(:),'double',endian);
fwrite(fileID,app.stgdata(:),'double',endian);
fwrite(fileID,app.stgparam(:),'double',endian);
fwrite(fileID,app.stgib(:),'double',endian);
if (~isempty(app.vindx(:)))    
    fwrite(fileID,app.vindx(:)-1,'double',endian);
end
fwrite(fileID,app.dae_dt(:),'double',endian);
if (~isempty(app.interfacefluxmap(:)))    
    fwrite(fileID,app.interfacefluxmap(:)-1,'double',endian);
end
if (~isempty(avparam(:)))    
  fwrite(fileID,avparam(:),'double',endian);
end
if (~isempty(app.wmModelIDs(:)))
  fwrite(fileID,app.wmModelIDs(:),'double',endian);
end
if (~isempty(app.wmBoundaries(:)))
  fwrite(fileID,app.wmBoundaries(:),'double',endian);
end
if (~isempty(app.wmDistances(:)))
  fwrite(fileID,app.wmDistances(:),'double',endian);
end
fwrite(fileID,avfilterparam(:),'double',endian);
fwrite(fileID,meshadaptparam(:),'double',endian);
fwrite(fileID,app.meshadaptboundaryconditions(:),'double',endian);
fwrite(fileID,app.distanceboundaryconditions(:),'double',endian);
fwrite(fileID,bououtparam(:),'double',endian);
fwrite(fileID,interactiontable,'double',endian);
fclose(fileID);

% [1 30 40 17 32 2 1 5 4 1]

# Normalize pde.ibs (scalar or vector of boundary indices) to a Vector{Int}.
function ibslist(ibs)
    v = Int[];
    for b in (ibs isa Number ? [ibs] : vec(collect(ibs)))
        if b != round(b)
            error("pde.ibs must contain integer boundary indices.");
        end
        push!(v, Int(round(b)));
    end
    return v;
end

function writeapp(app,filename)
checkconformalinterface(app);

appname = 0;
if !isdefined(app, :frontendgenerated)
    app.frontendgenerated = 1;
end
app.flag = [app.tdep app.wave app.linearproblem app.debugmode app.matvecorder app.GMRESortho app.preconditioner app.precMatrixType app.NLMatrixType app.runmode app.tdfunc app.source app.modelnumber app.extFhat app.extUhat app.extStab app.subproblem app.saveParaview app.physicsparamwarmstart app.builtinmodelID app.frontendgenerated app.flag];
# problem[0..27], coupling slots problem[28..31], STG chemistry at problem[32],
# then uniform refinement at problem[33] and interfacetype at problem[34].
# Keep these fixed slots aligned with the Matlab/Python and C++ preprocessors.
# pde.ibs may be a vector of boundaries: problem[22] keeps only the first entry
# (0 if none) so the fixed slots never shift; the full list goes to bououtparam.
ibsv = ibslist(app.ibs);
ibs1 = isempty(ibsv) ? 0 : ibsv[1];
if !(app.saveSolBouLoc in (0, 1))
    error("pde.saveSolBouLoc must be 0 (face nodes) or 1 (face Gauss points).");
end
if !isdefined(app, :nsurfq)
    app.nsurfq = 0;
end
bououtparam = [app.saveSolBouLoc; ibsv[ibsv .> 0]];
# [nonmatching] interfacetype is the fixed zero-based problem slot 34: 0 conformal, 1 non-matching.
if !(app.interfacetype in (0, 1))
    error("interfacetype must be the integer 0 (conformal) or 1 (non-matching).");
end
app.problem = [app.hybrid appname app.temporalscheme app.torder app.nstage app.convStabMethod app.diffStabMethod app.rotatingFrame app.viscosityModel app.SGSmodel app.ALE app.AV app.linearsolver app.NLiter app.linearsolveriter app.GMRESrestart app.RBdim app.saveSolFreq app.saveSolOpt app.timestepOffset app.stgNmode app.saveSolBouFreq ibs1 app.dae_steps app.saveResNorm app.AVsmoothingInter app.frozenAVflag app.ppdegree app.coupledinterface app.coupledcondition app.coupledboundarycondition app.AVdistfunction app.stgchem app.uniformrefinementlevel app.interfacetype app.problem];
app.factor = [app.time app.dae_alpha app.dae_beta app.dae_gamma app.dae_epsilon app.factor];
# Optional Newton GMRES schedule: a marked trailer [first, growth, -9876543] after any
# user extras, written only when configured (backend/Solution/newton_gmres_cap.hpp).
ngfirst = isdefined(app, :NewtonGMRESfirst) ? app.NewtonGMRESfirst : 0;
nggrowth = isdefined(app, :NewtonGMRESgrowth) ? app.NewtonGMRESgrowth : 0.0;
ngtrailer = (ngfirst != 0 || nggrowth != 0) ? [ngfirst nggrowth -9876543.0] : zeros(1, 0);
app.solversparam = [app.NLtol app.linearsolvertol app.matvectol app.NLparam reshape(app.solversparam, 1, :) ngtrailer];

ndims = zeros(40,1);
ndims[1] = app.mpiprocs;  # number of processors
ndims[2] = app.nd;
ndims[3] = 0;
ndims[4] = 0;
ndims[5] = 0;
ndims[6] = app.nc;
ndims[7] = app.ncu;
ndims[8] = app.ncq;
ndims[9] = app.ncp;
ndims[10] = app.nco;
ndims[11] = app.nch;
ndims[12] = app.ncx;
ndims[13] = app.nce;
ndims[14] = app.ncw;
ndims[15] = app.nsca;
ndims[16] = app.nvec;
ndims[17] = app.nten;
ndims[18] = app.nbqoi;
ndims[19] = app.nvqoi;
ndims[20] = app.ncm;
ndims[21] = app.nsurfq;  # SurfaceQuantities components
app.compositehdg in (0, 1) || error("compositehdg must be 0 or 1")
1 <= app.compositebatchsize <= 2147483647 || error("compositebatchsize must be a positive Int32")
ndims[24] = app.compositehdg;
ndims[25] = app.compositebatchsize;
bc = app.compositebc isa Real ? [app.compositebc] : app.compositebc
all(x -> !(x isa Bool) && isfinite(x) && 1 <= x <= 2147483647 && isinteger(x), bc) ||
    error("compositebc must be a positive Int32 code or vector; use [] for none")
bc = sort(unique(Float64.(bc)))
ndims[26] = length(bc)
ndims = vcat(ndims, bc)

# Preserve explicitly supplied schedules, matching MATLAB. This also permits
# bitwise-identical schedules across math-library implementations.
if app.AVcontinuationIter >= 2 && isempty(app.avparam1)
    t = collect(range(0.0, 1.0, length=app.AVcontinuationIter));
    alpha = app.AVcontinuationLogScale;
    if !all(isfinite.([alpha, app.AVcoeffStart, app.AVcoeffEnd]))
        error("AV continuation parameters must be finite.");
    end
    if abs(alpha) <= 1.0e-14
        g1 = 1.0 .- t;
        g2 = t;
    else
        denominator = expm1(alpha);
        g1 = expm1.(alpha .* (1.0 .- t)) ./ denominator;
        g2 = expm1.(alpha .* t) ./ denominator;
    end
    app.avparam1 = app.AVcoeffStart .* g1;
    app.avparam2 = app.AVcoeffEnd .* g2;
    app.avparam1[1] = app.AVcoeffStart;
    app.avparam1[end] = 0.0;
    app.avparam2[1] = 0.0;
    app.avparam2[end] = app.AVcoeffEnd;
end
if length(app.avparam1) != length(app.avparam2)
    error("avparam1 and avparam2 must have the same length.");
end
avparam = zeros(2*length(app.avparam1));
avparam[1:2:end] = app.avparam1[:];
avparam[2:2:end] = app.avparam2[:];
avfilterparam = [app.AVsmoothingMethod; app.AVHelmholtzCoeff];
meshadaptparam = [app.meshadaptenabled; app.meshadaptfield; app.meshadaptavcomponent;
    app.meshadaptsmoothingpasses; app.meshadaptiterations; app.meshadaptalpha;
    app.meshadaptqmin; app.meshadaptqmax; app.meshadaptHelmholtzCoeff;
    app.meshadapttargetexponent; app.meshadaptpoissonratio; app.meshadaptyoungmodulus;
    app.meshadaptminimumyoungmodulus; app.meshadaptshearscale; app.meshadaptvolumetricscale;
    app.meshadaptforcescale; app.meshadaptdamping; app.meshadaptminimumjacobianratio;
    app.meshadaptHelmholtzTau; app.meshadaptelasticitytau];

nsize = zeros(30,1);
nsize[1] = length(ndims[:]);
nsize[2] = length(app.flag[:]);  # length of flag
nsize[3] = length(app.problem[:]); # length of physics
nsize[4] = length(app.externalparam[:]); # boundary data
nsize[5] = length(app.dt[:]); # number of time steps
nsize[6] = length(app.factor[:]); # length of factor
nsize[7] = length(app.physicsparam[:]); # number of physical parameters
nsize[8] = length(app.solversparam[:]); # number of solver parameters
nsize[9] = length(app.tau[:]); # number of solver parameters
nsize[10] = length(app.stgdata[:]);
nsize[11] = length(app.stgparam[:]);
nsize[12] = length(app.stgib[:]);
nsize[13] = length(app.vindx[:]);
nsize[14] = length(app.dae_dt[:]);
nsize[15] = length(app.interfacefluxmap[:]);
nsize[16] = length(avparam[:]);
nsize[17] = length(app.wmModelIDs[:]);
nsize[18] = length(app.wmBoundaries[:]);
nsize[19] = length(app.wmDistances[:]);
nsize[20] = length(avfilterparam[:]);
nsize[21] = length(meshadaptparam[:]);
nsize[22] = length(app.meshadaptboundaryconditions[:]);
nsize[23] = length(app.distanceboundaryconditions[:]);
nsize[24] = length(bououtparam[:]); # [saveSolBouLoc, ibs...]
interactiontable = Float64.(app.interactiontable[:]);
all(isfinite,interactiontable) && all(interactiontable .== floor.(interactiontable)) && all(interactiontable .>= 0) && all(interactiontable .< 2^31) || error("app.interactiontable must contain nonnegative 32-bit integers.");
nsize[25] = length(interactiontable);

# app.nsize = nsize;
# app.ndims = ndims;

print("Writing app into file...\n");
fileID = open(filename,"w");

write(fileID,Float64(length(nsize[:])));
write(fileID,Float64.(nsize[:]));

if nsize[1]>0
    write(fileID,Float64.(ndims[:]));
end
if nsize[2]>0
    write(fileID,Float64.(app.flag[:]));
end
if nsize[3]>0
    write(fileID,Float64.(app.problem[:]));
end
if nsize[4]>0
    write(fileID,app.externalparam[:]);
end
if nsize[5]>0
    write(fileID,app.dt[:]);
end
if nsize[6]>0
    write(fileID,app.factor[:]);
end
if nsize[7]>0
    write(fileID,app.physicsparam[:]);
end
if nsize[8]>0
    write(fileID,app.solversparam[:]);
end
if nsize[9]>0
    write(fileID,app.tau[:]);
end
if nsize[10]>0
    write(fileID,app.stgdata[:]);
end
if nsize[11]>0
    write(fileID,app.stgparam[:]);
end
if nsize[12]>0
    write(fileID,app.stgib[:]);
end
if nsize[13]>0
    write(fileID,app.vindx[:].-1);
end
if nsize[14]>0
    write(fileID,app.dae_dt[:]);
end
if nsize[15]>0
    write(fileID,Float64.(app.interfacefluxmap[:].-1));
end
if nsize[16]>0
    write(fileID,Float64.(avparam[:]));
end
if nsize[17]>0
    write(fileID,Float64.(app.wmModelIDs[:]));
end
if nsize[18]>0
    write(fileID,Float64.(app.wmBoundaries[:]));
end
if nsize[19]>0
    write(fileID,Float64.(app.wmDistances[:]));
end
write(fileID,Float64.(avfilterparam[:]));
write(fileID,Float64.(meshadaptparam[:]));
write(fileID,Float64.(app.meshadaptboundaryconditions[:]));
write(fileID,Float64.(app.distanceboundaryconditions[:]));
write(fileID,Float64.(bououtparam[:]));
write(fileID,interactiontable);

if app.mutationflag == 1
    write(fileID, app.mutationopts["MixtureName"] * "X")
    write(fileID, app.mutationopts["StateModel"] * "X")
    write(fileID, app.mutationopts["ThermoDB"] * "X")
end
close(fileID);

return app;

end

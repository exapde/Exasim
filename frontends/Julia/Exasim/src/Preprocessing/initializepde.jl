mutable struct PDEStruct
    codename::String; # Exasim
    version::String;  # Set version
    exasimpath::String; 
    buildpath::String; 
    backendpath::String; 
    datapath::String;   # runtime data dir (datain/, dataout/); default cwd
    builddir::String;   # hidden dir for generated code + app build
    modelid::IntP;      # external builtin model ID for the generated model
    materialdatabase::String; # optional .dat/.bin material database
    appname::String;  # application name
    platform::String; # CPU or GPU
    cpucompiler::String; # Path to CPU compiler
    mpicompiler::String; # Path to MPI compiler
    gpucompiler::String; # Path to GPU compiler
    mpirun::String;      # Path to MPI run command and MPI run options
    cpuflags::String;    # options for CPU compiler
    gpuflags::String;    # options for GGU compiler
    cpuappflags::String
    gpuappflags::String
    cpulibflags::String
    gpulibflags::String
    model::String;# used to indicate PDE model
    modelfile::String;# PDE model file name
    modelnumber::IntP;
    exportapp::String; # destination dir for a relocatable data-transfer app bundle ("" = off)
    exporttext2code::String; # destination dir for a Text2Code source package ("" = off)
    buildandrun::IntP; # when exporting: 1 = build+run the bundle to verify it, 0 = export only

    usecmake::IntP; 
    buildexec::IntP; 
    Cxxpreprocessing::IntP; # preprocessing mode
    preprocessmode::IntP; # preprocessing mode
    mpiprocs::IntP; # number of MPI ranks
    nd::IntP; # physical dimension
    nc::IntP; # number of compoments of (u, q, p)
    ncu::IntP;# number of compoments of (u)
    ncq::IntP;# number of compoments of (q)
    ncp::IntP;# number of compoments of (p)
    nco::IntP;# number of compoments of (odg)
    nch::IntP;# number of compoments of (uhat)
    ncx::IntP;# number of compoments of (xdg)
    ncw::IntP;# number of compoments of (wdg)
    nce::IntP;# number of compoments of (output field)
    nsca::IntP;# number of compoments of scalar fields
    ncm::IntP;# number of components of the physical-state monitor
    nvec::IntP;# number of components of (vector fields)
    nten::IntP;# number of components of (tensor fields)
    nbqoi::IntP;# number of components of (boundary quantities)
    nvqoi::IntP;# number of components of (volume quantities)
    nsurfq::IntP;# number of components of (surfacequantities); 0 if absent
    nmaterialstate::IntP;# number of material-state components
    neb::IntP;# number of element blocks for parallel computation
    nfb::IntP;# number of face blocks for parallel computation
    elemtype::IntP; # type of elements
    nodetype::IntP; # type of nodes
    uniformrefinementlevel::IntP; # refine the input mesh uniformly this many times
    hybrid::IntP; # discretization method
    tdep::IntP; # flag for steady-state or time-dependent problem
    wave::IntP; # flag for wave problem
    linearproblem::IntP; # flag for linear problem
    subproblem::IntP; # flag for subproblem
    debugmode::IntP; # flag for debug mode
    stgNmode::IntP; # number of synthetic turbulence generation modes
    stgchem::IntP; # 0: ideal-gas STG state; 1: five-species chemistry STG state

    porder::IntP; # polymnomial degree
    pgauss::IntP; # Gauss quadrature polynomial degree
    temporalscheme::IntP; # temporal scheme
    torder::IntP; # temporal order of accuracy
    nstage::IntP; # number of RK stages
    convStabMethod::IntP; # flag for convection stabilization method
    diffStabMethod::IntP; # flag for diffusion stabilization method
    rotatingFrame::IntP;  # flag for rotating frame
    viscosityModel::IntP; # flag for viscosity model
    SGSmodel::IntP; # flag for SGS model
    ALE::IntP; # flag for ALE
    AV::IntP; # flag for artificial viscosity
    AVsmoothingInter::IntP; # number of times AV field is smoothed
    frozenAVflag::IntP; # flag for frozen AV
    AVsmoothingMethod::IntP; # 0: DG2CG2, 1: internal HDG Helmholtz filter
    AVcontinuationIter::IntP; # >= 2 regenerates and overrides avparam1/avparam2
    nonlinearsolver::IntP; # flag for nonlinear solver (Newton default)
    linearsolver::IntP; # flag for linear solver (GMRES default)
    NLiter::IntP; # maximum number of nonlinear iterations
    linearsolveriter::IntP; # maximum number of linear iterations
    NewtonGMRESfirst::IntP; # GMRES cap for Newton iteration 0 (0: off)
    NewtonGMRESgrowth::FloatP; # growth of that cap per Newton iteration (0: off)
    GMRESrestart::IntP; # number of GMRES restarts
    GMRESortho::IntP; # GMRES orthogonalization method
    preconditioner::IntP; # flag for preconditioner method
    compositehdg::IntP;
    compositebatchsize::IntP;
    compositebc::Union{Real,AbstractVector{<:Real}};
    precMatrixType::IntP; # flag for type of preconditioner matrix
    ppdegree::IntP; # polynomial preconditioner
    coupledinterface::IntP;        # app.bin problem[28] (M1: match Matlab layout)
    coupledcondition::IntP;        # app.bin problem[29]
    coupledboundarycondition::IntP;# app.bin problem[30]
    AVdistfunction::IntP;          # app.bin problem[31]
    interfacetype::IntP;           # [nonmatching] app.bin problem[34]: 0 conformal, 1 non-matching
    distanceboundaryconditions;
    NLMatrixType::IntP;
    runmode::IntP; # flag for run mode
    tdfunc::IntP; # flag for time-dependent function associated with time-derivative
    source::IntP; # flag for source-term function
    
    matvecorder::IntP; # flag for order of accuracy for matrix-vector multiplication
    RBdim::IntP; # reduced-basis dimension
    saveSolFreq::IntP; # flag for how often the solution saved in binary files
    saveSolOpt::IntP; # option for how the solution be saved: 0 -> u only, 1 -> u and q
    timestepOffset::IntP; # for restarting the simulation from the saved solution
    saveSolBouFreq::IntP; # how often the solution be saved on a particular boundary
    ibs::Any; # boundary (scalar) or boundaries (vector) on which the solution be saved
    saveSolBouLoc::IntP; # where surfacequantities are evaluated: 0 = face nodes, 1 = face Gauss points
    compudgavg::IntP; # flag if time-average solution is computed
    extFhat::IntP;
    extUhat::IntP;
    extStab::IntP;
    saveParaview::IntP;
    physicsparamwarmstart::IntP;
    builtinmodelID::IntP;
    frontendgenerated::IntP;
    executionmode::IntP;
    saveResNorm::IntP; # option for how the solution be saved: 0 -> u only, 1 -> u and q

    time::FloatP; # starting time (usually 0, however >0 if restarting from the saved solution)
    NLparam::FloatP;
    NLtol::FloatP; # nonlinear solver tolerance
    linearsolvertol::FloatP; # linear solver tolerance
    matvectol::FloatP; # matrix-vector product tolerance

    flag::Array{IntP,2};   # flag parameters
    problem::Array{IntP,2};# problem parameters
    boundaryconditions::Array{IntP,2};# a list of boundary condition numbers
    wmModelIDs;
    wmBoundaries;
    wmDistances;
    stgib::Array{IntP,2};  # synthetic turbulence
    vindx;  
    interfacefluxmap;
    interactiontable;
    interactionselectors;
    interactions;
    nfint::IntP;
    maxinteractioncondition::IntP;
    avparam1;
    avparam2;
    AVHelmholtzCoeff;
    AVcontinuationLogScale; # loginc spacing parameter
    AVcoeffStart;
    AVcoeffEnd;
    meshadaptenabled;
    meshadaptfield;
    meshadaptavcomponent;
    meshadaptsmoothingpasses;
    meshadaptiterations;
    meshadaptalpha;
    meshadaptqmin;
    meshadaptqmax;
    meshadaptHelmholtzCoeff;
    meshadapttargetexponent;
    meshadaptpoissonratio;
    meshadaptyoungmodulus;
    meshadaptminimumyoungmodulus;
    meshadaptshearscale;
    meshadaptvolumetricscale;
    meshadaptforcescale;
    meshadaptdamping;
    meshadaptminimumjacobianratio;
    meshadaptHelmholtzTau;
    meshadaptelasticitytau;
    meshadaptboundaryconditions;

    dt::Array{FloatP,1};      # time steps
    tau::Array{FloatP,1}; # stabilization parameters
    factor::Array{FloatP,2};  # factors
    physicsparam::Array{FloatP,2}; # physical parameters
    physicsparamsweep;
    paramcaseoutputdirs;
    solversparam::Array{FloatP,2}; # solvers parameters
    stgdata::Array{FloatP,2}; # synthetic turbulence
    stgparam::Array{FloatP,2}; # synthetic turbulence
    externalparam::Array{FloatP,2};    # external parameters
    uinf::Array{FloatP,2};

    gmsh::String;
    metis::String;
    paraview::String;
    codegenerator::String;
    kernelsource::String;
    canonicalmaster::String;
    enzyme::String;
    visfilename::String;
    dataoutpath::String;
    visscalars;
    visvectors;
    viselem;
    soltime;
    visdt::FloatP;

    dae_alpha::FloatP;
    dae_beta::FloatP;
    dae_gamma::FloatP;
    dae_epsilon::FloatP;
    dae_steps::IntP;
    dae_dt::Array{FloatP,1};  # dual time steps

    mutationflag::IntP
    mutationopts::Dict
    mutationpath::String

    PDEStruct() = new();
end

function initializepde(version)
    pde = PDEStruct();

    pde.usecmake = 0;
    pde.buildexec = 0;
    pde.cpucompiler = "g++";
    pde.mpicompiler = "mpicxx";
    pde.gpucompiler = "nvcc";
    pde.mpirun = "mpirun";
    pde.gmsh = "gmsh";
    pde.metis = "mpmetis";
    pde.paraview = "paraview";
    pde.enzyme = "";
    pde.codegenerator = "";
    pde.kernelsource = "";
    pde.canonicalmaster = "";

    pde.codename = "Exasim";
    # Runtime data (datain/, dataout/) goes under datapath (user-visible);
    # generated code and the solver build live in the hidden builddir.
    pde.datapath = pwd();
    pde.builddir = joinpath(pwd(), ".exasim");
    pde.modelid = -1;    # external builtin model ID; -1 = auto (100 + modelnumber), resolved in cmakecompile
    pde.exasimpath = ""; # Exasim install prefix; resolved by cmakecompile
    pde.buildpath = pde.builddir;
    pde.backendpath = "";
    pde.materialdatabase = "";
    pde.version = version;
    pde.appname = "app";
    pde.platform = "cpu";
    #pde.cpuflags = "-O2 -Wall -ldl -lm -lblas -llapack";
    pde.cpuflags = "-O2 -ldl -lm -lblas -llapack";
    pde.gpuflags = "-lcudart -lcublas";
    pde.cpuappflags = ""
    pde.gpuappflags = ""
    pde.cpulibflags = ""
    pde.gpulibflags = ""
    pde.modelfile = "";
    pde.Cxxpreprocessing = 1;
    pde.preprocessmode = 1;
    pde.mpiprocs = 1;
    pde.nd = 1;
    pde.nc = 1;
    pde.ncu = 1;
    pde.ncq = 0;
    pde.ncp = 0;
    pde.nco = 0;
    pde.nch = 1;
    pde.ncx = 1;
    pde.ncw = 0;
    pde.nce = 0;
    pde.nsca = 0;
    pde.ncm = 0;
    pde.nbqoi = 0;
    pde.nvqoi = 0;
    pde.nsurfq = 0;
    pde.nmaterialstate = 0;
    pde.nvec = 0;
    pde.nten = 0;
    pde.neb = 512*8;
    pde.nfb = 512*16;
    pde.elemtype = 1;
    pde.nodetype = 1;
    pde.uniformrefinementlevel = 0;
    pde.model="ModelD";
    pde.modelnumber = 0;
    pde.exportapp = ""; # off by default; set to a dir to export a data-transfer app bundle
    pde.exporttext2code = ""; # off by default; pass a dir to exporttext2code or set this field
    pde.buildandrun = 1; # when exporting, default to build+run the bundle to verify it

    pde.hybrid = 0;
    pde.tdep = 0;
    pde.wave = 0;
    pde.linearproblem = 0;
    pde.subproblem = 0;
    pde.debugmode = 0;
    pde.stgNmode = 0;
    pde.stgchem = 0;
    pde.porder = 1;
    pde.pgauss = 2;
    pde.temporalscheme = 0;
    pde.torder = 1;
    pde.nstage = 1;
    pde.convStabMethod = 0;
    pde.diffStabMethod = 0;
    pde.rotatingFrame = 0;
    pde.viscosityModel = 0;
    pde.SGSmodel = 0;
    pde.ALE = 0;
    pde.AV = 0;
    pde.AVsmoothingInter = 2;
    pde.frozenAVflag = 1;
    pde.AVsmoothingMethod = 0;
    pde.AVcontinuationIter = 0;
    pde.nonlinearsolver = 0;
    pde.linearsolver = 0;
    pde.NLiter = 20;
    pde.linearsolveriter = 200;
    pde.NewtonGMRESfirst = 0;
    pde.NewtonGMRESgrowth = 0.0;
    pde.GMRESrestart = 100;
    pde.GMRESortho = 0;
    pde.preconditioner = 1;
    pde.compositehdg = 0;
    pde.compositebatchsize = 1024;
    pde.compositebc = IntP[];
    pde.precMatrixType = 0;
    pde.ppdegree = 0;
    pde.coupledinterface = 0;
    pde.coupledcondition = 0;
    pde.coupledboundarycondition = 0;
    pde.AVdistfunction = 0;
    pde.interfacetype = 0;
    pde.distanceboundaryconditions = Int[];
    pde.NLMatrixType = 0;
    pde.runmode = 0;
    pde.tdfunc = 1;
    pde.source = 1;
    pde.matvecorder = 1;
    pde.RBdim = 0;
    pde.saveSolFreq = 1;
    pde.saveSolOpt = 1;
    pde.timestepOffset = 0;
    pde.saveSolBouFreq = 0;
    pde.ibs = 0;
    pde.saveSolBouLoc = 0;
    pde.compudgavg = 0;
    pde.extFhat = 0;
    pde.extUhat = 0;
    pde.extStab = 0;
    pde.saveParaview = 0;
    pde.physicsparamwarmstart = 0;
    pde.builtinmodelID = 0;
    pde.frontendgenerated = 1;
    pde.executionmode = 0;
    pde.saveResNorm = 0;

    pde.time = 0.0;
    pde.NLparam = 0.0;
    pde.NLtol = 1e-6;
    pde.linearsolvertol = 1e-3;
    pde.matvectol = 1e-3;

    pde.flag = [0 0];
    pde.problem = [0 0];
    pde.boundaryconditions = [0 0];
    pde.wmModelIDs = [];
    pde.wmBoundaries = [];
    pde.wmDistances = [];
    pde.stgib = [0 0];
    pde.vindx = [];
    pde.interfacefluxmap = [];
    pde.interactiontable = Float64[];
    pde.interactionselectors = Int[];
    pde.interactions = Any[];
    pde.nfint = 1;
    pde.maxinteractioncondition = 0;
    pde.avparam1 = [];
    pde.avparam2 = [];
    pde.AVHelmholtzCoeff = 1.0;
    pde.AVcontinuationLogScale = 1.0;
    pde.AVcoeffStart = 0.0;
    pde.AVcoeffEnd = 0.0;
    pde.meshadaptenabled = 0;
    pde.meshadaptfield = 1;
    pde.meshadaptavcomponent = 1;
    pde.meshadaptsmoothingpasses = 30;
    pde.meshadaptiterations = 1;
    pde.meshadaptalpha = 0.25;
    pde.meshadaptqmin = 0.2;
    pde.meshadaptqmax = 0.8;
    pde.meshadaptHelmholtzCoeff = 0.02;
    pde.meshadapttargetexponent = 2.0;
    pde.meshadaptpoissonratio = 0.2;
    pde.meshadaptyoungmodulus = 1.0;
    pde.meshadaptminimumyoungmodulus = 1.0e-3;
    pde.meshadaptshearscale = 1.0;
    pde.meshadaptvolumetricscale = 1.0;
    pde.meshadaptforcescale = 1.0;
    pde.meshadaptdamping = 1.0;
    pde.meshadaptminimumjacobianratio = 1.0e-8;
    pde.meshadaptHelmholtzTau = 2.0;
    pde.meshadaptelasticitytau = 1.0e3;
    pde.meshadaptboundaryconditions = Int[];

    pde.tau = [1.0]; # stabilization parameters
    pde.dt = [0.0];  # time steps
    pde.factor = [0.0 0.0];  # factors
    pde.physicsparam = [0.0 0.0]; # physical parameters
    pde.physicsparamsweep = [];
    pde.paramcaseoutputdirs = [];
    pde.solversparam = [0.0 0.0]; # solvers parameters
    pde.stgdata = [0.0 0.0]; # synthetic turbulence
    pde.stgparam = [0.0 0.0]; # synthetic turbulence
    pde.externalparam = [0.0 0.0]; #
    pde.uinf = [0.0 0.0]; #

    pde.visfilename = joinpath(pde.datapath, "dataout", "output");
    pde.dataoutpath = "";
    pde.visscalars = [];
    pde.visvectors = [];
    pde.viselem = [];
    pde.soltime = [1];
    pde.visdt = 1.0;

    pde.dae_alpha = 0.0;
    pde.dae_beta = 0.0;
    pde.dae_gamma = 0.0;
    pde.dae_epsilon = 0.0;
    pde.dae_steps = 0;
    pde.dae_dt = [0.0];  # dual time steps

    pde.mutationflag = 0
    pde.mutationopts = Dict()
    pde.mutationpath = ""

    return pde;
end

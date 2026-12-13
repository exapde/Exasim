#ifdef HAVE_HIP
#include "../Common/exasim_stream.hpp"
#endif
#include "../Solution/newton_gmres_cap.hpp"
/*
    setstructs.cpp

    This file contains functions for initializing and setting up various data structures used in the Exasim backend for high-order finite element/volume methods. The main structures initialized here are commonstruct, appstruct, masterstruct, meshstruct, solstruct, resstruct, and tempstruct. These structures store metadata, mesh information, solution variables, and temporary arrays required for numerical computations.

    Functions:

    - setcommonstruct(commonstruct &common, appstruct &app, masterstruct &master, meshstruct &mesh, string filein, string fileout, Int curvedMesh, Int fileoffset)
        Initializes the commonstruct with parameters from app, master, and mesh structures, as well as input/output file names and mesh curvature information. Sets up MPI-related fields, problem flags, solver parameters, and allocates memory for time integration coefficients and communication buffers.

    - setresstruct(resstruct &res, appstruct &app, masterstruct &master, meshstruct &mesh, Int backend)
        Allocates and initializes memory for residual arrays (Rq, Ru, Rh) and their sizes in the resstruct. Handles additional allocations if Enzyme AD is enabled.

    - settempstruct(tempstruct &tmp, appstruct &app, masterstruct &master, meshstruct &mesh, Int backend)
        Allocates temporary arrays for intermediate computations, communication buffers for MPI, and sets their sizes in tempstruct. Handles different spatial schemes and backend types.

    - cpuInit(solstruct &sol, resstruct &res, appstruct &app, ExasimDriverABI& driver_abi, masterstruct &master, meshstruct &mesh, tempstruct &tmp, commonstruct &common, string filein, string fileout, Int mpiprocs, Int mpirank, Int fileoffset, Int omprank)
        Reads input data, initializes solution, residual, temporary, and common structures for CPU execution. Allocates memory for solution arrays, mesh permutation arrays, and sets up index arrays for communication. Handles mesh curvature and precomputes shape function products.

    - devappstruct(appstruct &dapp, appstruct &app, ExasimDriverABI& driver_abi, commonstruct &common)
        Allocates and copies appstruct arrays to device memory for GPU execution.

    - devsolstruct(solstruct &dsol, solstruct &sol, commonstruct &common)
        Allocates and copies solstruct arrays to device memory for GPU execution.

    - devmasterstruct(masterstruct &dmaster, masterstruct &master, commonstruct &common)
        Allocates and copies masterstruct arrays to device memory for GPU execution.

    - devmeshstruct(meshstruct &dmesh, meshstruct &mesh, commonstruct &common)
        Allocates and copies meshstruct arrays to device memory for GPU execution. Handles additional arrays for HDG/EDG schemes.

    - gpuInit(solstruct &sol, resstruct &res, appstruct &app, ExasimDriverABI& driver_abi, masterstruct &master, meshstruct &mesh, tempstruct &tmp, commonstruct &common, solstruct &hsol, resstruct &hres, appstruct &happ, masterstruct &hmaster, meshstruct &hmesh, tempstruct &htmp, commonstruct &hcommon)
        Initializes all structures for GPU execution, including device memory allocation and copying from host. Sets up CUDA/HIP handles and allocates solution arrays for source terms and auxiliary variables.

    Notes:
    - The file uses conditional compilation for MPI, CUDA, HIP, and Enzyme AD support.
    - Memory allocation is performed using TemplateMalloc and TemplateCopytoDevice for portability across CPU and GPU backends.
    - The code is designed for parallel execution and supports domain decomposition for distributed memory systems.
*/
#ifndef __SETSTRUCTS
#define __SETSTRUCTS

#include "ismeshcurved.cpp"
#include "interfacepartition.hpp"

template <class T=dstype, class I=Int>
void setcommonstruct(commonstructT<T,I> &common, appstructT<T,I> &app, masterstructT<T,I> &master, meshstructT<T,I> &mesh, 
        string filein, string fileout, Int curvedMesh, Int fileoffset)
{
    using dstype=T;                   
    common.filein = filein;
    common.fileout = fileout;
            
    common.mpiRank = app.comm[0];  // MPI rank
    common.mpiProcs = app.comm[1]; // number of MPI ranks

#ifdef HAVE_MPI
    // ---------------------------------------------------------------------------------
    // Fail HERE, by name, if the backend's communicators were never set.
    //
    // A consumer that builds CSolution directly instead of going through ExasimSolver has
    // to assign both globals itself (ExasimSolver::InitializeEnvironment does it at
    // ExasimSolver.cpp:621-622). Miss EXASIM_COMM_LOCAL and nothing complains until the
    // first halo exchange, which dies as `MPI_ERR_COMM: invalid communicator` inside
    // MPI_Isend -- a diagnostic that names neither the variable nor the omission, in a file
    // the consumer never wrote. That cost a full debugging cycle on the PETSc fluid driver.
    //
    // This check runs at SETUP, once, and does not depend on a rank having a neighbour --
    // so unlike the failure it replaces, it is visible at every rank count above one.
    //
    // Note the message cannot go through error()/PrintErrorAndExit: that calls
    // MPI_Comm_rank(EXASIM_COMM_WORLD) BEFORE printing (common.h:577), so with a null comm
    // it would abort inside the rank query and swallow this text entirely.
    if (common.mpiProcs > 1) {
        if (EXASIM_COMM_LOCAL == MPI_COMM_NULL || EXASIM_COMM_WORLD == MPI_COMM_NULL) {
            fprintf(stderr,
                "Exasim FATAL: %s is MPI_COMM_NULL with mpiProcs = %d.\n"
                "  Both EXASIM_COMM_WORLD and EXASIM_COMM_LOCAL must be set before building\n"
                "  CSolution. ExasimSolver::InitializeEnvironment does this for you; a direct\n"
                "  CSolution consumer must do it itself, e.g.\n"
                "      EXASIM_COMM_WORLD = my_comm;   // collectives (PDOT/PNORM), coupling, errors\n"
                "      EXASIM_COMM_LOCAL = my_comm;   // intra-model halo exchange\n"
                "  They are NOT interchangeable: LOCAL carries the halo exchange (peers from\n"
                "  common.nbsd), WORLD carries cross-model coupling (peers from common.nbintf)\n"
                "  and every Allreduce in the linear solve.\n",
                (EXASIM_COMM_LOCAL == MPI_COMM_NULL) ? "EXASIM_COMM_LOCAL"
                                                     : "EXASIM_COMM_WORLD",
                (int) common.mpiProcs);
            fflush(stderr);
            MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
        }
    }
#endif

    // common.exasimpath = trimToSubstringAtLastOccurence(common.exasimpath, "Exasim");     
    // if (common.exasimpath == "") {      
    //   std::filesystem::path cwd = std::filesystem::current_path();
    //   common.exasimpath = trimToSubstringAtLastOccurence(cwd, "Exasim");            
    //   if (common.exasimpath == "") common.exasimpath = trimToSubstringAtLastOccurence(common.fileout, "Exasim");       
    // }
    // if (common.mpiRank==0) std::cout << "exasimpath = "<<common.exasimpath<<std::endl;
    
#ifdef HAVE_ENZYME    
    common.enzyme = 1;
#endif            
    common.read_uh = app.read_uh;
    common.components.nc = app.ndims[AppNdims::nc]; // number of compoments of (u, q)
    common.components.ncu = app.ndims[AppNdims::ncu];// number of compoments of (u)        
    common.components.ncq = app.ndims[AppNdims::ncq];// number of compoments of (q)
    //common.ncp = app.ndims[AppNdims::ncp];// number of compoments of (p)    
    common.components.nco = app.ndims[AppNdims::nco];// number of compoments of (o)    
    common.components.nch = app.ndims[AppNdims::nch];// number of compoments of (uhat)
    common.components.ncx = app.ndims[AppNdims::ncx];// number of compoments of (xdg)        
    common.components.nce = app.ndims[AppNdims::nce];// number of compoments of (output)        
    common.components.ncw = app.ndims[AppNdims::ncw];//number of compoments of (w)
    // Build the model-local solution layout (field counts + auto-labeled names) from the component
    // counts just read. Host-only descriptor; kernels keep reading common.components (zero churn).
    buildSolutionLayout(common.layout, common.components);
    common.qoiparams.nsca = app.ndims[AppNdims::nsca];// number of components of scalar fields for visualization
    common.qoiparams.nvec = app.ndims[AppNdims::nvec];// number of components of vector fields for visualization
    common.qoiparams.nten = app.ndims[AppNdims::nten];// number of components of tensor fields for visualization
    common.qoiparams.nsurf = app.ndims[AppNdims::nsurf];// number of components of surface fields for visualization, storage, and QoIs
    common.qoiparams.nvqoi = app.ndims[AppNdims::nvqoi];// number of volume quantities of interest (QoIs)    
    common.qoiparams.nsurfq = (app.nsize[0] > AppNdims::nsurfq) ? app.ndims[AppNdims::nsurfq] : 0; // SurfaceQuantities components

    common.components.ncm = app.ndims[AppNdims::ncm];//number of components of monitor function
    if (app.flag[1]==1)
        common.components.ncs = common.components.nc;  // wave problem
    else if (app.flag[0]==1)
        common.components.ncs = common.components.ncu; // time-dependent problem
    else
        common.components.ncs = 0; // steady-state problem
        
    common.couplingparams.ncuext = 0;
    common.couplingparams.FextCall = 0;
  
    common.grid.nd = master.ndims[0];     // spatial dimension    
    common.grid.elemtype = master.ndims[1]; 
    common.grid.nodetype = master.ndims[2]; 
    common.grid.porder = master.ndims[3]; 
    common.grid.pgauss = master.ndims[4]; 
    common.grid.npe = master.ndims[5]; // number of nodes on master element
    common.grid.npf = master.ndims[6]; // number of nodes on master face       
    common.grid.nge = master.ndims[7]; // number of gauss points on master element
    common.grid.ngf = master.ndims[8]; // number of gauss poInts on master face          
    common.grid.np1d = master.ndims[9]; // number of node points on 1D element
    common.grid.ng1d = master.ndims[10]; // number of gauss poInts on 1D element          
    
    common.meshsizes.ne = mesh.ndims[1]; // number of elements in this subdomain 
    common.meshsizes.nf = mesh.ndims[2]; // number of faces in this subdomain 
    common.meshsizes.nv = mesh.ndims[3]; // number of vertices in this subdomain       
    common.meshsizes.nfe = mesh.ndims[4]; // number of faces per element        
    common.meshsizes.nbe = mesh.ndims[5]; // number of blocks for elements 
    common.meshsizes.neb = mesh.ndims[6]; // maximum number of elements per block
    common.meshsizes.nbf = mesh.ndims[7]; // number of blocks for faces   
    common.meshsizes.nfb = mesh.ndims[8]; // maximum number of faces per block     
    
    common.sizes.ndof = common.grid.npe*common.components.ncu*common.meshsizes.ne; // number of degrees of freedom of u
    common.sizes.ndofq = common.grid.npe*common.components.ncq*common.meshsizes.ne; // number of degrees of freedom of q
    common.sizes.ndofw = common.grid.npe*common.components.ncw*common.meshsizes.ne; // number of degrees of freedom of w
    common.sizes.ndofuhat = common.grid.npf*common.components.ncu*common.meshsizes.nf; // number of degrees of freedom of uhat
    common.sizes.ndofudg = common.grid.npe*common.components.nc*common.meshsizes.ne; // number of degrees of freedom of udg    
    common.sizes.ndofsdg = common.grid.npe*common.components.ncs*common.meshsizes.ne; // number of degrees of freedom of sdg    
    common.sizes.ndofodg = common.grid.npe*common.components.nco*common.meshsizes.ne; // number of degrees of freedom of odg               
    common.sizes.ndofedg = common.grid.npe*common.components.nce*common.meshsizes.ne; // number of degrees of freedom of edg               
    common.sizes.ndofucg = mesh.nsize[12]-1;
            
    common.components.ntau = app.nsize[8];
    if (common.components.ntau>0) common.physicsparams.tau0 = app.tau[0];
		
    common.grid.curvedMesh = curvedMesh;        
    common.outputparams.fileoffset = fileoffset;

    common.timeparams.tdep = app.flag[0];      // 0: steady-state; 1: time-dependent;  
    common.timeparams.wave = app.flag[1];
    common.timeparams.linearProblem = app.flag[2]; // 0: nonlinear problem;  1: linear problem
    common.outputparams.debugMode = app.flag[3]; // 1: save data to binary files for debugging
    common.solverparams.matvecOrder = app.flag[4];        
    common.solverparams.gmresOrthogMethod = app.flag[5];            
    common.solverparams.preconditioner = app.flag[6];
    common.compositeConfig = exasim::composite::decode(app);
    common.solverparams.precMatrixType = app.flag[7];
    common.solverparams.ptcMatrixType = app.flag[8];
    common.runmode = app.flag[9];
    common.timeparams.tdfunc = app.flag[10];
    common.physicsparams.source = app.flag[11]; 
    common.modelnumber = app.modelnumber; 
    common.couplingparams.extFhat = app.flag[13];
    common.couplingparams.extUhat = app.flag[14];
    common.couplingparams.extStab = app.flag[15];
    common.timeparams.subproblem = app.flag[16];
    common.qoiparams.saveParaview = (app.nsize[1] > 17) ? app.flag[17] : 0;
    
    common.timeparams.tsteps = app.nsize[4];  // number of time steps          
    common.spatialScheme = app.problem[0];   /* 0: HDG; 1: EDG; 2: IEDG, HEDG */
    common.physicsparams.appname = app.problem[1];   /* 0: Euler; 1: Compressible Navier-Stokes; etc. */    
    common.timeparams.temporalScheme = app.problem[2];  // 0: DIRK; 1: BDF; 2: ERK
    common.timeparams.torder = app.problem[3];    /* temporal accuracy order */
    common.timeparams.tstages = app.problem[4];    /* DIRK stages */    
    common.physicsparams.convStabMethod = app.problem[5];  // Flag for convective stabilization tensor. 0: Constant tau, 1: Lax-Friedrichs; 2: Roe.
    common.physicsparams.diffStabMethod = app.problem[6];  // Flag for diffusive stabilization tensor. 0: No diffusive stabilization.
    common.physicsparams.rotatingFrame = app.problem[7];   // Flag for rotating frame. Options: 0: Velocities are respect to a non-rotating frame. 1: Velocities are respect to a rotating frame.
    common.physicsparams.viscosityModel = app.problem[8];  // Flag for viscosity model. 0: Constant kinematic viscosity; 1: Sutherland's law. 2: Hack for viscosity for compressible HIT case in (Johnsen, 2010)
    common.physicsparams.SGSmodel = app.problem[9];        // Flag for sub-grid scale (SGS) model. Only available for 3D solver.
                                        //  0: No SGS model. 1: Static Smagorinsky/Yoshizawa/Knight model. 
                                        //  2: Static WALE/Yoshizawa/Knight model. 3: Static Vreman/Yoshizawa/Knight model.
                                        //  4: Dynamic Smagorinsky/Yoshizawa/Knight model.        
    common.physicsparams.ALEflag = app.problem[10];   // Flag for Arbitrary Lagrangian-Eulerian (ALE) formulation. 0: No ALE; 1: Translation; 2: Translation + rotation; 3: Translation + rotation + deformation
    common.physicsparams.ncAV = app.problem[11];    // Flag for artificial viscosity. 0: No artificial viscosity; 1: Homogeneous artificial viscosity (C. Nguyen's formulation); 2: Hypersonic homogeneous artificial viscosity (C. Nguyen's formulation)
                                        //                                3: Isotropic artificial viscosity (D. Moro's formulation). 4: Latest version of the model (taking the best of all previous models)
                                        //                                8: Density smoothness sensor (Per's approach)    
    common.solverparams.linearSolver = app.problem[12];  /* 0: GMRES; 1: CG; etc. */      
    common.solverparams.nonlinearSolverMaxIter = app.problem[13];                
    common.solverparams.linearSolverMaxIter = app.problem[14];        
    common.solverparams.gmresRestart = app.problem[15];    
    common.solverparams.RBdim = app.problem[16];  
    common.outputparams.saveSolFreq = app.problem[17];    
    common.outputparams.saveSolOpt = app.problem[18];    
    common.outputparams.timestepOffset = app.problem[19];    
    common.stgparams.stgNmode = app.problem[20];    
    common.stgparams.stgchem = (app.nsize[2] > 32) ? app.problem[32] : 0;
    common.outputparams.saveSolBouFreq = app.problem[21];   
    common.qoiparams.ibs = app.problem[22];
    // Optional app.bin vector nsize[23] = [saveSolBouLoc, ibs_1, ..., ibs_k]. Older app.bin files
    // lack it: fall back to the single boundary in problem[22] and nodal evaluation.
    common.qoiparams.ibslist.clear();
    common.qoiparams.saveSolBouLoc = 0;
    if (app.szbououtparam > 0) {
        common.qoiparams.saveSolBouLoc = app.bououtparam[0];
        for (Int i = 1; i < app.szbououtparam; i++)
            if (app.bououtparam[i] > 0) common.qoiparams.ibslist.push_back(app.bououtparam[i]);
    }
    if (common.qoiparams.ibslist.empty() && common.qoiparams.ibs > 0)
        common.qoiparams.ibslist.push_back(common.qoiparams.ibs);
    common.qoiparams.ibs = common.qoiparams.ibslist.empty() ? 0 : common.qoiparams.ibslist[0];
    common.timeparams.dae_steps = app.problem[23];  // number of dual time steps      
    common.outputparams.saveResNorm = app.problem[24];   
    common.physicsparams.AVsmoothingIter = app.problem[25]; //Number of times artificial viscosity is smoothed
    common.physicsparams.AVsmoothingMethod =
        (app.szavfilterparam > 0) ? static_cast<Int>(app.avfilterparam[0]) : 0;
    common.physicsparams.AVHelmholtzCoeff =
        (app.szavfilterparam > 1) ? app.avfilterparam[1] : 1.0;
    if (app.szmeshadaptparam > 0) {
        if (app.szmeshadaptparam < 20)
            error("Mesh-adaptivity parameter block must contain 20 entries.");
        common.meshadaptparams.enabled = static_cast<Int>(app.meshadaptparam[0]);
        common.meshadaptparams.scalarField = static_cast<Int>(app.meshadaptparam[1]);
        common.meshadaptparams.avComponent = static_cast<Int>(app.meshadaptparam[2]);
        common.meshadaptparams.smoothingPasses = static_cast<Int>(app.meshadaptparam[3]);
        common.meshadaptparams.movementIterations = static_cast<Int>(app.meshadaptparam[4]);
        common.meshadaptparams.alpha = app.meshadaptparam[5];
        common.meshadaptparams.qmin = app.meshadaptparam[6];
        common.meshadaptparams.qmax = app.meshadaptparam[7];
        common.meshadaptparams.helmholtzCoeff = app.meshadaptparam[8];
        common.meshadaptparams.targetExponent = app.meshadaptparam[9];
        common.meshadaptparams.poissonRatio = app.meshadaptparam[10];
        common.meshadaptparams.youngModulus = app.meshadaptparam[11];
        common.meshadaptparams.minimumYoungModulus = app.meshadaptparam[12];
        common.meshadaptparams.shearScale = app.meshadaptparam[13];
        common.meshadaptparams.volumetricScale = app.meshadaptparam[14];
        common.meshadaptparams.forceScale = app.meshadaptparam[15];
        common.meshadaptparams.damping = app.meshadaptparam[16];
        common.meshadaptparams.minimumJacobianRatio = app.meshadaptparam[17];
        common.meshadaptparams.helmholtzTau = app.meshadaptparam[18];
        common.meshadaptparams.elasticityTau = app.meshadaptparam[19];
        const auto &m = common.meshadaptparams;
        if (m.alpha < 0.0 || m.alpha > 1.0) error("meshadaptalpha must be in [0,1].");
        if (m.qmin < 0.0 || m.qmax > 1.0 || m.qmin >= m.qmax)
            error("meshadaptqmin and meshadaptqmax must satisfy 0 <= qmin < qmax <= 1.");
        if (m.scalarField < 1 || m.avComponent < 1)
            error("Mesh-adaptivity field and AV component indices are one-based and must be positive.");
        if (m.smoothingPasses < 0 || m.movementIterations < 0)
            error("Mesh-adaptivity iteration counts must be nonnegative.");
        if (m.poissonRatio <= -1.0 || m.poissonRatio >= 0.5)
            error("meshadaptpoissonratio must be in (-1,0.5).");
        if (m.helmholtzCoeff < 0.0 || m.youngModulus <= 0.0 ||
            m.minimumYoungModulus <= 0.0 || m.damping <= 0.0 || m.damping > 1.0 ||
            m.minimumJacobianRatio <= 0.0)
            error("Invalid positive mesh-adaptivity coefficient or damping parameter.");
    }
    common.physicsparams.frozenAVflag = app.problem[26]; // Flag deciding if artificial viscosity is calculated once per non-linear solve or in every residual evluation
                                           //   0: AV not frozen, evaluated every iteration
                                           //   1: AV frozen, evluated once per solve (default)          
    common.ppdegree = app.problem[27]; // degree of polynomial preconditioner
    common.couplingparams.coupledinterface = app.problem[28]; 
    common.couplingparams.coupledcondition = app.problem[29]; 
    common.couplingparams.coupledboundarycondition = app.problem[30];
    common.couplingparams.interfacetype = (app.nsize[2] > 34) ? app.problem[34] : 0; // [nonmatching]
    if (common.couplingparams.interfacetype != 0 || app.szinteractions > 0)
        error("nonmatching interfaces and generalized interactions are not supported");
    common.physicsparams.AVdistfunction = app.problem[31];
    common.uniformrefinementlevel = (app.nsize[2] > 33) ? app.problem[33] : 0;

    if (common.stgparams.stgchem != 0 && common.stgparams.stgchem != 1)
        error("stgchem must be either 0 (ideal gas) or 1 (five-species chemistry)");
    if (common.spatialScheme == 0 && common.stgparams.stgchem == 1) {
        const Int nchem = common.grid.nd + 6;
        if ((common.grid.nd != 2 && common.grid.nd != 3) || common.components.ncu != nchem ||
            common.components.nco < nchem || app.nsize[6] < 4)
            error("LDG chemistry STG requires nd=2 or 3, ncu=nd+6, nco>=nd+6, and four physics reference scales");
    }
    
    // (mutable reduced-basis/solver runtime state now lives in CSolver::state, default-initialized)

    common.solverparams.nonlinearSolverTol = app.solversparam[0];
    common.solverparams.linearSolverTol = app.solversparam[1];
    common.solverparams.matvecTol = app.solversparam[2];
    common.solverparams.PTCparam = app.solversparam[3];
    // Optional Newton GMRES schedule (NewtonGMRESfirst/NewtonGMRESgrowth): a marked trailer after
    // any user extras (newton_gmres_cap.hpp); app.bin files without the marker carry no schedule.
    {
        const exasim::NewtonGmresCap schedule = exasim::decodeNewtonGmres(app.solversparam, (long long)app.nsize[7]);
        common.solverparams.newtonGmresFirst = schedule.first;
        common.solverparams.newtonGmresGrowth = schedule.growth;
        if (schedule.enabled() && common.spatialScheme != 1)
            error("NewtonGMRESfirst/NewtonGMRESgrowth are supported only by the HDG Newton solver (not LDG)");
    }
    if (common.timeparams.tdep==1)
        common.timestate.time = app.factor[0];
    common.physicsparams.rampFactor = 1.0;   // Ramp factor for artificial viscosity flux        
    common.timeparams.dae_alpha = app.factor[1];
    common.timeparams.dae_beta = app.factor[2];
    common.timeparams.dae_gamma = app.factor[3];
    common.timeparams.dae_epsilon = app.factor[4];
    
    common.stgparams.nstgib = app.nsize[11];
    if (common.stgparams.nstgib > 0) common.stgparams.stgib = copyarray(app.stgib,app.nsize[11]); 

    //common.eblks = &mesh.eblks[0]; // element blocks
    //common.fblks = &mesh.fblks[0]; // face blocks        
    //common.dt = &app.dt[0]; // face blocks     
    common.eblks = copyarray(mesh.eblks,mesh.nsize[2]); // element blocks
    common.fblks = copyarray(mesh.fblks,mesh.nsize[3]); // face blocks
    common.dt = copyarray(app.dt,app.nsize[4]); // timestep sizes
    common.couplingparams.nvindx = app.nsize[12];
    common.vindx = copyarray(app.vindx,app.nsize[12]); 
    common.dae_dt = copyarray(app.dae_dt,app.nsize[13]); // dual timestep sizes           
    common.szinterfacefluxmap = app.nsize[14];
    common.interfacefluxmap = copyarray(app.interfacefluxmap,app.nsize[14]); 
    common.wallmodelparams.szwmModelIDs = app.szwmModelIDs;
    common.wallmodelparams.szwmBoundaries = app.szwmBoundaries;
    common.wallmodelparams.szwmDistances = app.szwmDistances;
    common.wallmodelparams.nwm = app.szwmModelIDs;
    if ((common.wallmodelparams.szwmModelIDs != common.wallmodelparams.szwmBoundaries) || (common.wallmodelparams.szwmModelIDs != common.wallmodelparams.szwmDistances))
        error("Wall-model configuration is invalid: wmModelIDs, wmBoundaries, and wmDistances must have the same length.");
    if (common.wallmodelparams.nwm > 0) {
        common.wallmodelparams.wmModelIDs = copyarray(app.wmModelIDs, common.wallmodelparams.nwm);
        common.wallmodelparams.wmBoundaries = copyarray(app.wmBoundaries, common.wallmodelparams.nwm);
        common.wallmodelparams.wmDistances = copyarray(app.wmDistances, common.wallmodelparams.nwm);
        for (Int i=0; i<common.wallmodelparams.nwm; i++) {
            if (common.wallmodelparams.wmDistances[i] <= 0.0)
                error("Wall-model configuration is invalid: wmDistances entries must be positive.");

            bool boundaryFound = false;
            for (Int j=0; j<common.meshsizes.nfe*common.meshsizes.ne; j++) {
                if (mesh.bf[j] == common.wallmodelparams.wmBoundaries[i]) {
                    boundaryFound = true;
                    break;
                }
            }
            if (!boundaryFound)
                error("Wall-model configuration is invalid: a wmBoundaries entry does not exist in mesh.bf.");
        }
    }
    common.cartgridpart = copyarray(mesh.cartgridpart,mesh.nsize[25]); 
    common.szcartgridpart = mesh.nsize[25];

    common.boundaryConditions = copyarray(mesh.boundaryConditions, mesh.nsize[27]);
    common.distanceboundaryconditions = copyarray(app.distanceboundaryconditions,
                                                  app.szdistanceboundaryconditions);
    common.szdistanceboundaryconditions = app.szdistanceboundaryconditions;
    common.intepartpts = copyarray(mesh.intepartpts, mesh.nsize[28]);
    // if (mesh.nsize[25] > 0) TemplateFree(mesh.cartgridpart, 0);
    // if (mesh.nsize[27] > 0) TemplateFree(mesh.boundaryConditions, 0);
    if (mesh.nsize[28] > 0) {
        if (common.intepartpts[1] > 0) common.isd = 1;
        //TemplateFree(mesh.intepartpts, 0);        
    }
    
    if (common.qoiparams.nvqoi > 0) common.qoiparams.qoivolume = (dstype*) malloc(common.qoiparams.nvqoi*sizeof(dstype));
    if (common.qoiparams.nsurf > 0) common.qoiparams.qoisurface = (dstype*) malloc(common.qoiparams.nsurf*sizeof(dstype));

    // Default QoI instances: one domain instance over all volume QoIs and one boundary
    // instance over all surface QoIs on common.qoiparams.ibs. Reproduces the historical single-QoI
    // output byte-for-byte; additional named instances may be registered before the solve.
    common.qoiparams.qoiinstances.clear();
    if (common.qoiparams.nvqoi > 0) {
        qoiinstancestruct q; q.name = "Domain_QoI"; q.kind = 0; q.boundary = 0;
        q.offset = 0; q.ncomp = common.qoiparams.nvqoi; common.qoiparams.qoiinstances.push_back(q);
    }
    if (common.qoiparams.nsurf > 0) {
        qoiinstancestruct q; q.name = "Boundary_QoI"; q.kind = 1; q.boundary = common.qoiparams.ibs;
        q.offset = 0; q.ncomp = common.qoiparams.nsurf; common.qoiparams.qoiinstances.push_back(q);
    }

    if ( common.outputparams.saveSolBouFreq>0 ) {
        common.sizes.ndofbou = 0; 
        for (Int j=0; j<common.meshsizes.nbf; j++) {            
            if (common.qoiparams.isSaveBoundary(common.fblks[3*j+2])) {     
                Int f1 = common.fblks[3*j]-1;
                Int f2 = common.fblks[3*j+1];                                  
                common.sizes.ndofbou += common.grid.npf*(f2-f1); 
            }
        }                                           
    }  

    common.meshsizes.nf0 = 0;
    for (Int j=0; j<common.meshsizes.nbf; j++) {
        Int f1 = common.fblks[3*j]-1;
        Int f2 = common.fblks[3*j+1];    
        Int ib = common.fblks[3*j+2];    
        if (ib==0) common.meshsizes.nf0 += f2 - f1; // number of interior faces        
    }
    
    Int tstages = common.timeparams.tstages;  
    if (tstages>0) {
        common.DIRKcoeff_c = (dstype*) malloc(tstages*sizeof(dstype));
        common.DIRKcoeff_d = (dstype*) malloc(tstages*tstages*sizeof(dstype));
        common.DIRKcoeff_t = (dstype*) malloc(tstages*sizeof(dstype));
    }
    if (common.timeparams.torder>0) {
        common.BDFcoeff_c = (dstype*) malloc((common.timeparams.torder+1)*sizeof(dstype));
        common.BDFcoeff_t = (dstype*) malloc(sizeof(dstype));
    }    
        
    if (common.mpiProcs>1) { // MPI
        common.meshsizes.ne0 = mesh.elempartpts[0]; // number of interior elements
        common.meshsizes.ne1 = mesh.elempartpts[0]+mesh.elempartpts[1]; // added with number of interface elements
        common.meshsizes.ne2 = mesh.elempartpts[0]+mesh.elempartpts[1]+mesh.elempartpts[2]; // added with number of exterior elements        
        common.sizes.ndof1 = common.grid.npe*common.components.ncu*common.meshsizes.ne1; // number of degrees of freedom
        common.sizes.ndofq1 = common.grid.npe*common.components.ncq*common.meshsizes.ne1; // number of degrees of freedom of q
        common.sizes.ndofw1 = common.grid.npe*common.components.ncw*common.meshsizes.ne1; // number of degrees of freedom of w
        common.sizes.ndofudg1 = common.grid.npe*common.components.nc*common.meshsizes.ne1; // number of degrees of freedom of udg    
        common.sizes.ndofsdg1 = common.grid.npe*common.components.ncs*common.meshsizes.ne1; // number of degrees of freedom of sdg    
        common.sizes.ndofodg1 = common.grid.npe*common.components.nco*common.meshsizes.ne1; // number of degrees of freedom of odg           
        common.sizes.ndofedg1 = common.grid.npe*common.components.nce*common.meshsizes.ne1; // number of degrees of freedom of edg           
               
        common.meshsizes.nbe0 = 0;
        common.meshsizes.nbe1 = 0;
        common.meshsizes.nbe2 = 0;
        common.couplingparams.ncie = 0; // number of coupled interface elements
        for (Int j=0; j<common.meshsizes.nbe; j++) {           
            if (common.eblks[3*j+2] == 0)
                common.meshsizes.nbe0 += 1;
            if (common.eblks[3*j+2] <= 1)
                common.meshsizes.nbe1 += 1;
            if (common.eblks[3*j+2] <= 2)
                common.meshsizes.nbe2 += 1;
            if (common.eblks[3*j+2] == -1)
              common.couplingparams.ncie += common.eblks[3*j+1] - common.eblks[3*j+0] + 1;
        }        
        
        common.meshsizes.nbf0 = mesh.ndims[9]; // number of blocks for faces   
        common.meshsizes.nbf1 = mesh.ndims[10]; // number of blocks for faces   
        
        common.nnbsd = mesh.nsize[4];
        common.nelemsend = mesh.nsize[5];
        common.nelemrecv = mesh.nsize[6];    
        common.nbsd = copyarray(mesh.nbsd,mesh.nsize[4]); 
        common.elemsend = copyarray(mesh.elemsend,mesh.nsize[5]); 
        common.elemrecv = copyarray(mesh.elemrecv,mesh.nsize[6]); 
        common.elemsendpts = copyarray(mesh.elemsendpts,mesh.nsize[7]); 
        common.elemrecvpts = copyarray(mesh.elemrecvpts,mesh.nsize[8]); 
                                
        common.nnbintf = mesh.sznbintf;
        common.nfacesend = mesh.szfacesend;
        common.nfacerecv = mesh.szfacerecv;            
        common.nbintf = copyarray(mesh.nbintf,mesh.sznbintf); 
        common.facesend = copyarray(mesh.facesend,mesh.szfacesend); 
        common.facesendpts = copyarray(mesh.facesendpts,mesh.szfacesendpts); 
        common.facerecv = copyarray(mesh.facerecv,mesh.szfacerecv);         
        common.facerecvpts = copyarray(mesh.facerecvpts,mesh.szfacerecvpts); 
        
#ifdef  HAVE_MPI
        common.requests = (MPI_Request *) malloc( 2*(common.nnbsd + common.nnbintf) * sizeof(MPI_Request) );
        common.statuses = (MPI_Status *) malloc( 2*(common.nnbsd + common.nnbintf) * sizeof(MPI_Status) );     
        if (common.spatialScheme==1) {
          //common.couplingparams.ninterfacefaces = getinterfacefaces(mesh.f2e, common.meshsizes.ne1, common.meshsizes.nf);
          //common.couplingparams.ndofuhatinterface = common.components.ncu*common.grid.npf*common.couplingparams.ninterfacefaces;
        }
#endif        
    }
    else {
        // ---------------------------------------------------------------------------
        // SERIAL BRANCH: mpiProcs == 1 for THIS Exasim group.
        //
        // Note this is reached in MPI builds too -- mpiProcs is the size of the Exasim
        // communicator, not of MPI_COMM_WORLD. A coupled app that splits COMM_WORLD in
        // half and runs at np=2 gives Exasim a ONE-rank group and lands here.
        //
        // Every field the MPI branch sets must be given a value here as well. Several
        // were previously left untouched, and because commonstructT default-initializes
        // (discretization.h:76) they were INDETERMINATE rather than zero -- while being
        // read unconditionally:
        //
        //   nbf0       a loop bound in residual.hpp:579  RuFace(..., 0, nbf0, ...)
        //   nnbintf    loop bound / guard in matvec.hpp:313,372,470,535
        //   nfacesend  same guard, alongside coupledcondition > 0
        //
        // Serial correctness of nbf0 was an accident of fresh heap pages reading as
        // zero: at 0 the two RuFace calls partition the range correctly, and at any
        // garbage value > nbf they swap roles. This is the mirror image of the
        // EXASIM_COMM_LOCAL bug -- that one is invisible when a rank has no neighbour,
        // this one is invisible whenever it has any. A test matrix of np=2 and np=8 has
        // a blind spot at each end.
        // ---------------------------------------------------------------------------
        common.nnbsd = 0;
        common.nelemsend = 0;
        common.nelemrecv = 0;
        // COMPUTED, not zeroed. ncie sizes res.szRi/szKi/szHi (discretization.cpp:558-560)
        // and res.szGi (residualeval.cpp:274), and it is read whenever coupledinterface > 0
        // -- which is exactly the case that reaches this branch: a coupled app that splits
        // COMM_WORLD and hands Exasim a ONE-RANK group still owns -1-tagged interface
        // blocks. Zeroing it here would under-allocate those four buffers rather than fix
        // anything; leaving it unassigned (as before) made the sizes indeterminate.
        common.couplingparams.ncie = 0;
        for (Int j = 0; j < common.meshsizes.nbe; j++)
            if (common.eblks[3*j+2] == -1)
                common.couplingparams.ncie += common.eblks[3*j+1] - common.eblks[3*j+0] + 1;
        // No intra-group halo exchange: no neighbours, nothing to send or receive.
        common.meshsizes.nbf0 = 0;                       // no interior-only face blocks
        common.meshsizes.nbf1 = common.meshsizes.nbf;    // all face blocks are "mine"
        // No cross-model interface exchange from this group either. matvec.hpp guards on
        // (nnbintf>0 && nfacesend>0 && coupledcondition>0); zeroing these makes that
        // guard decide on values rather than on whatever was on the stack.
        common.nnbintf = 0;
        common.nfacesend = 0;
        common.nfacerecv = 0;
#ifdef HAVE_MPI
        // The MPI branch mallocs these; with no exchange the counts passed to MPI_Waitall
        // are 0, but the pointers are still read, so give them a defined value.
        common.requests = nullptr;
        common.statuses = nullptr;
#endif
        common.meshsizes.nbe0 = common.meshsizes.nbe;
        common.meshsizes.nbe1 = common.meshsizes.nbe;
        common.meshsizes.nbe2 = common.meshsizes.nbe;
        common.meshsizes.ne0 = common.meshsizes.ne;
        common.meshsizes.ne1 = common.meshsizes.ne;
        common.meshsizes.ne2 = common.meshsizes.ne;
        common.sizes.ndof1 = common.grid.npe*common.components.ncu*common.meshsizes.ne; // number of degrees of freedom
        common.sizes.ndofq1 = common.grid.npe*common.components.ncq*common.meshsizes.ne; // number of degrees of freedom of q
        common.sizes.ndofw1 = common.grid.npe*common.components.ncw*common.meshsizes.ne; // number of degrees of freedom of w
        common.sizes.ndofudg1 = common.grid.npe*common.components.nc*common.meshsizes.ne; // number of degrees of freedom of udg    
        common.sizes.ndofsdg1 = common.grid.npe*common.components.ncs*common.meshsizes.ne; // number of degrees of freedom of sdg    
        common.sizes.ndofodg1 = common.grid.npe*common.components.nco*common.meshsizes.ne; // number of degrees of freedom of odg                   
        common.sizes.ndofedg1 = common.grid.npe*common.components.nce*common.meshsizes.ne; // number of degrees of freedom of edg                   
    }                
}

template <class T=dstype, class I=Int>
void setresstruct(resstructT<T,I> &res, appstructT<T,I> &app, masterstructT<T,I> &master, meshstructT<T,I> &mesh, Int backend)
{
    using dstype=T;
    Int ncu = app.ndims[AppNdims::ncu];    // number of compoments of (u)
    Int ncq = app.ndims[AppNdims::ncq];    // number of compoments of (q)
    //Int ncp = app.ndims[AppNdims::ncp];    // number of compoments of (p)
    Int nd = master.ndims[0];  // spatial dimension    
    Int npe = master.ndims[5]; // number of nodes on master element    
    Int ne = mesh.ndims[1];    // number of elements in this subdomain 
    Int npf = master.ndims[6]; // number of nodes on master face   
    Int nf = mesh.ndims[2];    // number of elements in this subdomain 
    Int nfe = mesh.ndims[4]; // number of faces per element            
   
    TemplateMalloc(&res.Rq, 2*npe*ncu*nd*ne, backend);   
    TemplateMalloc(&res.Ru, npe*ncu*ne, backend);
    TemplateMalloc(&res.Rh, max(npf*max(ncu,ncq)*nf, npf*nfe*ncu*ne), backend);
    res.szRq = 2*npe*ncu*nd*ne;
    res.szRu = npe*ncu*ne;
    res.szRh = max(npf*max(ncu,ncq)*nf, npf*nfe*ncu*ne);
    
#ifdef HAVE_ENZYME
    TemplateMalloc(&res.dRq, 2*npe*ncu*nd*ne, backend);   
    TemplateMalloc(&res.dRu, npe*ncu*ne, backend);
    TemplateMalloc(&res.dRh, npf*max(ncu,ncq)*nf, backend);
#endif
    
    // set pointers    
    res.Rqe = &res.Rq[0];
    res.Rqf = &res.Rq[0];        
    res.Rue = &res.Ru[0];
    res.Ruf = &res.Ru[0];
    
#ifdef HAVE_ENZYME                        
    res.dRqe = &res.dRq[0];
    res.dRqf = &res.dRq[0];        
    res.dRue = &res.dRu[0];
    res.dRuf = &res.dRu[0];
#endif                   
}

template <class T=dstype, class I=Int>
void settempstruct(tempstructT<T,I> &tmp, appstructT<T,I> &app, masterstructT<T,I> &master, meshstructT<T,I> &mesh, Int backend)
{
    using dstype=T;               
    Int nc = app.ndims[AppNdims::nc]; // number of compoments of (u, q, p)
    Int ncu = app.ndims[AppNdims::ncu];// number of compoments of (u)        
    Int ncq = app.ndims[AppNdims::ncq];    // number of compoments of (q)
    Int nco = app.ndims[AppNdims::nco];// number of compoments of (o)    
    Int ncx = app.ndims[AppNdims::ncx];// number of compoments of (xdg)    
    Int ncw = app.ndims[AppNdims::ncw];// number of compoments of (u)       
    Int nmaterialdb_state = app.materialdb_nstate;
    Int nmaterialdb_prop = app.materialdb_nprop;
    Int nd = master.ndims[0];     // spatial dimension        
    Int npe = master.ndims[5]; // number of nodes on master element
    Int npf = master.ndims[6]; // number of nodes on master face       
    Int nge = master.ndims[7]; // number of gauss points on master element
    Int ngf = master.ndims[8]; // number of gauss poInts on master face
    Int nfe = mesh.ndims[4]; // number of faces per element                        
    Int neb = mesh.ndims[6]; // maximum number of elements per block
    Int nfb = mesh.ndims[8]; // maximum number of faces per block   
    Int ne = mesh.ndims[1]; // number of elements in this subdomain 
    //Int nf = mesh.ndims[2]; // number of faces in this subdomain 
    Int ndofucg = mesh.nsize[12]-1;; //total DOFs for CG field
    Int spatialScheme = app.problem[0];   /* 0: LDG; 1: HDG */
    const auto compositeConfig=exasim::composite::decode(app);
    exasim::composite::validateShape<T>(compositeConfig,app,master);
    if(compositeConfig.enabled)exasim::composite::checkTemporaryCounts(neb,ne,nfb,ndofucg,nge,ngf);


    Int n0 = max(npe*max(nc+ncw,ncx)*neb, npf*(ncu+2*nc+2*ncw)*nfb);                        
    n0 = 2*max(n0, nco*ne*npe);
    Int n1 = max(ncx+2*nd*nd+1, ncu*nd+ncu+ncw+max(nc,ncu*(nd+1)));
    Int n2 = max(ncx+nd+1+nd*(nd-1), ncu+2*ncu*nd+2*nc+2*ncw);    
    Int n3 = max(nge*n1*neb, ngf*n2*nfb);
    n3 = 2*max(n3, ndofucg);
    
    if (spatialScheme == 0) {
        Int n = npe*ncu;
        Int m = npf*nfe*ncu;
        Int nbfb = nfe*neb;

        Int tempn_uhat = npf*nfe*neb*(ncu + nc + nco + ncw);
        Int tempn_uelem = max(npe*neb*nc, nge*(nd+1)*ncu*max(ncu,ncq)*neb);
        n0 = max(n0, tempn_uhat);
        n0 = max(n0, tempn_uelem);

        Int tempg_common = ngf*nfe*neb*(ncu + nc + nco + 2*ncw);
        Int tempg_uelem = nge*neb*
            (ncu*nd + ncu + nc + ncw + ncu*nd*nc +
             ncu*nd*ncw + ncu*nc + ncu*ncw + ncw*nc);
        Int tempg_uhat = tempg_common +
            ngf*nbfb*(ncx + nc + nco + ncw + 2*ncu + nd + ncu*ncu);
        Int tempg_uface_elem = ngf*nfe*neb*
            (ncu + nc + nco + 2*ncw + ncu*nd + ncu*nd*nc +
             ncu*ncu + ncu*nd*ncw + ncw*nc);
        Int tempg_uface_boundary = tempg_common +
            ngf*nbfb*(ncx + nc + nco + ncw + ncu + nd + ncw +
                      ncu + ncu*nc + ncu*ncw + ncu*ncu + ncw*ncu);
        n3 = max(n3, tempg_uelem);
        n3 = max(n3, tempg_uhat);
        n3 = max(n3, tempg_uface_elem);
        n3 = max(n3, tempg_uface_boundary);
    }

    if (spatialScheme > 0) {
      //Int k1 = npe*ncu*npe*ncu*neb + npe*npf*nfe*ncu*ncu*neb + npe*npf*nfe*ncu*ncu*neb + npf*nfe*npf*nfe*ncu*ncu*neb;
      Int k1 = max(npe*ncu*npe*ncu*neb, npf*nfe*npf*nfe*ncu*ncu*neb);
      Int k2 = npf*nfe*neb*ncu + npf*npf*nfe*neb*ncu*ncu + npf*npf*nfe*neb*ncu*ncq + npf*npf*nfe*neb*ncu*ncu;
      Int k3 = npf*ncu*npf*ncu*nfb;
      Int k4 = nge*(nd+1)*ncu*max(ncu,ncq)*neb;       
      n0 = max(n0, k1);
      n0 = max(n0, k2);      
      n0 = max(n0, k3);  
      n0 = max(n0, k4);  

      int nga = nge*neb;
      k1 = nga*ncu*nd + nga*ncu + nga*nc + nga*ncw + nga*ncu*nd*nc + nga*ncu*nd*ncw + nga*ncu*nc + nga*ncu*ncw + nga*ncw*nc; 
      nga = ngf*neb*nfe; 
      k2 = nga*(ncu + nc + nco + ncw + ncw + ncu*nd + ncu*nd*nc + ncu*nd*ncu + ncu*nd*ncw + ncw*nc); 
      n3 = max(n3, k1);
      n3 = max(n3, k2);
    }

#ifdef HAVE_ENZYME
    // Allocate space for primal values, JVP values, and local w sensitivities.
    n0 = max(n0, npe*neb*(ncx + 2*nc + nco + 3*ncw + ncw*nc));
    n0 = max(n0, 2*npf*nfb*(ncu + 2*nc + 2*ncw));
    n3 = max(n3, 2*nge*neb*(ncu*(nd+1) + nc + ncw));
    n3 = max(n3, 2*ngf*nfb*(ncu + 2*nc + 2*ncw + 2*ncu*nd));
    n3 = max(n3, npf*nfb*(ncx + nd + 1 + 2*ncu + 2*nc + nco + 2*ncw));
    n3 = max(n3, npe*neb*(ncw + ncw*ncw));
#endif

    if (nmaterialdb_prop > 0) {
      Int ncwa = ncw - nmaterialdb_prop;
      if (ncwa < 0)
        error("Material database property count exceeds ncw in settempstruct.");

      Int ngaMax = max(npe*neb, max(nge*neb, ngf*nfb*nfe));
      Int npthermo = app.materialdb_porder + 1;
      Int materialValueScratch =
          ngaMax*nmaterialdb_state +
          ngaMax*nmaterialdb_state*(2 + 2*npthermo);
      Int materialValueDaeScratch =
          ngaMax*ncw +
          ngaMax*ncw*ncw +
          ngaMax*ncwa*ncwa;
      Int materialDerivativeScratch =
          ngaMax*ncw +
          ngaMax*ncw*ncw +
          ngaMax*ncwa*ncwa +
          ngaMax*ncw*nc +
          ngaMax*ncwa*nc +
          ngaMax*nmaterialdb_state +
          ngaMax*nmaterialdb_state*nc +
          ngaMax*nmaterialdb_state*ncw +
          ngaMax*nmaterialdb_state*nc +
          ngaMax*nmaterialdb_prop*nmaterialdb_state +
          ngaMax*nmaterialdb_state*(2 + 3*npthermo);
      n3 = max(n3, materialValueScratch);
      n3 = max(n3, materialValueDaeScratch);
      n3 = max(n3, materialDerivativeScratch);
      tmp.sztempi = ngaMax*(nmaterialdb_state + 1);
    }
        
    // RB projection shares this workspace with residual assembly. Small meshes
    // can otherwise provide less storage than its two vectors/two Gram matrices.
    Int rb = max(0, app.problem[16]);
    n0 = max(n0, 2*rb);
    n3 = max(n3, 2*rb*rb);
    exasim::composite::count(uint64_t(n0)+uint64_t(n3),"combined temporary workspace");
    TemplateMalloc(&tmp.tempn, n0+n3, backend); 
    tmp.tempg = &tmp.tempn[n0];
    TemplateMalloc(&tmp.tempi, tmp.sztempi, backend);
    //TemplateMalloc(&tmp.tempg, n3, backend); 
    tmp.sztempn = n0;
    tmp.sztempg = n3;       
#ifdef HAVE_MPI     
    if (spatialScheme == 0) {
      TemplateMalloc(&tmp.buffsend, max(nc,nco)*npe*mesh.nsize[5], backend);
      TemplateMalloc(&tmp.buffrecv, max(nc,nco)*npe*mesh.nsize[6], backend);
      tmp.szbuffsend = max(nc,nco)*npe*mesh.nsize[5];
      tmp.szbuffrecv = max(nc,nco)*npe*mesh.nsize[6];
    }
    else if (spatialScheme == 1) {
      int m = ncu*npf*nfe; 
      int n = max(nc,nco)*npe; // fix bug here
      const Int stride=compositeConfig.enabled ? max(exasim::composite::dimensions(nd).HS+m,npe*max(max(nc,nco),app.problem[11])) : max(m*m+m,n);
      exasim::composite::count(uint64_t(stride)*mesh.nsize[5],"HDG halo send");
      exasim::composite::count(uint64_t(stride)*mesh.nsize[6],"HDG halo receive");
      TemplateMalloc(&tmp.buffsend,stride*mesh.nsize[5],backend);
      TemplateMalloc(&tmp.buffrecv,stride*mesh.nsize[6],backend);
      tmp.szbuffsend=stride*mesh.nsize[5];tmp.szbuffrecv=stride*mesh.nsize[6];
      
      TemplateMalloc(&tmp.bufffacesend, app.nsize[14]*npf*mesh.szfacesend, backend);
      TemplateMalloc(&tmp.bufffacerecv, app.nsize[14]*npf*mesh.szfacerecv, backend);
      tmp.szbufffacesend = app.nsize[14]*npf*mesh.szfacesend;
      tmp.szbufffacerecv = app.nsize[14]*npf*mesh.szfacerecv;
    }
#endif
}

// Initialize a solution from the model's initial conditions.
// This is the "initialize a solution" step, separated from the binary-file reader: the reader
// does pure file-read and raises sol.need*init for any field it could not supply; here we look
// at the discretization (common) to decide WHICH fields exist and HOW to fill them, and call
// the model's init kernels for exactly those. q is intentionally not initialized here -- it is
// derived from u afterwards (operator state). For a restart (all fields read from file) the
// flags are 0 and this is a no-op.
template <class T=dstype, class I=Int>
void initializeSolution(solstructT<T,I> &sol, appstructT<T,I> &app, ExasimDriverABI& driver_abi, commonstructT<T,I> &common)
{
    using dstype=T;
    Int ncx = common.components.ncx;   // coordinate components
    Int nc  = common.components.nc;     // (u, q) components
    Int nco = common.components.nco;    // other/auxiliary components
    Int ncw = common.components.ncw;    // wave/auxiliary components
    Int npe = common.grid.npe;          // nodes per element
    Int ne  = common.meshsizes.ne;      // elements

    if (sol.needudginit) {
        // Use common.timeparams.wave (== app.flag[1], see setcommonstruct) instead of reading
        // app.flag[1] directly: on the GPU path `app` is the device app, so app.flag is a device
        // pointer and a host deref segfaults; common's scalar fields are host-resident on both backends.
        if (common.timeparams.wave==0)  // steady/transient: initialize the primary unknowns u
            InituDriver(sol.udg, sol.xdg, driver_abi, app, ncx, nc, npe, ne, 0);
        else                 // wave problem: initialize the packed (u, q) directly
            InitudgDriver(sol.udg, sol.xdg, driver_abi, app, ncx, nc, npe, ne, 0);
    }
    if (sol.needodginit)
        InitodgDriver(sol.odg, sol.xdg, driver_abi, app, ncx, nco, npe, ne, 0);
    if (sol.needwdginit)
        InitwdgDriver(sol.wdg, sol.xdg, driver_abi, app, ncx, ncw, npe, ne, 0);
}

// Runtime app context (porder per master element + comm = [mpirank, mpiprocs]) that is NOT
// serialized with the app struct -- it is derived from the master element and the MPI context.
// Single source of truth shared by the file path (readInput, readbinaryfiles.cpp) and the
// in-memory path (cpuInitInMemory, discretization_inmemory.hpp), so a new derived app field is
// added in exactly one place. buildConn dereferences app.comm[1], so this must run before it.
template <class T=dstype, class I=Int>
void setAppRuntimeContext(appstructT<T,I> &app, const masterstructT<T,I> &master, Int mpirank, Int mpiprocs)
{
    using dstype=T;
    Int nd = master.ndims[0];
    app.porder = (Int*) malloc(nd*sizeof(Int));
    app.szporder = nd;
    for (Int i=0; i<nd; i++) app.porder[i] = master.ndims[3];
    app.comm = (Int*) malloc(2*sizeof(Int));
    app.comm[0] = mpirank;
    app.comm[1] = mpiprocs;
    app.szcomm = 2;
}

// Shared post-read setup: everything cpuInit does after readInput (allocate res/tmp, derive
// common, build shape products + face maps, allocate sol scratch). Factored out so the
// in-memory path (Preprocessed -> structs already populated) reuses it without reading files.
template <class T=dstype, class I=Int>
void cpuInitSetup(solstructT<T,I> &sol, resstructT<T,I> &res, appstructT<T,I> &app, masterstructT<T,I> &master,
        meshstructT<T,I> &mesh, tempstructT<T,I> &tmp, commonstructT<T,I> &common,
        string filein, string fileout, Int mpiprocs, Int mpirank, Int fileoffset, Int omprank)
{
    using dstype=T;
    if (mpirank==0) printf("Set res struct... \n");    
    setresstruct(res, app, master, mesh, 0);
    
    if (mpirank==0) printf("Set temp struct... \n");    
    settempstruct(tmp, app, master, mesh, 0);    
        
    if (mpirank==0) printf("Run IsMeshCurved... \n");    
    int curvedmesh = IsMeshCurved(sol, app, master, mesh, tmp);
    if (mpirank==0) printf("IsMeshCurved = %d \n",curvedmesh);        
    
    if (mpirank==0) printf("Set common struct... \n");
    setcommonstruct(common, app, master, mesh, filein, fileout, curvedmesh, fileoffset);
    common.cublasHandle = 0;
    common.eventHandle = 0;
    if (mpirank==0) printf("Finish setting common struct... \n");
    // NB: model initial conditions are NOT computed here. cpuInit only reads/allocates and
    // raises sol.need*init; the discretization constructor runs initializeSolution() once the
    // data is in its final execution space (host on CPU, device after the GPU copy), so the
    // single Kokkos init path (KokkosInitu) serves both backends -- no host-loop duplication.

    if (common.spatialScheme >= 0) {
      int nd = common.grid.nd;
      int npe = common.grid.npe;
      int nge = common.grid.nge;
      master.shapegwdotshapeg = (dstype*) malloc (sizeof (dstype)*npe*npe*nge*(nd+1));      
      master.szshapegwdotshapeg = npe*npe*nge*(nd+1);
      for (int d=0; d<nd+1; d++) {
        for (int g=0; g<nge; g++) {
          for (int i=0; i<npe; i++) {
            for (int j=0; j<npe; j++) {            
              master.shapegwdotshapeg[j+i*npe+g*npe*npe+d*npe*npe*nge] = master.shapegw[j+g*npe+d*npe*nge]*master.shapegt[g+i*nge];              
            }            
          }
        }
      }      
      int npf = common.grid.npf;
      int ngf = common.grid.ngf;
      master.shapfgwdotshapfg = (dstype*) malloc (sizeof (dstype)*npf*npf*ngf*nd);
      master.szshapfgwdotshapfg = npf*npf*ngf*nd;
      for (int d=0; d<nd; d++) {
        for (int g=0; g<ngf; g++) {
          for (int i=0; i<npf; i++) {
            for (int j=0; j<npf; j++) {            
              master.shapfgwdotshapfg[j+i*npf+g*npf*npf+d*npf*npf*ngf] = master.shapfgw[j+g*npf+d*npf*ngf]*master.shapfgt[g+i*ngf]; // fix bug here             
            }            
          }
        }
      }              
    }

    if (common.spatialScheme > 0) {
      // if (common.nelemsend>0) {
      //     mesh.interfacefaces = (Int*) malloc (sizeof (Int)*common.nelemsend);          
      //     int n = getsubdomaininterfaces(mesh.interfacefaces, mesh.f2e, common.meshsizes.ne1, common.meshsizes.nf);
      //     if (n != common.nelemsend) error("Number of interfaces mismatch");
      // }
      
      Int nf = common.meshsizes.nf;
      Int ne = common.meshsizes.ne;
      Int nfe = common.meshsizes.nfe;
      mesh.e2f = (Int*) malloc (sizeof (Int)*nfe*ne);
      mesh.f2f = (Int*) malloc (sizeof (Int)*2*(nfe-1)*nf);
      mesh.f2l = (Int*) malloc (sizeof (Int)*2*(nfe-1)*nf);
      mke2f(mesh.e2f, mesh.f2e, nf, nfe, ne);
      mkf2f(mesh.f2f, mesh.f2l, mesh.f2e, mesh.e2f, nf, nfe, ne);       
      
//       for (int i = 0; i < common.nelemsend; i++) {
//         int esend = common.elemsend[i];
//         int erecv = common.elemrecv[i];
//         for (int j = 0; j < nfe; j++) 
//           for (int k = 0; k < nfe; k++) {
//             if (mesh.e2f[j + nfe*esend] == mesh.e2f[k + nfe*erecv]) {
//               int f = mesh.e2f[j + nfe*esend];
//               printf("%d %d %d %d %d %d %d %d %d %d %d ", common.mpiRank, i, esend, j, erecv, k, f, mesh.f2e[0 + 4*f], mesh.f2e[1 + 4*f], mesh.f2e[2 + 4*f], mesh.f2e[3 + 4*f]);
//               for (int l = 0; l< 2*(nfe-1); l++)
//                 printf("%d ", mesh.f2f[l + 2*(nfe-1)*f]);
//               printf("\n");
//             }
//         }
//       }
      
//       int n = getsubdomaininterfaces(mesh.f2e, common.meshsizes.ne1, common.meshsizes.nf);
//       int *interfacefaces = (Int*) malloc (sizeof (Int)*n);          
//       getsubdomaininterfaces(interfacefaces, mesh.f2e, common.meshsizes.ne1, common.meshsizes.nf);
//       print2iarray(interfacefaces, 1, n);
//       print2iarray(mesh.f2e, 4, n);
//       print2iarray(mesh.f2f, 2*(nfe-1), n);
//       print2iarray(mesh.f2l, 2*(nfe-1), n);
//       CPUFREE(interfacefaces);      
      
//       print2iarray(mesh.f2e, 4, nf);
//       print2iarray(mesh.e2f, nfe, ne);
//       print2iarray(mesh.f2f, 2*(nfe-1), nf);
//       print2iarray(mesh.f2l, 2*(nfe-1), nf);
//      CPUFREE(e2f);      
    }

    if (common.components.ncs>0) {
        // initialize source term
        Int N = common.grid.npe*common.components.ncs*common.meshsizes.ne;
        sol.sdg = (dstype*) malloc (sizeof (dstype)*N);        
        for (Int i=0; i<N; i++)
            sol.sdg[i] = 0.0;               
        sol.sdgg = (dstype*) malloc (sizeof (dstype)*common.grid.nge*common.components.ncs*common.meshsizes.ne);     
        sol.szsdg = N;
        sol.szsdgg = common.grid.nge*common.components.ncs*common.meshsizes.ne;
    }            
    
    if (common.components.ncw>0) {        
        Int N = common.grid.npe*common.components.ncw*common.meshsizes.ne;
        sol.wsrc = (dstype*) malloc (sizeof (dstype)*N);
        sol.szwsrc = N;
        for (Int i=0; i<N; i++)
            sol.wsrc[i] = 0.0;               
        if (common.timeparams.dae_steps>0) {
            sol.wdual = (dstype*) malloc (sizeof (dstype)*N);
            sol.szwdual = N;
        }
    }
    
    if (common.outputparams.compudgavg>0) {
        sol.udgavg = (dstype*) malloc (sizeof (dstype)*(common.grid.npe*common.components.nc*common.meshsizes.ne1+1));  
        sol.szudgavg = common.grid.npe*common.components.nc*common.meshsizes.ne1+1;
    }
    
    if (common.sizes.ndofbou>0) {
        sol.bouudgavg = (dstype*) malloc (sizeof (dstype)*(common.sizes.ndofbou*common.components.nc+1));  
        if (common.components.ncw > 0) sol.bouwdgavg = (dstype*) malloc (sizeof (dstype)*(common.sizes.ndofbou*common.components.ncw+1));  
        sol.bouuhavg = (dstype*) malloc (sizeof (dstype)*(common.sizes.ndofbou*common.components.ncu+1));                
    }

#ifdef HAVE_ENZYME
    // File-backed and in-memory construction share this host setup path.
    const Int adNodes = common.grid.npe*common.meshsizes.ne;
    if (!sol.dudg) sol.dudg = (dstype*) malloc(sizeof(dstype)*adNodes*common.components.nc);
    if (!sol.dodg && common.components.nco>0)
        sol.dodg = (dstype*) malloc(sizeof(dstype)*adNodes*common.components.nco);
    if (!sol.dwdg && common.components.ncw>0)
        sol.dwdg = (dstype*) malloc(sizeof(dstype)*adNodes*common.components.ncw);
    cpuArraySetValue(sol.dudg, zero, adNodes*common.components.nc);
    cpuArraySetValue(sol.dodg, zero, adNodes*common.components.nco);
    cpuArraySetValue(sol.dwdg, zero, adNodes*common.components.ncw);
#endif

    // allocate memory for uh
    if (!app.read_uh) {
    sol.uh = (dstype*) calloc (common.grid.npf*common.components.ncu*common.meshsizes.nf, sizeof(dstype));
    }
    sol.szuh = common.grid.npf*common.components.ncu*common.meshsizes.nf;
    
    #ifdef HAVE_ENZYME
        sol.duh = (dstype*) malloc (sizeof (dstype)*common.grid.npf*common.components.ncu*common.meshsizes.nf);
    #endif
    //sol.uhg = (dstype*) malloc (sizeof (dstype)*common.grid.ngf*common.components.ncu*common.meshsizes.nf);
    //sol.udgg = (dstype*) malloc (sizeof (dstype)*common.grid.nge*common.components.nc*common.meshsizes.ne);
    if (common.components.nco>0) {
        sol.odgg = (dstype*) malloc (sizeof (dstype)*common.grid.nge*common.components.nco*common.meshsizes.ne);
        sol.og1 = (dstype*) malloc (sizeof (dstype)*common.grid.ngf*common.components.nco*common.meshsizes.nf);
        sol.og2 = (dstype*) malloc (sizeof (dstype)*common.grid.ngf*common.components.nco*common.meshsizes.nf);
        sol.szodgg = common.grid.nge*common.components.nco*common.meshsizes.ne;
        sol.szog1 = common.grid.ngf*common.components.nco*common.meshsizes.nf;
        sol.szog2 = common.grid.ngf*common.components.nco*common.meshsizes.nf;
        
        #ifdef HAVE_ENZYME
            sol.dodgg = (dstype*) malloc (sizeof (dstype)*common.grid.nge*common.components.nco*common.meshsizes.ne);
            cpuArraySetValue(sol.dodgg, zero, common.grid.nge*common.components.nco*common.meshsizes.ne);
            sol.dog1 = (dstype*) malloc (sizeof (dstype)*common.grid.ngf*common.components.nco*common.meshsizes.nf);
            cpuArraySetValue(sol.dog1, zero, common.grid.ngf*common.components.nco*common.meshsizes.nf);
            sol.dog2 = (dstype*) malloc (sizeof (dstype)*common.grid.ngf*common.components.nco*common.meshsizes.nf);
            cpuArraySetValue(sol.dog2, zero, common.grid.ngf*common.components.nco*common.meshsizes.nf);
        #endif
    }
            
    if (mpirank==0) printf("Precompute index arrays... \n");    
    //mesh.index = (Int*) malloc (sizeof (Int)*(1024));            
    
    // allocate memory 
    mesh.findxdg1 = (Int*) malloc (sizeof (Int)*common.grid.npf*common.components.ncx*common.meshsizes.nf);
    mesh.findxdgp = (Int*) malloc (sizeof (Int)*(common.meshsizes.nbf+1));
    mesh.findudg1 = (Int*) malloc (sizeof (Int)*common.grid.npf*common.components.nc*common.meshsizes.nf);
    mesh.findudg2 = (Int*) malloc (sizeof (Int)*common.grid.npf*common.components.nc*common.meshsizes.nf);
    mesh.findudgp = (Int*) malloc (sizeof (Int)*(common.meshsizes.nbf+1));
    mesh.eindudg1 = (Int*) malloc (sizeof (Int)*common.grid.npe*common.components.nc*common.meshsizes.ne);
    mesh.eindudgp = (Int*) malloc (sizeof (Int)*(common.meshsizes.nbe+1));
    
    mesh.szfindxdg1 = common.grid.npf*common.components.ncx*common.meshsizes.nf;
    mesh.szfindxdgp = (common.meshsizes.nbf+1);
    mesh.szfindudg1 = common.grid.npf * common.components.nc * common.meshsizes.nf;
    mesh.szfindudg2 = common.grid.npf * common.components.nc * common.meshsizes.nf;
    mesh.szfindudgp = common.meshsizes.nbf + 1;
    mesh.szeindudg1 = common.grid.npe * common.components.nc * common.meshsizes.ne;
    mesh.szeindudgp = common.meshsizes.nbe + 1;
            
    faceperm1(mesh.findxdg1, mesh.findxdgp, mesh.facecon, mesh.fblks,
             common.grid.npf, common.components.ncx, common.grid.npe, common.components.ncx, common.meshsizes.nbf);
    faceperm(mesh.findudg1, mesh.findudg2, mesh.findudgp, mesh.facecon, mesh.fblks,
             common.grid.npf, common.components.nc, common.grid.npe, common.components.nc, common.meshsizes.nbf);
    elemperm(mesh.eindudg1, mesh.eindudgp, mesh.eblks, 
             common.grid.npe, common.components.nc, common.components.nc, common.meshsizes.nbe);   
    
    if (common.nelemsend>0) {
        Int bsz = common.grid.npe*common.components.ncu;
        Int nudg = common.grid.npe*common.components.nc;
        mesh.elemsendind = (Int*) malloc (sizeof (Int)*bsz*common.nelemsend);                        
        mesh.szelemsendind = bsz*common.nelemsend;
        for (Int i=0; i<common.nelemsend; i++)
            for (Int j=0; j<bsz; j++) 
                mesh.elemsendind[bsz*i+j] = nudg*common.elemsend[i] + j;            
      
        bsz = common.grid.npe*common.physicsparams.ncAV;
        nudg = common.grid.npe*common.physicsparams.ncAV;
        mesh.elemsendodg = (Int*) malloc (sizeof (Int)*bsz*common.nelemsend);
        mesh.szelemsendodg = bsz*common.nelemsend;
        for (Int i=0; i<common.nelemsend; i++)
            for (Int j=0; j<bsz; j++)
                mesh.elemsendodg[bsz*i+j] = nudg*common.elemsend[i] + j;
       
        bsz = common.grid.npe*common.components.nc;
        nudg = common.grid.npe*common.components.nc;
        mesh.elemsendudg = (Int*) malloc (sizeof (Int)*bsz*common.nelemsend);
        mesh.szelemsendudg = bsz*common.nelemsend;
        for (Int i=0; i<common.nelemsend; i++)
            for (Int j=0; j<bsz; j++)
                mesh.elemsendudg[bsz*i+j] = nudg*common.elemsend[i] + j;

    }
    
    if (common.nelemrecv>0) {
        Int bsz = common.grid.npe*common.components.ncu;
        Int nudg = common.grid.npe*common.components.nc;
        mesh.elemrecvind = (Int*) malloc (sizeof (Int)*bsz*common.nelemrecv);                        
        mesh.szelemrecvind = bsz*common.nelemrecv;
        for (Int i=0; i<common.nelemrecv; i++)
            for (Int j=0; j<bsz; j++) 
                mesh.elemrecvind[bsz*i+j] = nudg*common.elemrecv[i] + j;            
    
        bsz = common.grid.npe*common.physicsparams.ncAV;
        nudg = common.grid.npe*common.physicsparams.ncAV;
        mesh.elemrecvodg = (Int*) malloc (sizeof (Int)*bsz*common.nelemrecv);
        mesh.szelemrecvodg = bsz*common.nelemrecv;
        for (Int i=0; i<common.nelemrecv; i++)
            for (Int j=0; j<bsz; j++)
                mesh.elemrecvodg[bsz*i+j] = nudg*common.elemrecv[i] + j;  
    
        bsz = common.grid.npe*common.components.nc;
        nudg = common.grid.npe*common.components.nc;
        mesh.elemrecvudg = (Int*) malloc (sizeof (Int)*bsz*common.nelemrecv);
        mesh.szelemrecvudg = bsz*common.nelemrecv;
        for (Int i=0; i<common.nelemrecv; i++)
            for (Int j=0; j<bsz; j++)
                mesh.elemrecvudg[bsz*i+j] = nudg*common.elemrecv[i] + j;
    }            
    
    if (mpirank==0) {
        //print2darray(app.physicsparam,1,app.nsize[6]); 
        printf("finish cpuInit... \n");
    }
}

template <class T=dstype, class I=Int>
void cpuInit(solstructT<T,I> &sol, resstructT<T,I> &res, appstructT<T,I> &app, ExasimDriverABI& driver_abi, masterstructT<T,I> &master,
        meshstructT<T,I> &mesh, tempstructT<T,I> &tmp, commonstructT<T,I> &common,
        string filein, string fileout, Int mpiprocs, Int mpirank, Int fileoffset, Int omprank,
        const std::vector<T>* physicsparamOverride = nullptr,
        ExasimExecutionMode mode = ExasimExecutionMode::Solve)
{
    using dstype=T;
     
    if (mpirank==0)
        printf("Reading data from binary files \n");
    readInput(app, driver_abi, master, mesh, sol, filein, mpiprocs, mpirank, fileoffset, omprank,
              physicsparamOverride, mode);
    exasim::interfacepartition::build_runtime_interface_partition(app, master, mesh, sol,
            mpiprocs, mpirank, fileoffset);
    
    if (mpirank==0)
        printf("Finish reading data from binary files \n");
    
//     if (mpiprocs != app.ndims[AppNdims::mpiprocs]) {
//         if (mpirank==0) {
//             printf("# processors = %d, # subdomains = %d\n", mpiprocs, app.ndims[AppNdims::mpiprocs]);
//             error("Number of MPI processes is incorrect\n");
//         }
//     }
         
    // offset facecon
//     for (Int i=0; i<mesh.nsize[1]; i++)
//         mesh.facecon[i] = mesh.facecon[i] - 1;
                
//     if (mpiprocs > 1) {
//         // offset nbsd
//         for (Int i=0; i<mesh.nsize[4]; i++)
//             mesh.nbsd[i] = mesh.nbsd[i] - 1;
// 
//         // offset elemsend
//         for (Int i=0; i<mesh.nsize[5]; i++)
//             mesh.elemsend[i] = mesh.elemsend[i] - 1;
// 
//         // offset elemrecv
//         for (Int i=0; i<mesh.nsize[6]; i++)
//             mesh.elemrecv[i] = mesh.elemrecv[i] - 1;
//     }
            
    // post-read setup (allocate/derive everything from the now-populated structs)
    cpuInitSetup(sol, res, app, master, mesh, tmp, common, filein, fileout,
                 mpiprocs, mpirank, fileoffset, omprank);
}

#ifdef HAVE_GPU

template <class T=dstype, class I=Int>
void devappstruct(appstructT<T,I> &dapp, appstructT<T,I> &app, ExasimDriverABI& driver_abi, commonstructT<T,I> &common)
{
    using dstype=T;        
    TemplateMalloc(&dapp.nsize, app.lsize[0], common.backend);
    TemplateMalloc(&dapp.ndims, app.nsize[0], common.backend);
    TemplateMalloc(&dapp.flag, app.nsize[1], common.backend);    
    TemplateMalloc(&dapp.problem, app.nsize[2], common.backend);    
    TemplateMalloc(&dapp.uinf, app.nsize[3], common.backend);    
    TemplateMalloc(&dapp.dt, app.nsize[4], common.backend);    
    TemplateMalloc(&dapp.factor, app.nsize[5], common.backend);    
    TemplateMalloc(&dapp.physicsparam, app.nsize[6], common.backend);    
    TemplateMalloc(&dapp.solversparam, app.nsize[7], common.backend);  
    TemplateMalloc(&dapp.tau, app.nsize[8], common.backend);  
    TemplateMalloc(&dapp.stgdata, app.nsize[9], common.backend);  
    TemplateMalloc(&dapp.stgparam, app.nsize[10], common.backend);  
    TemplateMalloc(&dapp.stgib, app.nsize[11], common.backend);  
    TemplateMalloc(&dapp.vindx, app.nsize[12], common.backend);  
    TemplateMalloc(&dapp.dae_dt, app.nsize[13], common.backend);  
    TemplateMalloc(&dapp.interfacefluxmap, app.nsize[14], common.backend);  
    TemplateMalloc(&dapp.avparam, app.nsize[15], common.backend);  
    TemplateMalloc(&dapp.avfilterparam, app.szavfilterparam, common.backend);
    TemplateMalloc(&dapp.meshadaptparam, app.szmeshadaptparam, common.backend);
    TemplateMalloc(&dapp.meshadaptbcs, app.szmeshadaptbcs, common.backend);
    TemplateMalloc(&dapp.distanceboundaryconditions, app.szdistanceboundaryconditions, common.backend);
    TemplateMalloc(&dapp.materialdb_elementcounts, app.szmaterialdb_elementcounts, common.backend);
    TemplateMalloc(&dapp.materialdb_ncgi, app.szmaterialdb_ncgi, common.backend);
    TemplateMalloc(&dapp.materialdb_gridoffset, app.szmaterialdb_gridoffset, common.backend);
    TemplateMalloc(&dapp.materialdb_elemoffset, app.szmaterialdb_elemoffset, common.backend);
    TemplateMalloc(&dapp.materialdb_statecoords, app.szmaterialdb_statecoords, common.backend);
    TemplateMalloc(&dapp.materialdb_propvalues, app.szmaterialdb_propvalues, common.backend);
    TemplateMalloc(&dapp.materialdb_gridcoords, app.szmaterialdb_gridcoords, common.backend);
    TemplateMalloc(&dapp.materialdb_elemcoords, app.szmaterialdb_elemcoords, common.backend);
    
    TemplateCopytoDevice( dapp.nsize, app.nsize, app.lsize[0], common.backend );      
    TemplateCopytoDevice( dapp.ndims, app.ndims, app.nsize[0], common.backend );      
    TemplateCopytoDevice( dapp.flag, app.flag, app.nsize[1], common.backend );      
    TemplateCopytoDevice( dapp.problem, app.problem, app.nsize[2], common.backend );      
    TemplateCopytoDevice( dapp.uinf, app.uinf, app.nsize[3], common.backend );      
    TemplateCopytoDevice( dapp.dt, app.dt, app.nsize[4], common.backend );      
    TemplateCopytoDevice( dapp.factor, app.factor, app.nsize[5], common.backend );      
    TemplateCopytoDevice( dapp.physicsparam, app.physicsparam, app.nsize[6], common.backend );      
    TemplateCopytoDevice( dapp.solversparam, app.solversparam, app.nsize[7], common.backend );          
    TemplateCopytoDevice( dapp.tau, app.tau, app.nsize[8], common.backend );          
    TemplateCopytoDevice( dapp.stgdata, app.stgdata, app.nsize[9], common.backend );          
    TemplateCopytoDevice( dapp.stgparam, app.stgparam, app.nsize[10], common.backend );          
    TemplateCopytoDevice( dapp.stgib, app.stgib, app.nsize[11], common.backend );   
    TemplateCopytoDevice( dapp.vindx, app.vindx, app.nsize[12], common.backend );   
    TemplateCopytoDevice( dapp.dae_dt, app.dae_dt, app.nsize[13], common.backend );   
    TemplateCopytoDevice( dapp.interfacefluxmap, app.interfacefluxmap, app.nsize[14], common.backend );   
    TemplateCopytoDevice( dapp.avparam, app.avparam, app.nsize[15], common.backend );   
    TemplateCopytoDevice( dapp.avfilterparam, app.avfilterparam, app.szavfilterparam, common.backend );
    TemplateCopytoDevice( dapp.meshadaptparam, app.meshadaptparam, app.szmeshadaptparam, common.backend );
    TemplateCopytoDevice( dapp.meshadaptbcs, app.meshadaptbcs, app.szmeshadaptbcs, common.backend );
    TemplateCopytoDevice(dapp.distanceboundaryconditions, app.distanceboundaryconditions,
                         app.szdistanceboundaryconditions, common.backend);
    TemplateCopytoDevice( dapp.materialdb_elementcounts, app.materialdb_elementcounts, app.szmaterialdb_elementcounts, common.backend );
    TemplateCopytoDevice( dapp.materialdb_ncgi, app.materialdb_ncgi, app.szmaterialdb_ncgi, common.backend );
    TemplateCopytoDevice( dapp.materialdb_gridoffset, app.materialdb_gridoffset, app.szmaterialdb_gridoffset, common.backend );
    TemplateCopytoDevice( dapp.materialdb_elemoffset, app.materialdb_elemoffset, app.szmaterialdb_elemoffset, common.backend );
    TemplateCopytoDevice( dapp.materialdb_statecoords, app.materialdb_statecoords, app.szmaterialdb_statecoords, common.backend );
    TemplateCopytoDevice( dapp.materialdb_propvalues, app.materialdb_propvalues, app.szmaterialdb_propvalues, common.backend );
    TemplateCopytoDevice( dapp.materialdb_gridcoords, app.materialdb_gridcoords, app.szmaterialdb_gridcoords, common.backend );
    TemplateCopytoDevice( dapp.materialdb_elemcoords, app.materialdb_elemcoords, app.szmaterialdb_elemcoords, common.backend );
    
    dapp.szflag = app.nsize[1];
    dapp.szproblem = app.nsize[2];
    dapp.szuinf = app.nsize[3];
    dapp.szdt = app.nsize[4];
    dapp.szfactor = app.nsize[5];
    dapp.szphysicsparam = app.nsize[6];
    dapp.szsolversparam = app.nsize[7];
    dapp.sztau = app.nsize[8];
    dapp.szstgdata = app.nsize[9];
    dapp.szstgparam = app.nsize[10];
    dapp.szstgib = app.nsize[11];
    dapp.szvindx = app.nsize[12];
    dapp.szdae_dt = app.nsize[13];
    dapp.szinterfacefluxmap = app.nsize[14];
    dapp.szavparam = app.nsize[15];
    dapp.szavfilterparam = app.szavfilterparam;
    dapp.szmeshadaptparam = app.szmeshadaptparam;
    dapp.szmeshadaptbcs = app.szmeshadaptbcs;
    dapp.szdistanceboundaryconditions = app.szdistanceboundaryconditions;
    dapp.materialdb_nstate = app.materialdb_nstate;
    dapp.materialdb_nprop = app.materialdb_nprop;
    dapp.materialdb_porder = app.materialdb_porder;
    dapp.materialdb_elemtype = app.materialdb_elemtype;
    dapp.materialdb_npe = app.materialdb_npe;
    dapp.materialdb_ne = app.materialdb_ne;
    dapp.szmaterialdb_elementcounts = app.szmaterialdb_elementcounts;
    dapp.szmaterialdb_ncgi = app.szmaterialdb_ncgi;
    dapp.szmaterialdb_gridoffset = app.szmaterialdb_gridoffset;
    dapp.szmaterialdb_elemoffset = app.szmaterialdb_elemoffset;
    dapp.szmaterialdb_statecoords = app.szmaterialdb_statecoords;
    dapp.szmaterialdb_propvalues = app.szmaterialdb_propvalues;
    dapp.szmaterialdb_gridcoords = app.szmaterialdb_gridcoords;
    dapp.szmaterialdb_elemcoords = app.szmaterialdb_elemcoords;
    
    Int ncu, ncq, ncw;
    ncu = app.ndims[AppNdims::ncu];// number of compoments of (u)
    ncq = app.ndims[AppNdims::ncq];// number of compoments of (q)
    ncw = app.ndims[AppNdims::ncw];// number of compoments of (w)    
    if (ncu>0) {
        TemplateMalloc(&dapp.fc_u, ncu, common.backend); 
        TemplateCopytoDevice( dapp.fc_u, app.fc_u, ncu, common.backend );          
        TemplateMalloc(&dapp.dtcoef_u, ncu, common.backend); 
        TemplateCopytoDevice( dapp.dtcoef_u, app.dtcoef_u, ncu, common.backend );          
    }        
    if (ncq>0) {
        TemplateMalloc(&dapp.fc_q, ncq, common.backend); 
        TemplateCopytoDevice( dapp.fc_q, app.fc_q, ncq, common.backend );           
        TemplateMalloc(&dapp.dtcoef_q, ncq, common.backend); 
        TemplateCopytoDevice( dapp.dtcoef_q, app.dtcoef_q, ncq, common.backend );          
    }        
    if (ncw>0) {
        TemplateMalloc(&dapp.fc_w, ncw, common.backend); 
        TemplateCopytoDevice( dapp.fc_w, app.fc_w, ncw, common.backend );          
        TemplateMalloc(&dapp.dtcoef_w, ncw, common.backend); 
        TemplateCopytoDevice( dapp.dtcoef_w, app.dtcoef_w, ncw, common.backend );          
    }                    
}

template <class T=dstype, class I=Int>
void devsolstruct(solstructT<T,I> &dsol, solstructT<T,I> &sol, commonstructT<T,I> &common)
{
    using dstype=T;    
    TemplateMalloc(&dsol.nsize, sol.lsize[0], common.backend);
    TemplateMalloc(&dsol.ndims, sol.nsize[0], common.backend);
    TemplateMalloc(&dsol.xdg, sol.nsize[1], common.backend);    
    TemplateMalloc(&dsol.udg, sol.nsize[2], common.backend);    
    //TemplateMalloc(&dsol.uh, sol.nsize[3], common.backend);    
    TemplateMalloc(&dsol.odg, sol.nsize[3], common.backend);          
    TemplateMalloc(&dsol.wdg, sol.nsize[4], common.backend);
    // Host-side extent is also needed by trial snapshots; nsize on the device
    // cannot be dereferenced there. Preserve the entire allocation (incl. halos).
    dsol.szudg = sol.nsize[2];
    dsol.szwdg = sol.nsize[4];

    #ifdef HAVE_ENZYME
    TemplateMalloc(&dsol.dudg, sol.nsize[2], common.backend);    
    //TemplateMalloc(&dsol.uh, sol.nsize[3], common.backend);    
    TemplateMalloc(&dsol.dodg, sol.nsize[3], common.backend);          
    TemplateMalloc(&dsol.dwdg, sol.nsize[4], common.backend);
    #endif          
    
    TemplateCopytoDevice( dsol.nsize, sol.nsize, sol.lsize[0], common.backend );          
    TemplateCopytoDevice( dsol.ndims, sol.ndims, sol.nsize[0], common.backend );      
    TemplateCopytoDevice( dsol.xdg, sol.xdg, sol.nsize[1], common.backend );      
    TemplateCopytoDevice( dsol.udg, sol.udg, sol.nsize[2], common.backend );      
    //TemplateCopytoDevice( dsol.uh, sol.uh, sol.nsize[3], common.backend );      
    TemplateCopytoDevice( dsol.odg, sol.odg, sol.nsize[3], common.backend );      
    TemplateCopytoDevice( dsol.wdg, sol.wdg, sol.nsize[4], common.backend );   

    #ifdef HAVE_ENZYME
    TemplateCopytoDevice( dsol.dudg, sol.dudg, sol.nsize[2], common.backend );   
    //CHECK( cudaMemcpy( dsol.uh, sol.uh, sol.nsize[3]*sizeof(dstype), cudaMemcpyHostToDevice ) );      
    TemplateCopytoDevice( dsol.dodg, sol.dodg, sol.nsize[3], common.backend );   
    TemplateCopytoDevice( dsol.dwdg, sol.dwdg, sol.nsize[4], common.backend );
    #endif
}

template <class T=dstype, class I=Int>
void devmasterstruct(masterstructT<T,I> &dmaster, masterstructT<T,I> &master, commonstructT<T,I> &common)
{
    using dstype=T;    
    TemplateMalloc(&dmaster.nsize, master.lsize[0], common.backend);
    TemplateMalloc(&dmaster.ndims, master.nsize[0], common.backend);
    TemplateMalloc(&dmaster.shapegt, master.nsize[1], common.backend);    
    TemplateMalloc(&dmaster.shapegw, master.nsize[2], common.backend);    
    TemplateMalloc(&dmaster.shapfgt, master.nsize[3], common.backend);    
    TemplateMalloc(&dmaster.shapfgw, master.nsize[4], common.backend);    
    TemplateMalloc(&dmaster.shapent, master.nsize[5], common.backend);    
    TemplateMalloc(&dmaster.shapen, master.nsize[6], common.backend);    
    TemplateMalloc(&dmaster.shapfnt, master.nsize[7], common.backend);    
    TemplateMalloc(&dmaster.shapfn, master.nsize[8], common.backend);        
    TemplateMalloc(&dmaster.xpe, master.nsize[9], common.backend);    
    TemplateMalloc(&dmaster.gpe, master.nsize[10], common.backend);    
    TemplateMalloc(&dmaster.gwe, master.nsize[11], common.backend);    
    TemplateMalloc(&dmaster.xpf, master.nsize[12], common.backend);    
    TemplateMalloc(&dmaster.gpf, master.nsize[13], common.backend);    
    TemplateMalloc(&dmaster.gwf, master.nsize[14], common.backend);    
    TemplateMalloc(&dmaster.shap1dgt, master.nsize[15], common.backend);    
    TemplateMalloc(&dmaster.shap1dgw, master.nsize[16], common.backend);    
    TemplateMalloc(&dmaster.shap1dnt, master.nsize[17], common.backend);    
    TemplateMalloc(&dmaster.shap1dnl, master.nsize[18], common.backend);    
    TemplateMalloc(&dmaster.xp1d, master.nsize[19], common.backend);    
    TemplateMalloc(&dmaster.gp1d, master.nsize[20], common.backend);    
    TemplateMalloc(&dmaster.gw1d, master.nsize[21], common.backend);    
    
    TemplateCopytoDevice( dmaster.nsize, master.nsize, master.lsize[0], common.backend);    
    TemplateCopytoDevice( dmaster.ndims, master.ndims, master.nsize[0], common.backend );      
    TemplateCopytoDevice( dmaster.shapegt, master.shapegt, master.nsize[1], common.backend );      
    TemplateCopytoDevice( dmaster.shapegw, master.shapegw, master.nsize[2], common.backend );      
    TemplateCopytoDevice( dmaster.shapfgt, master.shapfgt, master.nsize[3], common.backend );      
    TemplateCopytoDevice( dmaster.shapfgw, master.shapfgw, master.nsize[4], common.backend );      
    TemplateCopytoDevice( dmaster.shapent, master.shapent, master.nsize[5], common.backend );      
    TemplateCopytoDevice( dmaster.shapen, master.shapen, master.nsize[6], common.backend );      
    TemplateCopytoDevice( dmaster.shapfnt, master.shapfnt, master.nsize[7], common.backend );      
    TemplateCopytoDevice( dmaster.shapfn, master.shapfn, master.nsize[8], common.backend );      
    TemplateCopytoDevice( dmaster.xpe, master.xpe, master.nsize[9], common.backend );      
    TemplateCopytoDevice( dmaster.gpe, master.gpe, master.nsize[10], common.backend );      
    TemplateCopytoDevice( dmaster.gwe, master.gwe, master.nsize[11], common.backend );      
    TemplateCopytoDevice( dmaster.xpf, master.xpf, master.nsize[12], common.backend );      
    TemplateCopytoDevice( dmaster.gpf, master.gpf, master.nsize[13], common.backend );      
    TemplateCopytoDevice( dmaster.gwf, master.gwf, master.nsize[14], common.backend );          
    TemplateCopytoDevice( dmaster.shap1dgt, master.shap1dgt, master.nsize[15], common.backend );          
    TemplateCopytoDevice( dmaster.shap1dgw, master.shap1dgw, master.nsize[16], common.backend );          
    TemplateCopytoDevice( dmaster.shap1dnt, master.shap1dnt, master.nsize[17], common.backend );          
    TemplateCopytoDevice( dmaster.shap1dnl, master.shap1dnl, master.nsize[18], common.backend );          
    TemplateCopytoDevice( dmaster.xp1d, master.xp1d, master.nsize[19], common.backend );          
    TemplateCopytoDevice( dmaster.gp1d, master.gp1d, master.nsize[20], common.backend );          
    TemplateCopytoDevice( dmaster.gw1d, master.gw1d, master.nsize[21], common.backend );          
}

template <class T=dstype, class I=Int>
void devmeshstruct(meshstructT<T,I> &dmesh, meshstructT<T,I> &mesh, commonstructT<T,I> &common)
{
    using dstype=T;
    dmesh.szfacecon = mesh.szfacecon;
    dmesh.szeblks = mesh.szeblks;
    dmesh.szfblks = mesh.szfblks;
    dmesh.szcgelcon = mesh.szcgelcon;
    dmesh.szrowent2elem = mesh.szrowent2elem;
    dmesh.szcgent2dgent = mesh.szcgent2dgent;
    dmesh.szcolent2elem = mesh.szcolent2elem;
    dmesh.szrowe2f1 = mesh.szrowe2f1;
    dmesh.szcole2f1 = mesh.szcole2f1;
    dmesh.szent2ind1 = mesh.szent2ind1;
    dmesh.szrowe2f2 = mesh.szrowe2f2;
    dmesh.szcole2f2 = mesh.szcole2f2;
    dmesh.szent2ind2 = mesh.szent2ind2;
    dmesh.szf2e = mesh.szf2e;
    dmesh.szelemcon = mesh.szelemcon;
    dmesh.szperm = mesh.szperm;
    dmesh.szbf = mesh.szbf;

    TemplateMalloc(&dmesh.nsize, mesh.lsize[0], common.backend);
    TemplateMalloc(&dmesh.ndims, mesh.nsize[0], common.backend);
    TemplateMalloc(&dmesh.facecon, mesh.nsize[1], common.backend);
    TemplateMalloc(&dmesh.eblks, mesh.nsize[2], common.backend);
    TemplateMalloc(&dmesh.fblks, mesh.nsize[3], common.backend);
    TemplateMalloc(&dmesh.nbsd, mesh.nsize[4], common.backend);
    TemplateMalloc(&dmesh.elemsend, mesh.nsize[5], common.backend);
    TemplateMalloc(&dmesh.elemrecv, mesh.nsize[6], common.backend);
    TemplateMalloc(&dmesh.elemsendpts, mesh.nsize[7], common.backend);
    TemplateMalloc(&dmesh.elemrecvpts, mesh.nsize[8], common.backend);
    TemplateMalloc(&dmesh.elempart, mesh.nsize[9], common.backend);
    TemplateMalloc(&dmesh.elempartpts, mesh.nsize[10], common.backend);
    TemplateMalloc(&dmesh.cgelcon, mesh.nsize[11], common.backend);
    TemplateMalloc(&dmesh.rowent2elem, mesh.nsize[12], common.backend);
    TemplateMalloc(&dmesh.cgent2dgent, mesh.nsize[13], common.backend);
    TemplateMalloc(&dmesh.colent2elem, mesh.nsize[14], common.backend);
    TemplateMalloc(&dmesh.rowe2f1, mesh.nsize[15], common.backend);
    TemplateMalloc(&dmesh.cole2f1, mesh.nsize[16], common.backend);
    TemplateMalloc(&dmesh.ent2ind1, mesh.nsize[17], common.backend);
    TemplateMalloc(&dmesh.rowe2f2, mesh.nsize[18], common.backend);
    TemplateMalloc(&dmesh.cole2f2, mesh.nsize[19], common.backend);
    TemplateMalloc(&dmesh.ent2ind2, mesh.nsize[20], common.backend);

    TemplateCopytoDevice( dmesh.nsize, mesh.nsize, mesh.lsize[0], common.backend);
    TemplateCopytoDevice(dmesh.ndims, mesh.ndims, mesh.nsize[0], common.backend);
    TemplateCopytoDevice(dmesh.facecon, mesh.facecon, mesh.nsize[1], common.backend);
    TemplateCopytoDevice(dmesh.eblks, mesh.eblks, mesh.nsize[2], common.backend);
    TemplateCopytoDevice(dmesh.fblks, mesh.fblks, mesh.nsize[3], common.backend);
    TemplateCopytoDevice(dmesh.nbsd, mesh.nbsd, mesh.nsize[4], common.backend);
    TemplateCopytoDevice(dmesh.elemsend, mesh.elemsend, mesh.nsize[5], common.backend);
    TemplateCopytoDevice(dmesh.elemrecv, mesh.elemrecv, mesh.nsize[6], common.backend);
    TemplateCopytoDevice(dmesh.elemsendpts, mesh.elemsendpts, mesh.nsize[7], common.backend);
    TemplateCopytoDevice(dmesh.elemrecvpts, mesh.elemrecvpts, mesh.nsize[8], common.backend);
    TemplateCopytoDevice(dmesh.elempart, mesh.elempart, mesh.nsize[9], common.backend);
    TemplateCopytoDevice(dmesh.elempartpts, mesh.elempartpts, mesh.nsize[10], common.backend);
    TemplateCopytoDevice(dmesh.cgelcon, mesh.cgelcon, mesh.nsize[11], common.backend);
    TemplateCopytoDevice(dmesh.rowent2elem, mesh.rowent2elem, mesh.nsize[12], common.backend);
    TemplateCopytoDevice(dmesh.cgent2dgent, mesh.cgent2dgent, mesh.nsize[13], common.backend);
    TemplateCopytoDevice(dmesh.colent2elem, mesh.colent2elem, mesh.nsize[14], common.backend);
    TemplateCopytoDevice(dmesh.rowe2f1, mesh.rowe2f1, mesh.nsize[15], common.backend);
    TemplateCopytoDevice(dmesh.cole2f1, mesh.cole2f1, mesh.nsize[16], common.backend);
    TemplateCopytoDevice(dmesh.ent2ind1, mesh.ent2ind1, mesh.nsize[17], common.backend);
    TemplateCopytoDevice(dmesh.rowe2f2, mesh.rowe2f2, mesh.nsize[18], common.backend);
    TemplateCopytoDevice(dmesh.cole2f2, mesh.cole2f2, mesh.nsize[19], common.backend);
    TemplateCopytoDevice(dmesh.ent2ind2, mesh.ent2ind2, mesh.nsize[20], common.backend);
    
    if (common.spatialScheme >= 0) {
        TemplateMalloc(&dmesh.f2e, mesh.nsize[21], common.backend);
        TemplateMalloc(&dmesh.elemcon, mesh.nsize[22], common.backend);
        TemplateMalloc(&dmesh.perm, mesh.nsize[23], common.backend);
        TemplateCopytoDevice(dmesh.f2e, mesh.f2e, mesh.nsize[21], common.backend);
        TemplateCopytoDevice(dmesh.elemcon, mesh.elemcon, mesh.nsize[22], common.backend);
        TemplateCopytoDevice(dmesh.perm, mesh.perm, mesh.nsize[23], common.backend);
    }

    if (common.spatialScheme > 0) {
        if (mesh.szfaceperm>0) {
          TemplateMalloc(&dmesh.faceperm, mesh.szfaceperm, common.backend);
          TemplateCopytoDevice(dmesh.faceperm, mesh.faceperm, mesh.szfaceperm, common.backend);
        }          
        if (mesh.sznbintf>0) {
          TemplateMalloc(&dmesh.nbintf, mesh.sznbintf, common.backend);
          TemplateCopytoDevice(dmesh.nbintf, mesh.nbintf, mesh.sznbintf, common.backend);
        }          
        if (mesh.szfacesend>0) {
          TemplateMalloc(&dmesh.facesend, mesh.szfacesend, common.backend);
          TemplateCopytoDevice(dmesh.facesend, mesh.facesend, mesh.szfacesend, common.backend);
        }          
        if (mesh.szfacesendpts>0) {
          TemplateMalloc(&dmesh.facesendpts, mesh.szfacesendpts, common.backend);
          TemplateCopytoDevice(dmesh.facesendpts, mesh.facesendpts, mesh.szfacesendpts, common.backend);
        }          
        if (mesh.szfacerecv>0) {
          TemplateMalloc(&dmesh.facerecv, mesh.szfacerecv, common.backend);
          TemplateCopytoDevice(dmesh.facerecv, mesh.facerecv, mesh.szfacerecv, common.backend);
        }          
        if (mesh.szfacerecvpts>0) {
          TemplateMalloc(&dmesh.facerecvpts, mesh.szfacerecvpts, common.backend);
          TemplateCopytoDevice(dmesh.facerecvpts, mesh.facerecvpts, mesh.szfacerecvpts, common.backend);
        }          
    }

    //cudaTemplateMalloc(&dmesh.index, 1024);
    
    Int nbe = mesh.ndims[5];
    Int nbf = mesh.ndims[7];
    TemplateMalloc(&dmesh.findxdg1, mesh.findxdgp[nbf], common.backend);
    TemplateMalloc(&dmesh.findxdgp, nbf+1, common.backend);
    TemplateMalloc(&dmesh.findudg1, mesh.findudgp[nbf], common.backend);
    TemplateMalloc(&dmesh.findudg2, mesh.findudgp[nbf], common.backend);
    TemplateMalloc(&dmesh.findudgp, nbf+1, common.backend);
    TemplateMalloc(&dmesh.eindudg1, mesh.eindudgp[nbe], common.backend);
    TemplateMalloc(&dmesh.eindudgp, nbe+1, common.backend);
            
    TemplateCopytoDevice(dmesh.findxdg1, mesh.findxdg1, mesh.findxdgp[nbf], common.backend);
    TemplateCopytoDevice(dmesh.findxdgp, mesh.findxdgp, nbf+1, common.backend);
    TemplateCopytoDevice(dmesh.findudg1, mesh.findudg1, mesh.findudgp[nbf], common.backend);
    TemplateCopytoDevice(dmesh.findudg2, mesh.findudg2, mesh.findudgp[nbf], common.backend);
    TemplateCopytoDevice(dmesh.findudgp, mesh.findudgp, nbf+1, common.backend);
    TemplateCopytoDevice(dmesh.eindudg1, mesh.eindudg1, mesh.eindudgp[nbe], common.backend);
    TemplateCopytoDevice(dmesh.eindudgp, mesh.eindudgp, nbe+1, common.backend);
        
    if (common.nelemsend>0) {
        Int bsz = common.grid.npe*common.components.ncu*common.nelemsend;
        TemplateMalloc(&dmesh.elemsendind, bsz, common.backend);
        TemplateCopytoDevice(dmesh.elemsendind, mesh.elemsendind, bsz, common.backend);
    
        bsz = common.grid.npe*common.components.nc*common.nelemsend;
        TemplateMalloc(&dmesh.elemsendudg, bsz, common.backend);
        TemplateCopytoDevice(dmesh.elemsendudg, mesh.elemsendudg, bsz, common.backend);
    
        bsz = common.grid.npe*common.physicsparams.ncAV*common.nelemsend;
        TemplateMalloc(&dmesh.elemsendodg, bsz, common.backend);
        TemplateCopytoDevice(dmesh.elemsendodg, mesh.elemsendodg, bsz, common.backend);
    }
    
    if (common.nelemrecv>0) {
        Int bsz = common.grid.npe*common.components.ncu*common.nelemrecv;
        TemplateMalloc(&dmesh.elemrecvind, bsz, common.backend);
        TemplateCopytoDevice(dmesh.elemrecvind, mesh.elemrecvind, bsz, common.backend);
    
        bsz = common.grid.npe*common.components.nc*common.nelemrecv;
        TemplateMalloc(&dmesh.elemrecvudg, bsz, common.backend);
        TemplateCopytoDevice(dmesh.elemrecvudg, mesh.elemrecvudg, bsz, common.backend);
     
        bsz = common.grid.npe*common.physicsparams.ncAV*common.nelemrecv;
        TemplateMalloc(&dmesh.elemrecvodg, bsz, common.backend);
        TemplateCopytoDevice(dmesh.elemrecvodg, mesh.elemrecvodg, bsz, common.backend);
    }
}

template <class T=dstype, class I=Int>
void gpuInit(solstructT<T,I> &sol, resstructT<T,I> &res, appstructT<T,I> &app, ExasimDriverABI& driver_abi, masterstructT<T,I> &master, 
       meshstructT<T,I> &mesh, tempstructT<T,I> &tmp, commonstructT<T,I> &common, solstructT<T,I> &hsol, resstructT<T,I> &hres, 
       appstructT<T,I> &happ, masterstructT<T,I> &hmaster, meshstructT<T,I> &hmesh, tempstructT<T,I> &htmp, commonstructT<T,I> &hcommon) 
{
    using dstype=T;    
    devappstruct(app, happ, driver_abi, hcommon);
    devmasterstruct(master, hmaster, hcommon);    
    devmeshstruct(mesh, hmesh, hcommon);
    devsolstruct(sol, hsol, hcommon);    
    setresstruct(res, happ, hmaster, hmesh, hcommon.backend);
    settempstruct(tmp, happ, hmaster, hmesh, hcommon.backend);
                
    // set common struct
    setcommonstruct(common, happ, hmaster, hmesh,
            hcommon.filein, hcommon.fileout, hcommon.grid.curvedMesh, hcommon.outputparams.fileoffset);        
    
    int mpirank = hcommon.mpiRank;
    if (mpirank==0) printf("Finish setting common struct... \n");

    if (common.spatialScheme >= 0) {
//       if (common.nelemsend > 0) {
//         TemplateMalloc(&mesh.interfacefaces, common.nelemsend, common.backend);       
//         TemplateCopytoDevice(mesh.interfacefaces, hmesh.interfacefaces, common.nelemsend, common.backend);          
//       }

      int M = common.grid.npe*common.grid.npe*common.grid.nge*(common.grid.nd+1);
      TemplateMalloc(&master.shapegwdotshapeg, M, common.backend);       
      TemplateCopytoDevice(master.shapegwdotshapeg, hmaster.shapegwdotshapeg, M, common.backend);

      M = common.grid.npf*common.grid.npf*common.grid.ngf*(common.grid.nd);
      TemplateMalloc(&master.shapfgwdotshapfg, M, common.backend);       
      TemplateCopytoDevice(master.shapfgwdotshapfg, hmaster.shapfgwdotshapfg, M, common.backend);        
    }

    if (common.spatialScheme > 0) {      
      int M = 2*(common.meshsizes.nfe-1)*common.meshsizes.nf;
      TemplateMalloc(&mesh.f2f, M, common.backend);       
      TemplateMalloc(&mesh.f2l, M, common.backend);       
      TemplateCopytoDevice(mesh.f2f, hmesh.f2f, M, common.backend);
      TemplateCopytoDevice(mesh.f2l, hmesh.f2l, M, common.backend);
      TemplateMalloc(&mesh.e2f, common.meshsizes.nfe*common.meshsizes.ne, common.backend);
      TemplateCopytoDevice(mesh.e2f, hmesh.e2f, common.meshsizes.nfe*common.meshsizes.ne, common.backend);
    }

#ifdef HAVE_CUDA    
    // create cuda event handle
    CHECK(cudaEventCreate(&common.eventHandle));
    
    // create cublas handle
    CHECK_CUBLAS(cublasCreate(&common.cublasHandle));
    CHECK_CUBLAS(cublasSetPointerMode(common.cublasHandle, CUBLAS_POINTER_MODE_HOST));                     //     CHECK_CUBLAS(cublasSetPointerMode(common.cublasHandle, CUBLAS_POINTER_MODE_DEVICE));    
#endif        

#ifdef HAVE_HIP    
    // create cuda event handle
    CHECK(hipEventCreate(&common.eventHandle));
    
    // create cublas handle
    CHECK_HIPBLAS(hipblasCreate(&common.cublasHandle));
    CHECK_HIPBLAS(hipblasSetStream(common.cublasHandle, exasim_stream::compute()));  // one stream: see exasim_stream.hpp
    CHECK_HIPBLAS(hipblasSetPointerMode(common.cublasHandle, HIPBLAS_POINTER_MODE_HOST));                     //     CHECK_CUBLAS(cublasSetPointerMode(common.cublasHandle, CUBLAS_POINTER_MODE_DEVICE));    
#endif        
    
    if (common.components.ncs>0) {
        // initialize source term
        Int N = common.grid.npe*common.components.ncs*common.meshsizes.ne;
        TemplateMalloc(&sol.sdg, N, common.backend);       
        TemplateCopytoDevice(sol.sdg, hsol.sdg, N, common.backend);
        TemplateMalloc(&sol.sdgg, common.grid.nge*common.components.ncs*common.meshsizes.ne, common.backend);              
    }          
    
    if (common.components.ncw>0) {        
        Int N = common.grid.npe*common.components.ncw*common.meshsizes.ne;
        TemplateMalloc(&sol.wsrc, N, common.backend);       
        TemplateCopytoDevice(sol.wsrc, hsol.wsrc, N, common.backend);
        if (common.timeparams.dae_steps>0)
            TemplateMalloc(&sol.wdual, N, common.backend);                 
    }          
    
    if (common.outputparams.compudgavg>0) {
        TemplateMalloc(&sol.udgavg, common.grid.npe*common.components.nc*common.meshsizes.ne1+1, common.backend);
    }
    
    if (common.sizes.ndofbou>0) {
        TemplateMalloc(&sol.bouudgavg, common.sizes.ndofbou*common.components.nc+1, common.backend);
        if (common.components.ncw > 0) TemplateMalloc(&sol.bouwdgavg, common.sizes.ndofbou*common.components.ncw+1, common.backend);
        TemplateMalloc(&sol.bouuhavg, common.sizes.ndofbou*common.components.ncu+1, common.backend);
    }
  
    TemplateMalloc(&sol.uh, common.grid.npf*common.components.ncu*common.meshsizes.nf, common.backend);    
    if (common.read_uh) {
        TemplateCopytoDevice(sol.uh, hsol.uh, common.grid.npf*common.components.ncu*common.meshsizes.nf, common.backend);
    } else {
        ArraySetValue(sol.uh, zero, common.grid.npf*common.components.ncu*common.meshsizes.nf);
    }

    #ifdef HAVE_ENZYME
        TemplateMalloc(&sol.duh, common.grid.npf*common.components.ncu*common.meshsizes.nf, common.backend);
    #endif
    //cudaTemplateMalloc(&sol.uhg, common.grid.ngf*common.components.ncu*common.meshsizes.nf);   
    //cudaTemplateMalloc(&sol.udgg, common.grid.nge*common.components.nc*common.meshsizes.ne);   
    if (common.components.nco>0) {
        TemplateMalloc(&sol.odgg, common.grid.nge*common.components.nco*common.meshsizes.ne, common.backend);
        TemplateMalloc(&sol.og1, common.grid.ngf*common.components.nco*common.meshsizes.nf, common.backend);    
        TemplateMalloc(&sol.og2, common.grid.ngf*common.components.nco*common.meshsizes.nf, common.backend);    
        #ifdef HAVE_ENZYME
        TemplateMalloc(&sol.dodgg, common.grid.nge*common.components.nco*common.meshsizes.ne, common.backend);
        TemplateCopytoDevice(sol.dodgg, hsol.dodgg, common.grid.nge*common.components.nco*common.meshsizes.ne, common.backend);

        TemplateMalloc(&sol.dog1, common.grid.ngf*common.components.nco*common.meshsizes.nf, common.backend);    
        TemplateCopytoDevice(sol.dog1, hsol.dog1, common.grid.ngf*common.components.nco*common.meshsizes.nf, common.backend);

        TemplateMalloc(&sol.dog2, common.grid.ngf*common.components.nco*common.meshsizes.nf, common.backend); 
        TemplateCopytoDevice(sol.dog2, hsol.dog2, common.grid.ngf*common.components.nco*common.meshsizes.nf, common.backend);
        #endif
    }
    
    if (common.mpiRank==0) 
        printf("finish gpuInit... \n");    
}
#endif

#endif

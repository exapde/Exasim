#ifndef __STRUCTS_HPP__
#define __STRUCTS_HPP__

#include <functional>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

// Boundary predicate: takes the spatial coordinate (`x[0..nd-1]`) and
// returns true when the point is on the corresponding boundary tag.
// Used by the programmatic mesh path as a typed alternative to the
// tinyexpr-parsed std::string expressions in `boundaryExprs`.
using BoundaryPred = std::function<bool(const double*)>;

// Curved-boundary level-set function: returns a scalar `f(x)` whose
// zero set is the curved surface (`f == 0` on the boundary, non-zero
// off it). The projector does one Newton step toward `f == 0`:
//
//   x ← x - f(x) * ∇f(x) / |∇f(x)|²
//
// with `∇f` estimated by finite differences. This is the same scheme
// the legacy tinyexpr-std::string path uses; an SDF (|∇f| = 1) is a
// special case but is NOT required. NACA-style apps, e.g., supply
// `f(x,y) = y² - y_t(x)²` — zero on the airfoil surface, not unit
// gradient.
using BoundaryLevelSet = std::function<double(const double*)>;

struct FunctionDef {
    std::string name;
    std::string output;
    int outputsize = 0;
    std::vector<std::string> args;
    std::vector<std::string> body;    
    std::unordered_map<std::string, std::pair<int, int>> matrices; // name -> (rows, cols)
};

struct ParsedSpec {
    std::vector<std::string> scalars;
    std::unordered_map<std::string, int> vectors;
    std::vector<std::string> namevectors;
    std::vector<std::string> jacobian;
    std::vector<std::string> hessian;
    std::vector<std::string> batch;
    std::vector<std::string> outputs;
    std::vector<std::string> exasimfunctions = {
        "Flux", "Source", "Tdfunc", "Ubou", "Fbou", "FbouHdg",
        "Sourcew", "Output", "Monitor", "Initu", "Initq", "Inituq",
        "Initw", "Initv", "Avfield", "Fint", "EoS", "VisScalars", 
        "VisVectors", "VisTensors", "QoIvolume", "QoIboundary",
        "Materialstate", "SurfaceQuantities"};
    std::vector<bool> isoutput;     
    std::string datatype = "dstype";
    std::string framework = "kokkos";
    std::string codeformat = "exasim";    
    std::string exasimpath = "";
    std::string modelpath = "";
    std::string symenginepath = "";
    std::string modelfile = "";
    bool exasim;
    std::vector<FunctionDef> functions;
};

// Struct to hold all parsed input parameters
struct InputParams {
    std::string pdeappfile;
    std::unordered_map<std::string, std::string> stringParams;
    std::unordered_map<std::string, double> doubleParams;
    std::unordered_map<std::string, int> intParams;

    std::vector<int> interfaceConditions;
    std::vector<int> interfaceFluxmap;
    std::vector<int> boundaryConditions;
    std::vector<int> compositebc;
    std::vector<int> curvedBoundaries;
    std::vector<int> periodicBoundaries1;
    std::vector<int> periodicBoundaries2;
    std::vector<int> cartGridPart;
    std::vector<int> meshAdaptBoundaryConditions;
    std::vector<int> ibsList;  // ibs = [b1, b2, ...] in pdeapp.txt
    std::vector<int> distanceBoundaryConditions;
    
    std::vector<double> dae_dt;
    std::vector<double> dt;
    std::vector<double> tau;
    std::vector<double> physicsParam;
    std::vector<double> physicsParamCases;
    std::vector<double> externalParam;
    std::vector<double> vindx;
    std::vector<double> avparam1, avparam2;       
    std::vector<double> stgib;
    std::vector<double> stgdata;
    std::vector<double> stgparam;
    
    std::vector<std::string> boundaryExprs;
    std::vector<std::string> curvedBoundaryExprs;
    std::vector<std::string> periodicExprs1;
    std::vector<std::string> periodicExprs2;

    // Optional typed boundary predicates. When non-empty, the
    // preprocessor classifies boundary faces using these predicates
    // instead of evaluating `boundaryExprs` through tinyexpr. Size
    // must equal `boundaryConditions.size()` if used.
    std::vector<BoundaryPred> boundaryPreds;

    // Optional typed curved-boundary level-set functions. When
    // non-empty, the DG-node projector uses these (one per boundary
    // tag) instead of evaluating `curvedBoundaryExprs` through
    // tinyexpr. Tags whose `curvedBoundaries[k] == 0` are skipped
    // regardless. Size must equal `curvedBoundaries.size()` if used.
    std::vector<BoundaryLevelSet> curvedBoundaryLevelSets;

    std::unordered_set<std::string> foundKeys;
};

struct PDE {
    std::string discretization = "ldg";
    std::string exasimpath = "";
    std::string datapath = "";
    std::string datainpath = "";
    std::string dataoutpath = "";
    std::string platform = "cpu";   
    std::string model = "ModelD";
    std::string pdeappfile = "";
    std::string modelfile = "pdemodel.txt";
    std::string meshfile = "mesh.bin";
    std::string xdgfile = "";
    std::string udgfile = "";
    std::string vdgfile = "";
    std::string wdgfile = "";
    std::string uhatfile = "";
    std::string partitionfile = "";
    std::string materialdatabase = "";

    int builtinmodelID = 0;
    int frontendgenerated = 0;
    int gendatain = 1;
    int gencode = 1; // 1 for code generation, 0 for no code generation
    int writemeshsol = 1; // 1 for writing mesh solution, 0 for no writing
    int uniformrefinementlevel = 0; // refine the input mesh uniformly this many times
    int modelnumber = 0;
    int mpiprocs = 1;
    int nd = 1, nc = 1, ncu = 1, ncq = 0, ncp = 0, ncv = 0;
    int nch = 1, ncx = 1, ncw = 0, nce = 0, np=0, nve=0, ne=0;
    int nsca=0, nvec=0, nten=0, nsurf=0, nvqoi=0, ncm=0, nmaterialstate=0, nsurfq=0;
    int neb = 512 * 8;
    int nfb = 512 * 16;
    int elemtype = 1;
    int nodetype = 1;
    int hybrid = 0;
    int compositehdg = 0;
    int compositebatchsize = 1024;
    std::vector<int> compositebc;
    int tdep = 0;
    int wave = 0;
    int linearproblem = 0;
    int subproblem = 0;
    int debugmode = 0;
    int stgNmode = 0;
    int stgchem = 0;
    int porder = 1;
    int pgauss = 2;
    int temporalscheme = 0;
    int torder = 1;
    int nstage = 1;
    int convStabMethod = 0;
    int diffStabMethod = 0;
    int rotatingFrame = 0;
    int viscosityModel = 0;
    int SGSmodel = 0;
    int ALE = 0;
    int AV = 0;
    int AVdistfunction = 0;
    int AVsmoothingIter = 2;
    int AVsmoothingMethod = 0;
    int AVcontinuationIter = 0; // >= 2 regenerates and overrides avparam1/avparam2
    int frozenAVflag = 1;
    int nonlinearsolver = 0;
    int linearsolver = 0;
    int NewtonIter = 20;
    int GMRESiter = 200;
    int NewtonGMRESfirst = 0;       // GMRES cap for Newton iteration 0 (0: off)
    double NewtonGMRESgrowth = 0.0; // growth of that cap per Newton iteration (0: off)
    int GMRESrestart = 25;
    int GMRESortho = 0;
    int preconditioner = 0;
    int precMatrixType = 0;
    int ppdegree = 0;
    int NLMatrixType = 0;
    int runmode = 0;
    int tdfunc = 1;
    int sourcefunc = 1;
    int matvecorder = 1;
    int RBdim = 5;
    int saveSolFreq = 1;
    int saveSolOpt = 1;
    int timestepOffset = 0;
    int saveSolBouFreq = 0;
    int ibs = 0;               // first boundary of ibsList (kept for app.bin problem[22])
    std::vector<int> ibsList;  // all boundaries to save / integrate Boundary_QoI over
    int saveSolBouLoc = 0;     // SurfaceQuantities at 0 = face nodes, 1 = face Gauss points
    int compudgavg = 0;
    int extFhat = 0;
    int extUhat = 0;
    int extStab = 0;
    int saveParaview = 0;
    int physicsparamwarmstart = 0;
    int saveResNorm = 0;
    int dae_steps = 0;
    int meshAdapt = 0;
    int meshAdaptField = 1;
    int meshAdaptAVComponent = 1;
    int meshAdaptSmoothingPasses = 30;
    int meshAdaptIterations = 1;

    // HOT.7.4 — when 0, CSolution skips opening output bin files.
    // The data still lives in `disc.sol` after the solve and can be
    // pulled via `CSolution<M>::host_udg()` / `host_uhat()` etc.
    // Default 1 preserves legacy behavior (every existing app writes
    // outudg_np<r>.bin etc. through the open ofstreams).
    int saveOutputs = 1;

    int coupledinterface = 0; 
    int coupledcondition = 0;
    int coupledboundarycondition = 0;    
    
    double time = 0.0;
    double NLparam = 0.0;
    double NewtonTol = 1e-6;
    double GMREStol = 1e-3;
    double matvectol = 1e-3;
    double AVHelmholtzCoeff = 1.0;
    double AVcontinuationLogScale = 1.0; // loginc spacing parameter
    double AVcoeffStart = 0.0;
    double AVcoeffEnd = 0.0;
    double dae_alpha = 0.0;
    double dae_beta = 0.0;
    double dae_gamma = 0.0;
    double dae_epsilon = 0.0;    
    double meshAdaptAlpha = 0.25;
    double meshAdaptQmin = 0.2;
    double meshAdaptQmax = 0.8;
    double meshAdaptHelmholtzCoeff = 0.02;
    double meshAdaptTargetExponent = 2.0;
    double meshAdaptPoissonRatio = 0.2;
    double meshAdaptYoungModulus = 1.0;
    double meshAdaptMinimumYoungModulus = 1.0e-3;
    double meshAdaptShearScale = 1.0;
    double meshAdaptVolumetricScale = 1.0;
    double meshAdaptForceScale = 1.0;
    double meshAdaptDamping = 1.0;
    double meshAdaptMinimumJacobianRatio = 1.0e-8;
    double meshAdaptHelmholtzTau = 2.0;
    double meshAdaptElasticityTau = 1.0e3;
            
    std::vector<int> interfaceFluxmap;
    std::vector<double> interactions;
    std::vector<int> interactionSelectors;
    int nfint = 1;
    int maxinteractioncondition = 0;
    std::vector<double> dae_dt;
    std::vector<double> dt;
    std::vector<double> tau;
    std::vector<double> flag;
    std::vector<double> problem;
    std::vector<double> solversparam;
    std::vector<double> factor;
    std::vector<double> physicsparam;    
    std::vector<double> physicsparamcases;
    std::vector<double> externalparam;            
    std::vector<double> vindx;
    std::vector<double> avparam1, avparam2;       
    std::vector<double> stgib;
    std::vector<double> stgdata;
    std::vector<double> stgparam;    
    std::vector<int> meshAdaptBoundaryConditions;
    std::vector<int> distanceBoundaryConditions;
};

struct Mesh {
    std::vector<double> p; // flattened nd × np array, column-major
    std::vector<int> t, tg;// flattened nve × ne array, column-major
    // Zero-initialized so that callers can probe `mesh.np == 0` to
    // detect a default-constructed (un-populated) Mesh — used by the
    // CPreprocessing programmatic path to decide whether to read
    // mesh from disk or use a caller-supplied one.
    int nd = 0, dim = 0;   // number of spatial dimensions
    int np = 0;            // number of points
    int nve = 0;           // number of vertices per element
    int nvf = 0;           // number of vertices per face
    int nfe = 0;           // number of faces per element
    int ne = 0;            // number of elements
    int nf = 0;            // number of faces
    int elemtype = 0;      // elemtype
    int npe = 0, npf = 0;
    int nbndexpr = 0, nbcm = 0, nprdexpr = 0, nprdcom = 0;
    int np_global = 0;
    int ne_global = 0;
    int nf_global = 0;
    
    std::vector<idx_t>  epart_local, elmdist;    

    // For each local element e, elemGlobalID[e] is its global element index
    std::vector<int> elemGlobalID;
    std::vector<int> nodeGlobalID;  // [np]  global node IDs    

    std::vector<int> f, bf, f2t, t2t, t2f, t2lf, inte, intl, localfaces;    
    std::vector<double> xdg, udg, vdg, wdg, uhat;
    std::vector<int> xdgdims, udgdims, vdgdims, wdgdims, uhatdims, elem2cpu;    
    
    std::vector<int> interfaceConditions;
    std::vector<int> boundaryConditions;
    std::vector<int> curvedBoundaries;
    std::vector<int> periodicBoundaries1;
    std::vector<int> periodicBoundaries2;
    std::vector<int> cartGridPart;
    
    char** boundaryExprs = nullptr;
    char** curvedBoundaryExprs = nullptr;
    char** periodicExprs1 = nullptr;
    char** periodicExprs2 = nullptr;

    // Typed boundary predicates (mirrors InputParams::boundaryPreds).
    // When non-empty, takes precedence over `boundaryExprs` during
    // boundary-face classification. Size must equal `nbcm`.
    std::vector<BoundaryPred> boundaryPreds;

    // Typed curved-boundary level-set functions (mirrors
    // InputParams::curvedBoundaryLevelSets). When non-empty, takes
    // precedence over `curvedBoundaryExprs` during DG-node projection.
    std::vector<BoundaryLevelSet> curvedBoundaryLevelSets;
};

struct Master 
{    
    std::vector<double> xpe, gpe, gwe, xpf, gpf, gwf; 
    std::vector<double> shapeg, shapegt, shapfg, shapfgt, shapent, shapfnt, shapegw, shapfgw, shapen, shapfn;
    std::vector<double> xp1d, gp1d, gw1d, shap1dg, shap1dgt, shap1dn, shap1dnt, shap1dgw, phielem, phiface;
    std::vector<int>  telem, tface, perm, permind; 
    int nd, npe, npf, nge, ngf, porder, pgauss, nfe, elemtype, nodetype, nve, nvf, np1d, ng1d, npermind;
};

struct ElementClassification {
    // Local indices of elements on this rank
    std::vector<int> interiorLocal;
    std::vector<int> boundaryLocal;
    std::vector<int> interfaceLocal;

    // Global IDs of those same elements
    std::vector<int> interiorGlobal;
    std::vector<int> boundaryGlobal;
    std::vector<int> interfaceGlobal;

    // Off-rank neighbor elements (unique)
    std::vector<int> neighborElemLocal;
    std::vector<int> neighborElemGlobal; // global ID of neighbor element
    std::vector<int> neighborElemRank;   // owning rank of that neighbor

    // Off-rank outer elements (unique)
    std::vector<int> outerElemLocal;
    std::vector<int> outerElemGlobal; // global ID of outer element
    std::vector<int> outerElemRank;   // owning rank of that outer element    
};

struct DMD {
  std::vector<int> nbsd;                  // neighbors    
  std::vector<int> localelemrecv;         // recv_local_idx
  std::vector<int> localelemsend;         // send_local_idx
  std::vector<std::array<int, 3>> elemrecv; // each row: [sender, recv_local_idx, sender_global_idx]
  std::vector<std::array<int, 3>> elemsend; // each row: [receiver, send_local_idx, recv_global_idx]
  std::vector<int> elempart;              // global element IDs in the partition
  std::vector<int> elempart_local;        // local element IDs in the partition
  std::vector<int> elem2cpu;              // processor ID for each element in the partition
  std::vector<int> elemsendpts;           // number of elements sent to each neighbor
  std::vector<int> elemrecvpts;           // number of elements received from each neighbor
  std::vector<int> elempartpts;           // partition sizes: [interior, interface, exterior]
  std::vector<int> intepartpts;           // optional: [interior, interface1, interface2, exterior]
  std::vector<int> nbinfo;                // neighboring information 
  std::vector<int> bf;
  int numneigh;                           // number of neighbors 
};

#endif

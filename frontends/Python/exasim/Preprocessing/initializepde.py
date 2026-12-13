import numpy, os

def initializepde(version):

    pde = {'codename' : [], 'version' : []};
    pde['cpucompiler']  = "g++";
    pde['mpicompiler'] = "mpicxx";
    pde['gpucompiler'] = "nvcc";
    pde['mpirun'] = "mpirun";
    pde['gmsh'] = "gmsh";
    pde['metis'] = "mpmetis";
    pde['paraview'] = "paraview";
    pde['enzyme'] = [];
    pde['codegenerator'] = "";

    # Runtime data (datain/, dataout/) goes under datapath (user-visible);
    # generated code and the solver build live in the hidden builddir.
    pde['datapath'] = os.getcwd();
    pde['builddir'] = os.path.join(os.getcwd(), ".exasim");
    pde['buildpath'] = pde['builddir'];
    pde['modelid'] = -1;    # external builtin model ID; -1 = auto (100 + modelnumber), resolved in cmakecompile
    pde['exasimpath'] = ""; # Exasim install prefix; resolved by cmakecompile
    pde['materialdatabase'] = "";

    pde['codename'] = "Exasim";
    pde['version'] = version;
    pde['appname'] = "pde";
    pde['model'] = "ModelD";
    pde['modelnumber'] = 0;
    pde['builtinmodelID'] = 0;  # backend per-slot dispatch selector; 0 = use modelid
    pde['frontendgenerated'] = 1;
    pde['modelfile'] = "";
    pde['exporttext2code'] = "";
    pde['platform'] = "cpu";
    #pde['cpuflags'] = "-O2 -Wall -ldl -lm -lblas -llapack";
    pde['cpuflags'] = "-O2 -ldl -lm -lblas -llapack";
    pde['gpuflags'] = "-lcudart -lcublas";
    pde['cpuappflags'] = ""
    pde['gpuappflags'] = ""
    pde['cpulibflags'] = ""
    pde['gpulibflags'] = ""

    pde['usecmake'] = 0;
    pde['buildexec'] = 0;
    pde['Cxxpreprocessing'] = 1;
    pde['preprocessmode'] = 1;
    pde['mpiprocs'] = 1;
    pde['nd'] = 1;
    pde['nc'] = 1;
    pde['ncu'] = 1;
    pde['ncq'] = 0;
    pde['ncp'] = 0;
    pde['nco'] = 0;
    pde['nch'] = 1;
    pde['ncx'] = 1;
    pde['ncw'] = 0;
    pde['nce'] = 0;
    pde['nsca'] = 0;
    pde['ncm'] = 0;
    pde['nvec'] = 0;
    pde['nten'] = 0;
    pde['nvqoi'] = 0;
    pde['nmaterialstate'] = 0;
    pde['nbqoi'] = 0;
    pde['nsurfq'] = 0;  # number of surfacequantities outputs (set by preprocessing)
    pde['neb'] = 512*8;
    pde['nfb'] = 512*32;
    pde['elemtype'] = 1;
    pde['nodetype'] = 1;
    pde['uniformrefinementlevel'] = 0;
    pde['hybrid'] = 0;
    pde['tdep'] = 0;
    pde['wave'] = 0;
    pde['linearproblem'] = 0;
    pde['subproblem'] = 0;
    pde['debugmode'] = 0;
    pde['stgNmode'] = 0;
    pde['stgchem'] = 0;
    pde['porder'] = 1;
    pde['pgauss'] = 2;
    pde['temporalscheme'] = 0;
    pde['torder'] = 1;
    pde['nstage'] = 1;
    pde['convStabMethod'] = 0;
    pde['diffStabMethod'] = 0;
    pde['rotatingFrame'] = 0;
    pde['viscosityModel'] = 0;
    pde['SGSmodel'] = 0;
    pde['ALE'] = 0;
    pde['AV'] = 0;
    pde['AVsmoothingIter'] = 2;
    pde['AVsmoothingMethod'] = 0;
    pde['AVHelmholtzCoeff'] = 1.0;
    pde['meshadaptenabled'] = 0
    pde['meshadaptfield'] = 1
    pde['meshadaptavcomponent'] = 1
    pde['meshadaptsmoothingpasses'] = 30
    pde['meshadaptiterations'] = 1
    pde['meshadaptalpha'] = 0.25
    pde['meshadaptqmin'] = 0.2
    pde['meshadaptqmax'] = 0.8
    pde['meshadaptHelmholtzCoeff'] = 0.02
    pde['meshadapttargetexponent'] = 2.0
    pde['meshadaptpoissonratio'] = 0.2
    pde['meshadaptyoungmodulus'] = 1.0
    pde['meshadaptminimumyoungmodulus'] = 1.0e-3
    pde['meshadaptshearscale'] = 1.0
    pde['meshadaptvolumetricscale'] = 1.0
    pde['meshadaptforcescale'] = 1.0
    pde['meshadaptdamping'] = 1.0
    pde['meshadaptminimumjacobianratio'] = 1.0e-8
    pde['meshadaptHelmholtzTau'] = 2.0
    pde['meshadaptelasticitytau'] = 1.0e3
    pde['meshadaptboundaryconditions'] = numpy.array([], dtype=int)
    pde['AVcontinuationIter'] = 0; # >= 2 regenerates and overrides avparam1/avparam2
    pde['AVcontinuationLogScale'] = 1.0; # loginc spacing parameter
    pde['AVcoeffStart'] = 0.0;
    pde['AVcoeffEnd'] = 0.0;
    pde['frozenAVflag'] = 1;
    pde['nonlinearsolver'] = 0;
    pde['linearsolver'] = 0;
    pde['NLiter'] = 20;
    pde['linearsolveriter'] = 200;
    pde['NewtonGMRESfirst'] = 0;  # GMRES cap for Newton iteration 0 (0: off)
    pde['NewtonGMRESgrowth'] = 0.0;  # growth of that cap per Newton iteration (0: off)
    pde['GMRESrestart'] = 100;
    pde['GMRESortho'] = 0;
    pde['preconditioner'] = 1;
    pde['compositehdg'] = 0;
    pde['compositebatchsize'] = 1024;
    pde['compositebc'] = [];  # full composite trace coupling on selected BC codes
    pde['precMatrixType'] = 0;
    pde['NLMatrixType'] = 0;
    pde['ppdegree'] = 0;
    # coupling / AV-distance flags written to app.bin problem[28..31] (M1: match Matlab's layout)
    pde['coupledinterface'] = 0;
    pde['coupledcondition'] = 0;
    pde['coupledboundarycondition'] = 0;
    pde['AVdistfunction'] = 0;
    pde['interfacetype'] = 0;  # [nonmatching] app.bin problem[34]: 0 conformal, 1 non-matching
    pde['distanceboundaryconditions'] = numpy.array([], dtype=int)
    pde['runmode'] = 0;
    pde['tdfunc'] = 1;
    pde['source'] = 1;
    pde['matvecorder'] = 1;
    pde['RBdim'] = 0;
    pde['saveSolFreq'] = 1;
    pde['saveSolOpt'] = 1;
    pde['timestepOffset'] = 0;
    pde['saveSolBouFreq'] = 0;
    pde['ibs'] = 0;  # boundary (or list of boundaries) saved every saveSolBouFreq steps
    pde['saveSolBouLoc'] = 0;  # surfacequantities evaluated at 0 = face nodes, 1 = face Gauss points
    pde['compudgavg'] = 0;
    pde['extFhat'] = 0;
    pde['extUhat'] = 0;
    pde['extStab'] = 0;
    pde['saveParaview'] = 0;
    pde['executionmode'] = 0;

    pde['saveResNorm'] = 0;

    pde['time'] = 0.0;
    pde['NLparam'] = 0.0;
    pde['NLtol'] = 1e-6;
    pde['linearsolvertol'] = 1e-3;
    pde['matvectol'] = 1e-3;

    pde['flag'] = [0, 0];
    pde['problem'] = [0, 0];
    pde['boundaryconditions'] = [0, 0];
    pde['wmModelIDs'] = numpy.array([]);
    pde['wmBoundaries'] = numpy.array([]);
    pde['wmDistances'] = numpy.array([]);
    pde['stgib'] = [0, 0];
    pde['vindx'] = numpy.array([]);
    pde['interfacefluxmap'] = numpy.array([]);
    pde['avparam1'] = numpy.array([]);
    pde['avparam2'] = numpy.array([]);

    pde['tau'] = 1.0; # stabilization parameters
    pde['uinf'] = numpy.array([0.0, 0.0]); # freestream values
    pde['externalparam'] = numpy.array([0.0, 0.0]); # external parameters
    pde['dt'] = numpy.array([0.0]);  # time steps
    pde['factor'] = numpy.array([0.0, 0.0]);  # factors
    pde['physicsparam'] = numpy.array([0.0, 0.0]); # physical parameters
    pde['physicsparamsweep'] = [];
    pde['physicsparamwarmstart'] = 0;
    pde['solversparam'] = numpy.array([0.0, 0.0]); # solvers parameters
    pde['stgdata'] = numpy.array([0.0, 0.0]); # synthetic turbulence
    pde['stgparam'] = numpy.array([0.0, 0.0]); # synthetic turbulence

    pde['viselem'] = [];
    pde['visfilename'] = os.path.join(pde['datapath'], "dataout", "output");  # filename for paraview output files
    pde['dataoutpath'] = "";

    pde['dae_alpha'] = 0.0;
    pde['dae_beta'] = 0.0;
    pde['dae_gamma'] = 0.0;
    pde['dae_epsilon'] = 0.0;
    pde['dae_steps'] = 0;
    pde['dae_dt'] = numpy.array([0.0]);  # dual time steps

    pde['mutationflag'] = 0

    return pde

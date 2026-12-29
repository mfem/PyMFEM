'''
   MFEM logo miniapp (HDG)

   Sample runs:  python mfem-logo.py -nx 50 -o 3 -hb -dg -a 1e3 -ks 1e-3 -c 2e4
                 python mfem-logo.py -nx 50 -o 3 -hb -dg -a 1e3 -ks 1e-3 -c 2e4 -up -trh1
                 python mfem-logo.py -nx 50 -o 3 -rd -brt -a 1e3 -ks 1e-3 -c 8e3
                 python mfem-logo.py -nx 50 -o 1 -a 1e3 -ks 1e-3 -c 8e3
                 python mfem-logo.py -nx 50 -o 1 -hb -brt -a 2e3 -ks 1e-3 -c 2e4 -rec
                 python mfem-logo.py -nx 50 -o 1 -a 2e3 -ks 1e-3 -c 2e3 -pa

   Description:  This miniapp solves a convection-diffusion problem in the mixed
                 formulation corresponding to the system

                                   k^-1 q + grad T          =  0
                                    div q + div(T c) + a T  = -f

                 with natural Dirichlet boundary condition T = 0. The tensor k
                 represents the heat conductivity, where its symmetric and
                 antisymmetric parts can be adjusted. The scalar a is then the
                 heat capacity, which can be zero, changing the problem to
                 steady-state, indefinite, saddle-point. The r.h.s. is f = -a *
                 * <initial temperature> for the definite problem and f =
                 = -<initial temperature> for the indefinite one. The initial
                 condition is MFEM text forming a raster mask. The conductivity
                 has profile of random Gaussian blobs while velocity has
                 a similar profile of magnitude with circular orientation.

                 We discretize with (broken) Raviart-Thomas finite elements
                 (heat flux q) and piecewise discontinuous polynomials
                 (temperature T). Alternatively, the piecewise discontinuous
                 polynomials are used for both quantities with stabilization,
                 yielding the Local Discontinuous Galerkin method. Optionally,
                 the mixed system is algebraically reduced or hybridized with
                 DG interface elements or H1 trace elements. The schemes can be
                 also upwinded along the velocity field in both, diffusion and
                 convection parts, or centered (default).

   See c++ version in the MFEM library (miniapps/hdg) for more detail
'''
import ctypes
import sys
import time

import numpy as np
from numpy import exp, floor, log
from numba import njit
import mfem.ser as mfem

from hdg_common import GLVisManager


# time.clock deprecated and removed in PY3.8
try:
    clock = time.process_time
except AttributeError:
    clock = time.clock

# Banner logo as a char array including the C string terminator column,
# equivalent to the C++ "static const unsigned char logo[ih][iw]"
LOGO = np.array([list(row.encode() + b'\0') for row in [
    "##     ## ######## ######## ##     ##",
    "###   ### ##       ##       ###   ###",
    "#### #### ##       ##       #### ####",
    "## ### ## ######   ######   ## ### ##",
    "##     ## ##       ##       ##     ##",
    "##     ## ##       ##       ##     ##",
    "##     ## ##       ######## ##     ##"
    ]], dtype=np.uint8)


def GetKFun(k, ks):
    n, xmax, ymax, wmax, kmax = 80, 1., 1., .05, .8
    bubbles = np.zeros((5, n))
    for i in range(n):
        bubbles[0, i] = mfem.rand_real() * xmax
        bubbles[1, i] = mfem.rand_real() * ymax
        bubbles[2, i] = mfem.rand_real() * wmax
        bubbles[3, i] = mfem.rand_real() * k * kmax
        bubbles[4, i] = mfem.rand_real() * ks

    def kFun(x):
        kap = kap_s = kap_a = 0.
        for i in range(n):
            dx = x[0] - bubbles[0, i]
            dy = x[1] - bubbles[1, i]
            w = bubbles[2, i]
            kb = bubbles[3, i] * exp(-(dx*dx + dy*dy)/(w*w))
            kap += kb
            kap_s += kb * bubbles[4, i]
        ndim = len(x)
        kmin = (1. - kmax) * k
        kappa = np.eye(ndim) * (kmin + kap)
        kappa[0, 0] = kmin + kap_s
        kappa[0, 1] = +kap_a * k
        kappa[1, 0] = -kap_a * k
        if ndim > 2:
            kappa[0, 2] = +kap_a * k
            kappa[2, 0] = -kap_a * k
        return kappa
    return kFun


def GetTFun(t_0):
    logo = LOGO
    ih, iw = logo.shape
    w = 0.8
    h = (w * ih) / iw
    xo, yo = 0.5, 0.5

    def tFun(x, t):
        dx = x[0] - xo
        dy = x[1] - yo
        ix = int((dx/w + 0.5) * iw)  # truncation towards zero as in C++
        iy = int((dy/h + 0.5) * ih)
        if ix < 0 or ix >= iw or iy < 0 or iy >= ih:
            return 0.
        return t_0 if logo[ih-1-iy, ix] != ord(' ') else 0.
    return tFun


def GetCFun(c):
    n, xmax, ymax, wmax = 80, 1., 1., .05
    bubbles = np.zeros((4, n))
    for i in range(n):
        bubbles[0, i] = mfem.rand_real() * xmax
        bubbles[1, i] = mfem.rand_real() * ymax
        bubbles[2, i] = mfem.rand_real() * wmax
        bubbles[3, i] = (mfem.rand_real() * 2. - 1.) * c

    def cFun(x):
        v = np.zeros(len(x))
        for i in range(n):
            dx = x[0] - bubbles[0, i]
            dy = x[1] - bubbles[1, i]
            w = bubbles[2, i]
            cb = bubbles[3, i] * exp(-(dx*dx + dy*dy)/(w*w))
            v[0] += +cb * dy
            v[1] += -cb * dx
        return v
    return cFun


def GetFFun(t_0, a):
    TFun = njit(GetTFun(t_0))

    def fFun(x):
        return -(a if a > 0. else 1.) * TFun(x, 0.)
    return fFun


def run(args):
    # 2. Enable hardware devices such as GPUs, and programming models such as
    #    CUDA, OCCA, RAJA and OpenMP based on command line options.
    device = mfem.Device(args.device)
    device.Print()

    # 3. Read the mesh from the given mesh file or create a Cartesian mesh.
    nx = args.ncells_x
    ny = args.ncells_y if args.ncells_y > 0 else nx
    order = args.order
    dg, brt, upwinded = args.discontinuous, args.broken_RT, args.upwinded
    hybridization, reduction = args.hybridization, args.reduction
    td = args.stab_diff

    if args.mesh:
        mesh = mfem.Mesh(args.mesh, 1, 1)
    else:
        mesh = mfem.Mesh.MakeCartesian2D(nx, ny, mfem.Element.QUADRILATERAL,
                                         False, args.size_x, args.size_y)
    dim = mesh.Dimension()

    # 4. Refine the mesh to increase the resolution.
    if args.mesh:
        ref_levels = args.ref_levels
        if ref_levels < 0:
            ref_levels = int(floor(log(10000./mesh.GetNE())/log(2.)/dim))
        for l in range(ref_levels):
            mesh.UniformRefinement()

    # 5. Define the finite element spaces: (broken) Raviart-Thomas or DG for
    #    the heat flux and DG for the temperature.
    V_coll_dg = None
    if dg:
        V_coll = mfem.L2_FECollection(order, dim, mfem.BasisType.GaussLobatto)
    elif brt:
        V_coll = mfem.BrokenRT_FECollection(order, dim)
        V_coll_dg = mfem.L2_FECollection(order+1, dim)
    else:
        V_coll = mfem.RT_FECollection(order, dim)

    W_coll = mfem.L2_FECollection(order, dim, mfem.BasisType.GaussLobatto)

    V_space = mfem.FiniteElementSpace(mesh, V_coll, dim if dg else 1)
    V_space_dg = (mfem.FiniteElementSpace(mesh, V_coll_dg, dim)
                  if V_coll_dg else None)
    W_space = mfem.FiniteElementSpace(mesh, W_coll)

    mixed_system = mfem.MixedSystemForm(V_space, W_space)

    # 6. Define the coefficients, analytical solution, and rhs of the PDE.
    t_0 = 1.  # Base temperature
    acoeff = mfem.ConstantCoefficient(args.heat_capacity)

    ctypes.CDLL(None).srand(0)  # Init random number generator (seed 0)

    kcoeff = mfem.jit.matrix(shape=(dim, dim))(GetKFun(args.kappa, args.kappa_sym))
    ikcoeff = mfem.InverseMatrixCoefficient(kcoeff)
    ccoeff = mfem.jit.vector(shape=(dim,))(GetCFun(args.velocity))
    fcoeff = mfem.jit.scalar()(GetFFun(t_0, args.heat_capacity))

    # 7. Assemble the finite element matrices for the mixed system operator
    Mq = mixed_system.GetFluxMassForm()
    B = mixed_system.GetFluxDivForm()
    Mt = mixed_system.GetPotentialMassForm()

    # Diffusion
    if dg:
        Mq.AddDomainIntegrator(mfem.VectorMassIntegrator(ikcoeff))
    else:
        Mq.AddDomainIntegrator(mfem.VectorFEMassIntegrator(ikcoeff))

    # Diffusion stabilization
    if dg and td > 0.:
        if upwinded and hybridization:
            Mt.AddInteriorFaceIntegrator(
                mfem.HDGDiffusionIntegrator(ccoeff, kcoeff, td))
        elif not upwinded:
            Mt.AddInteriorFaceIntegrator(mfem.HDGDiffusionIntegrator(kcoeff, td))

    # Divergence/weak gradient
    if dg:
        B.AddDomainIntegrator(mfem.VectorDivergenceIntegrator())
    else:
        B.AddDomainIntegrator(mfem.VectorFEDivergenceIntegrator())

    if dg or brt:
        if upwinded:
            B.AddInteriorFaceIntegrator(mfem.TransposeIntegrator(
                mfem.DGNormalTraceIntegrator(ccoeff, -1.)))
        else:
            B.AddInteriorFaceIntegrator(mfem.TransposeIntegrator(
                mfem.DGNormalTraceIntegrator(-1.)))

    # Linear convection
    Mt.AddDomainIntegrator(mfem.ConservativeConvectionIntegrator(ccoeff))
    if upwinded:
        Mt.AddInteriorFaceIntegrator(mfem.HDGConvectionUpwindedIntegrator(ccoeff))
        Mt.AddBdrFaceIntegrator(mfem.HDGConvectionUpwindedIntegrator(ccoeff))
    else:
        Mt.AddInteriorFaceIntegrator(mfem.HDGConvectionCenteredIntegrator(ccoeff))
        if not hybridization:
            Mt.AddBdrFaceIntegrator(mfem.HDGConvectionCenteredIntegrator(ccoeff))

    # Inertial term
    if args.heat_capacity > 0.:
        Mt.AddDomainIntegrator(mfem.MassIntegrator(acoeff))

    # Set hybridization / reduction / assembly level
    ess_flux_tdofs_list = mfem.intArray()
    trace_space = None

    if hybridization:
        stime = clock()
        if args.trace_H1:
            trace_coll = mfem.H1_Trace_FECollection(max(order, 1), dim)
        else:
            trace_coll = mfem.DG_Interface_FECollection(order, dim)
        trace_space = mfem.FiniteElementSpace(mesh, trace_coll)
        mixed_system.EnableHybridization(trace_space,
                                         mfem.NormalTraceJumpIntegrator(),
                                         ess_flux_tdofs_list)
        print("Hybridization init took " + str(clock() - stime) + "s.")
    elif reduction:
        stime = clock()
        if dg or brt:
            mixed_system.EnableFluxReduction()
        else:
            print("No possible reduction!", file=sys.stderr)
            return 1
        print("Reduction init took " + str(clock() - stime) + "s.")

    if args.partial_assembly:
        mixed_system.SetAssemblyLevel(mfem.AssemblyLevel_PARTIAL)

    # 8. Define the block structure of the problem.
    block_offsets = mfem.hdg.MixedSystemOperator.ConstructOffsets(mixed_system)

    print("***********************************************************")
    print("dim(V) = " + str(block_offsets[1] - block_offsets[0]))
    print("dim(W) = " + str(block_offsets[2] - block_offsets[1]))
    if hybridization:
        print("dim(M) = " + str(block_offsets[3] - block_offsets[2]))
        print("dim(V+W+M) = " + str(block_offsets[block_offsets.Size()-1]))
    else:
        print("dim(V+W) = " + str(block_offsets[block_offsets.Size()-1]))
    print("***********************************************************")

    # 9. Allocate memory (x) for the solution and define the grid functions.
    x = mfem.BlockVector(block_offsets)
    x.Assign(0.)
    q_h = mfem.GridFunction()
    t_h = mfem.GridFunction()
    q_h.MakeRef(V_space, x.GetBlock(0), 0)
    t_h.MakeRef(W_space, x.GetBlock(1), 0)
    tr_h = mfem.GridFunction()
    if hybridization:
        tr_h.MakeRef(trace_space, x.GetBlock(2), 0)
    qt_h, q_hs, t_hs, tr_hs = (mfem.GridFunction() for _ in range(4))

    # Potential r.h.s.
    fform = mixed_system.GetPotentialRHS()
    fform.AddDomainIntegrator(mfem.DomainLFIntegrator(fcoeff))

    # 12. Construct the spatial operator
    op = mfem.hdg.MixedSystemOperator(ess_flux_tdofs_list, mixed_system,
                                      None, [fcoeff])
    op.SetTolerance(1e-8)

    # 13. Solve the steady/asymptotic problem
    dx = mfem.Vector(x.Size())
    dx.Assign(0.)
    op.SetTime(1.)
    op.ImplicitSolve(1., x, dx)
    x += dx

    # 14. Project the fluxes
    if V_space_dg:
        coeff = mfem.VectorGridFunctionCoefficient(q_h)
        q_vh = mfem.GridFunction(V_space_dg)
        q_vh.ProjectCoefficient(coeff)
    else:
        q_vh = mfem.GridFunction()
        q_vh.MakeRef(V_space, q_h, 0)

    if args.reconstruct:
        mixed_system.Reconstruct(x, x.GetBlock(2), qt_h, q_hs, t_hs, tr_hs)

    # 15. Save the mesh and the solution.
    if args.mfem:
        mesh.Print("mfem-logo.mesh", 8)
        q_vh.Save("sol_q.gf", 8)
        t_h.Save("sol_t.gf", 8)

    # 16. Save data in the VisIt format
    if args.visit:
        visit_dc = mfem.VisItDataCollection("Mfem-logo", mesh)
        visit_dc.RegisterField("heat flux", q_vh)
        visit_dc.RegisterField("temperature", t_h)
        visit_dc.Save()

    # 17. Save data in the ParaView format
    if args.paraview:
        paraview_dc = mfem.ParaViewDataCollection("Mfem-logo", mesh)
        paraview_dc.SetPrefixPath("ParaView")
        paraview_dc.SetLevelsOfDetail(order)
        paraview_dc.SetDataFormat(mfem.VTKFormat_BINARY)
        paraview_dc.SetHighOrderOutput(True)
        paraview_dc.RegisterField("heat flux", q_vh)
        paraview_dc.RegisterField("temperature", t_h)
        paraview_dc.Save()

    # 18. Send the solution by socket to a GLVis server.
    if args.visualization:
        vis = GLVisManager(mfem)
        vis(q_vh, "Heat flux")
        vis(t_h, "Temperature")
        if args.reconstruct:
            vis(qt_h, "Total flux")
            vis(q_hs, "Recon. flux")
            vis(t_hs, "Recon. temperature")
    return 0


if __name__ == "__main__":
    from mfem.common.arg_parser import ArgParser

    parser = ArgParser(description='MFEM logo miniapp (HDG)')
    parser.add_argument('-m', '--mesh', default='', type=str,
                        help='Mesh file to use.')
    parser.add_argument('-r', '--ref-levels', default=-1, type=int,
                        help='Number of refinement levels (automatic to 10000 elements by default)')
    parser.add_argument('-nx', '--ncells-x', default=0, type=int,
                        help='Number of cells in x.')
    parser.add_argument('-ny', '--ncells-y', default=0, type=int,
                        help='Number of cells in y.')
    parser.add_argument('-sx', '--size-x', default=1., type=float,
                        help='Size along x axis.')
    parser.add_argument('-sy', '--size-y', default=1., type=float,
                        help='Size along y axis.')
    parser.add_argument('-o', '--order', default=1, type=int,
                        help='Finite element order (polynomial degree).')
    parser.add_argument('-dg', '--discontinuous', action='store_true',
                        help='Enable DG elements for fluxes.')
    parser.add_argument('-brt', '--broken-RT', action='store_true',
                        help='Enable broken RT elements for fluxes.')
    parser.add_argument('-up', '--upwinded', action='store_true',
                        help='Enable upwinded (instead of centered) stabilization.')
    parser.add_argument('-k', '--kappa', default=1., type=float,
                        help='Heat conductivity')
    parser.add_argument('-ks', '--kappa_sym', default=1., type=float,
                        help='Symmetric anisotropy of the heat conductivity tensor')
    parser.add_argument('-a', '--heat_capacity', default=0., type=float,
                        help='Heat capacity coefficient (0=indefinite problem)')
    parser.add_argument('-c', '--velocity', default=1., type=float,
                        help='Convection velocity')
    parser.add_argument('-td', '--stab_diff', default=0.5, type=float,
                        help='Diffusion stabilization factor (1/2=default)')
    parser.add_argument('-rd', '--reduction', action='store_true',
                        help='Enable reduction.')
    parser.add_argument('-hb', '--hybridization', action='store_true',
                        help='Enable hybridization.')
    parser.add_argument('-trh1', '--trace-H1', action='store_true',
                        help='Use H1 (instead of DG) trace space.')
    parser.add_argument('-pa', '--partial-assembly', action='store_true',
                        help='Enable Partial Assembly.')
    parser.add_argument('-d', '--device', default='cpu', type=str,
                        help='Device configuration string, see Device::Configure().')
    parser.add_argument('-rec', '--reconstruct', action='store_true',
                        help='Enable quantities reconstruction.')
    parser.add_argument('-mfem', '--mfem', action='store_true',
                        help='Enable MFEM output.')
    parser.add_argument('-visit', '--visit', action='store_true',
                        help='Enable VisIt output.')
    parser.add_argument('-paraview', '--paraview', action='store_true',
                        help='Enable ParaView output.')
    parser.add_argument('-vis', '--visualization', action='store_true',
                        help='Enable GLVis visualization.')

    args = parser.parse_args()
    parser.print_options(args)
    sys.exit(run(args))

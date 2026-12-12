'''
   Convection-diffusion miniapp (HDG) - Parallel version

   Sample runs:  mpirun -np 4 python pconvdiff.py -nx 20 -p 2 -o 2 -hb -dg
                 mpirun -np 4 python pconvdiff.py -nx 20 -p 2 -o 2 -hb -up -bcn
                 mpirun -np 4 python pconvdiff.py -m ../../data/amr-quad.mesh -rs 1 -p 2 -o 2 -hb -brt -up -bcn
                 mpirun -np 4 python pconvdiff.py -nx 20 -p 2 -o 2 -hb -dg -up -bcn -trbc -trh1
                 mpirun -np 4 python pconvdiff.py -m ../../data/amr-quad.mesh -rs 1 -p 2 -o 2 -rd -brt -up -bcn
                 mpirun -np 4 python pconvdiff.py -nx 20 -p 2 -o 0 -hb -brt -up -rec
                 mpirun -np 4 python pconvdiff.py -nx 20 -p 2 -o 1
                 mpirun -np 4 python pconvdiff.py -nx 40 -p 3 -o 2 -k 1e-4 -hb -dg -up
                 mpirun -np 4 python pconvdiff.py -nx 40 -p 4 -k 1e-4 -tf 0.5 -nt 20 -ode 3 -o 2 -hb -dg
               * mpirun -np 4 python pconvdiff.py -nx 120 -ny 30 -sx 10 -sy 2.5 -p 5 -k 1e-2 -tf 10 -nt 100 -ode 3 -o 2 -dg -hb

   (* marks larger runs)

   Description:  This miniapp solves a convection-diffusion problem in the mixed
                 formulation corresponding to the system

                                 1/k q + grad T             =  g
                                 div q + div(T c) + dT/dt   = -f

                 with natural Dirichlet boundary condition T = <given
                 temperature> and/or Neumann boundary condition (q + Tc).n =
                 = <given total flux>, where n is the outward pointing normal.
                 The scalar k is the heat conductivity and c the given velocity
                 field. Multiple problems are offered based on the paper: N.C.
                 Nguyen et al., Journal of Computational Physics 228 (2009)
                 3232-3254. In particular, they are (corresponding to the
                 subsections of section 5):
                 1) steady diffusion - sine profile steady diffusion with zero
                                       Dirichlet temperature BCs
                 2) steady advection-diffusion - sine profile steady advection-
                                                 -diffusion with zero Dirichlet
                                                 temperature BCs (and Neumann
                                                 outflow BCs optionally)
                 3) steady advection - step function circular advection with
                                       Dirichlet temperature inflow and Neumann
                                       total flux outflow BC
                 4) non-steady advection(-diffusion) - blob circular advection
                                                       with diffusion with
                                                       Dirichlet temperature BCs
                 5) Kovasznay flow - advection-diffusion of periodically
                                     injected contaminant concentration (repr.
                                     by T) with Dirichlet temperature inflow BC
                                     and Neumann total flux outflow BCs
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
import sys
import time
import numpy as np
from numpy import sin, cos, exp, tanh, cosh, sqrt, floor, log, pi

from mpi4py import MPI
import mfem.par as mfem

from hdg_common import rel_err, GLVisManager

# time.clock deprecated and removed in PY3.8
try:
    clock = time.process_time
except AttributeError:
    clock = time.clock

# Problems
SteadyDiffusion = 1
SteadyAdvectionDiffusion = 2
SteadyAdvection = 3
NonsteadyAdvectionDiffusion = 4
KovasznayFlow = 5

epsilon = sys.float_info.epsilon

num_procs = MPI.COMM_WORLD.size
myid = MPI.COMM_WORLD.rank
smyid = '{:0>6d}'.format(myid)
root = (myid == 0)


def rprint(*args, **kwargs):
    '''print on the root rank only'''
    if root:
        print(*args, **kwargs)


def GetTFun(prob, k, t_0, c):
    if prob == SteadyDiffusion:
        def tFun(x, t):
            t0 = t_0 * exp(np.sum(x)) * sin(pi*x[0]) * sin(pi*x[1])
            if len(x) > 2:
                t0 *= sin(pi*x[2])
            return t0
    elif prob == SteadyAdvectionDiffusion:
        def tFun(x, t):
            x0 = 1.
            y0 = 1.
            denom = ((1. - exp(-c)) * (1. - exp(-c)))
            return (t_0 * x[0] * x[1] * (1. - exp(c*(x[0]-x0))) *
                    (1. - exp(c*(x[1]-y0)))) / denom
    elif prob == SteadyAdvection:
        def tFun(x, t):
            return 1. - tanh(10. * (-1. + 4.*np.linalg.norm(x)))
    elif prob == NonsteadyAdvectionDiffusion:
        def tFun(x, t):
            xc0 = x[0] - .5
            xc1 = x[1] - .5
            ct = 4.*c*t * pi/4.
            dx_x = 0.2
            dx_y = 0.0
            dx0 = +xc0 * cos(ct) + xc1 * sin(ct) + dx_x
            dx1 = -xc0 * sin(ct) + xc1 * cos(ct) + dx_y
            sigma = 0.1
            sigma2 = 2*sigma*sigma
            denom = sigma2 + 4.*k*t * pi/4.
            return sigma2 / denom * exp(- (dx0*dx0 + dx1*dx1) / denom)
    elif prob == KovasznayFlow:
        def tFun(x, t):
            xc1 = x[1] - 1.25
            cx = (1., 1., 1.)
            cy = (0., +.5, -.5)
            sigma = .5
            w0 = 0.
            for i in range(3):
                dx = x[0] - cx[i]
                dy = xc1 - cy[i]
                w0 += exp(-(dx*dx + dy*dy)/(sigma*sigma))
            return w0
    return tFun


def GetQFun(prob, k, t_0, c):
    if prob == SteadyDiffusion:
        def qFun(x, t):
            vdim = len(x)
            v = np.zeros(vdim)
            xs = np.sum(x)
            v[0] = t_0 * (sin(pi*x[0]) + pi * cos(pi*x[0])) * exp(xs) * sin(pi*x[1])
            v[1] = t_0 * (sin(pi*x[1]) + pi * cos(pi*x[1])) * exp(xs) * sin(pi*x[0])
            if vdim > 2:
                v[0] *= sin(pi*x[2])
                v[1] *= sin(pi*x[2])
                v[2] = (t_0 * (sin(pi*x[2]) + pi * cos(pi*x[2])) * exp(xs) *
                        sin(pi*x[0]) * sin(pi*x[1]))
            return -k * v
    elif prob == SteadyAdvectionDiffusion:
        def qFun(x, t):
            x0 = 1.
            y0 = 1.
            cdx = exp((x[0]-x0)*c)
            cdy = exp((x[1]-y0)*c)
            coef = (1. - cdx) * (1. - cdy)
            denom = ((1. - exp(-c)) * (1. - exp(-c)))
            v = np.zeros(len(x))
            v[0] = (x[1]*coef - x[0]*x[1]*c*cdx*(1.-cdy))/denom
            v[1] = (x[0]*coef - x[0]*x[1]*c*cdy*(1.-cdx))/denom
            return -k*t_0 * v
    elif prob == SteadyAdvection:
        def qFun(x, t):
            r = np.linalg.norm(x)
            if r <= 0.:
                return np.zeros(len(x))
            csh = cosh(10. * (-1. + 4. * r))
            q0 = k * 10. * 4. / (csh*csh * r)
            return q0 * x
    elif prob == NonsteadyAdvectionDiffusion:
        def qFun(x, t):
            xc0 = x[0] - .5
            xc1 = x[1] - .5
            ct = 4.*c*t * pi/4.
            dx_x = 0.2
            dx_y = 0.0
            dx0 = +xc0 * cos(ct) + xc1 * sin(ct) + dx_x
            dx1 = -xc0 * sin(ct) + xc1 * cos(ct) + dx_y
            sigma = 0.1
            sigma2 = 2*sigma*sigma
            denom = sigma2 + 4.*k*t * pi/4.
            u = sigma2 / denom * exp(- (dx0*dx0 + dx1*dx1) / denom)
            v0 = 2. * k * u / denom
            v = np.zeros(len(x))
            v[0] = (xc0 + cos(ct) * dx_x - sin(ct) * dx_y) * v0
            v[1] = (xc1 + sin(ct) * dx_x + cos(ct) * dx_y) * v0
            return v
    elif prob == KovasznayFlow:
        def qFun(x, t):
            return np.zeros(len(x))
    return qFun


def GetCFun(prob, c):
    if prob == SteadyDiffusion:
        return None
    elif prob == SteadyAdvectionDiffusion:
        def cFun(x):
            return np.full(len(x), c)
    elif prob == SteadyAdvection:
        def cFun(x):
            v = np.zeros(len(x))
            v[0] = +x[1] * c
            v[1] = -x[0] * c
            return v
    elif prob == NonsteadyAdvectionDiffusion:
        def cFun(x):
            v = np.zeros(len(x))
            v[0] = -4. * (x[1] - .5) * c * pi/4.
            v[1] = +4. * (x[0] - .5) * c * pi/4.
            return v
    elif prob == KovasznayFlow:
        Re = 100.
        gamma = Re/2. - sqrt(Re*Re/4. + 4.*pi*pi)

        def cFun(x):
            xc1 = x[1] - 1.25
            v = np.zeros(len(x))
            v[0] = 1. - exp(gamma * x[0]) * cos(2.*pi * xc1)
            v[1] = gamma / (2.*pi) * exp(gamma * x[0]) * sin(2.*pi * xc1)
            return v
    return cFun


def GetFFun(prob, k, t_0, c):
    if prob == SteadyDiffusion:
        def fFun(x, t):
            xs = np.sum(x)
            t0 = t_0 * exp(xs) * sin(pi*x[0]) * sin(pi*x[1])
            diff = -k * t_0 * exp(xs) * (sin(pi*x[1]) * ((1.-pi*pi) * sin(pi*x[0])
                                                         + 2. * pi * cos(pi*x[0]))
                                         + sin(pi*x[0]) * ((1.-pi*pi)
                                                           * sin(pi*x[1]) + 2. * pi
                                                           * cos(pi*x[1])))
            if len(x) > 2:
                t0 *= sin(pi*x[2])
                diff *= sin(pi*x[2])
                diff -= k*pi*pi*t0
            return -diff
    elif prob == SteadyAdvectionDiffusion:
        def fFun(x, t):
            # div c*u: (assuming cx and cy are constant)
            x0 = 1.
            y0 = 1.
            cdx = exp((x[0]-x0)*c)
            cdy = exp((x[1]-y0)*c)
            coef = (1. - cdx) * (1. - cdy)
            denom = ((1. - exp(-c)) * (1. - exp(-c)))

            conv = ((c*(x[1]*coef - x[0]*x[1]*c*cdx*(1.-cdy)))/denom +
                    (c*(x[0]*coef - x[0]*x[1]*c*cdy*(1.-cdx)))/denom)

            # div q:
            diff = -k*((-2.*c*cdy*x[0]*(1-cdx) - 2.*c*cdx*x[1]*(1-cdy)
                        - c*c*cdy*(1-cdx)*x[0]*x[1] - c*c*cdx*(1-cdy)*x[0]*x[1]
                        ))/denom

            return -(conv+diff)*t_0
    else:
        def fFun(x, t):
            return 0.
    return fFun


def run(args):
    # 2. Set the problem options
    problem = args.problem
    bconv = btime = False
    if problem == SteadyDiffusion:
        pass
    elif problem in (NonsteadyAdvectionDiffusion, KovasznayFlow):
        btime = True
        bconv = True
    elif problem in (SteadyAdvectionDiffusion, SteadyAdvection):
        bconv = True
    else:
        rprint("Unknown problem", file=sys.stderr)
        return 1

    order = args.order
    dg, brt, upwinded = args.discontinuous, args.broken_RT, args.upwinded
    hybridization, reduction = args.hybridization, args.reduction
    trace_ess_bc = args.trace_ess_bc
    td = args.stab_diff
    nt = args.ntimesteps
    tf = args.time_final

    if trace_ess_bc and not dg and not brt:
        rprint("Essential trace BC does not work with continuous elements",
              file=sys.stderr)
        return 1

    if not bconv and upwinded:
        rprint("Upwinded scheme cannot work without advection", file=sys.stderr)
        return 1

    if btime and nt <= 0:
        rprint("You must specify the number of time steps for time evolving problems",
              file=sys.stderr)
        return 1

    # 3. Enable hardware devices such as GPUs, and programming models such as
    #    CUDA, OCCA, RAJA and OpenMP based on command line options.
    device = mfem.Device(args.device)
    if root:
        device.Print()

    # 4. Read the mesh from the given mesh file or create a Cartesian mesh.
    nx = args.ncells_x
    ny = args.ncells_y if args.ncells_y > 0 else nx

    if args.mesh:
        mesh = mfem.Mesh(args.mesh, 1, 1)
    else:
        mesh = mfem.Mesh.MakeCartesian2D(nx, ny, mfem.Element.QUADRILATERAL,
                                         False, args.size_x, args.size_y)
    dim = mesh.Dimension()

    # 5. Mark boundary conditions based on the selected problem
    bdr_attrs = (mesh.bdr_attributes.Max() if mesh.bdr_attributes.Size() > 0
                 else 1)
    bdr_is_dirichlet = mfem.intArray(bdr_attrs)
    bdr_is_neumann = mfem.intArray(bdr_attrs)
    bdr_is_dirichlet.Assign(0)
    bdr_is_neumann.Assign(0)

    if problem in (SteadyDiffusion, SteadyAdvectionDiffusion):
        # Free BC (zero Dirichlet)
        if args.bc_neumann:
            bdr_is_neumann[1] = -1  # Outflow
            bdr_is_neumann[2] = -1  # Outflow
    elif problem == SteadyAdvection:
        bdr_is_dirichlet[3] = -1  # Inflow
        bdr_is_neumann[0] = -1  # Outflow
    elif problem == NonsteadyAdvectionDiffusion:
        bdr_is_dirichlet.Assign(-1)
    elif problem == KovasznayFlow:
        bdr_is_neumann.Assign(-1)  # Outflow
        bdr_is_neumann[3] = 0  # Inflow

    bdr_is_free = mfem.intArray(bdr_attrs)
    for a in range(bdr_attrs):
        bdr_is_free[a] = int(not bdr_is_dirichlet[a] and not bdr_is_neumann[a])

    # 6. Refine the mesh to increase the resolution.
    if args.mesh:
        ref_levels = (args.serial_ref_levels if args.serial_ref_levels >= 0 else
                      int(floor(log(10000./mesh.GetNE())/log(2.)/dim)))
        for l in range(ref_levels):
            mesh.UniformRefinement()

    # 8. Define a parallel mesh by a partitioning of the serial mesh. Refine
    #    this mesh further in parallel to increase the resolution. Once the
    #    parallel mesh is defined, the serial mesh can be deleted.
    pmesh = mfem.ParMesh(MPI.COMM_WORLD, mesh)
    mesh.Clear()
    for l in range(args.parallel_ref_levels):
        pmesh.UniformRefinement()

    # 7. Define the finite element spaces: (broken) Raviart-Thomas or DG for
    #    the heat flux and DG for the temperature.
    V_coll_dg = V_coll_dgs = None
    if dg:
        V_coll = mfem.L2_FECollection(order, dim, mfem.BasisType.GaussLobatto)
    elif brt:
        V_coll = mfem.BrokenRT_FECollection(order, dim)
        V_coll_dg = mfem.L2_FECollection(order+1, dim)
        if args.reconstruct:
            V_coll_dgs = mfem.L2_FECollection(order+2, dim)
    else:
        V_coll = mfem.RT_FECollection(order, dim)

    W_coll = mfem.L2_FECollection(order, dim, mfem.BasisType.GaussLobatto)

    V_space = mfem.ParFiniteElementSpace(pmesh, V_coll, dim if dg else 1)
    V_space_dg = (mfem.ParFiniteElementSpace(pmesh, V_coll_dg, dim)
                  if V_coll_dg else None)
    V_space_dgs = (mfem.ParFiniteElementSpace(pmesh, V_coll_dgs, dim)
                   if V_coll_dgs else None)
    W_space = mfem.ParFiniteElementSpace(pmesh, W_coll)

    mixed_system = mfem.ParMixedSystemForm(V_space, W_space)

    # 7. Define the coefficients, analytical solution, and rhs of the PDE.
    t_0 = 1.  # Base temperature
    k, c = args.kappa, args.velocity

    kcoeff = mfem.ConstantCoefficient(k)  # Conductivity
    ikcoeff = mfem.ConstantCoefficient(1./k)  # Inverse conductivity

    cFun = GetCFun(problem, c)
    if cFun is None:
        # velocity is undefined (zero) for the pure diffusion
        ccoeff = mfem.VectorConstantCoefficient(mfem.Vector([0.]*dim))
    else:
        ccoeff = mfem.jit.vector(shape=(dim,))(cFun)  # Velocity
    nccoeff = mfem.NormalizedVectorCoefficient(ccoeff)  # Normalized velocity

    tcoeff = mfem.jit.scalar(td=True)(GetTFun(problem, k, t_0, c))  # Analytic temperature
    gcoeff = mfem.ProductCoefficient(-1., tcoeff)  # Boundary heat flux r.h.s.

    fcoeff = mfem.jit.scalar(td=True)(GetFFun(problem, k, t_0, c))  # Temperature r.h.s.

    qcoeff = mfem.jit.vector(shape=(dim,), td=True)(GetQFun(problem, k, t_0, c))  # Analytic heat flux
    one = mfem.ConstantCoefficient(1.)
    qtcoeff_ = mfem.VectorSumCoefficient(ccoeff, qcoeff, tcoeff, one)  # Analytic total flux
    qtcoeff = qtcoeff_ if bconv else qcoeff

    # 8. Assemble the finite element matrices for the mixed system operator
    #
    #                     | Mq -B^T |
    #                     | B  D    |
    #
    #     where:
    #     RTDG:
    #     Mq = (k^-1 q, v)                              q, v in V
    #     B = (div q, w)                                q in V, w in W
    #     D = (1/dt T, w) - (c T, grad w) - <c.n{T}, [w]>  T, w in W
    #     LBRT:
    #     Mq = (k^-1 q, v)                              q, v in V
    #     B = (div q, w) + <[q.n], {w}>                 q in V, w in W
    #     D = (1/dt T, w) - (c T, grad w) - <c.n{T}, [w]>  T, w in W
    #     LDG:
    #     Mq = (k^-1 q, v)                              q, v in V
    #     B = (div q, w) + <[q.n], {w}>                 q in V, w in W
    #     D = (1/dt T, w) + <td k h^-1[T], [w]> -
    #         - (c T, grad w) - <c.n{T}, [w]>           T, w in W

    # Diffusion
    Mq = mixed_system.GetParFluxMassForm()
    if dg:
        Mq.AddDomainIntegrator(mfem.VectorMassIntegrator(ikcoeff))
    else:
        Mq.AddDomainIntegrator(mfem.VectorFEMassIntegrator(ikcoeff))

    # Diffusion stabilization
    if dg and td > 0.:
        Mt = mixed_system.GetParPotentialMassForm()
        if upwinded and hybridization:
            Mt.AddInteriorFaceIntegrator(
                mfem.HDGDiffusionIntegrator(ccoeff, kcoeff, td))
            Mt.AddBdrFaceIntegrator(
                mfem.HDGDiffusionIntegrator(ccoeff, kcoeff, td), bdr_is_neumann)
            if trace_ess_bc:
                Mt.AddBdrFaceIntegrator(
                    mfem.HDGDiffusionIntegrator(ccoeff, kcoeff, td),
                    bdr_is_dirichlet)
        elif not upwinded:
            Mt.AddInteriorFaceIntegrator(mfem.HDGDiffusionIntegrator(kcoeff, td))
            Mt.AddBdrFaceIntegrator(mfem.HDGDiffusionIntegrator(kcoeff, td),
                                    bdr_is_neumann)
            if trace_ess_bc:
                Mt.AddBdrFaceIntegrator(mfem.HDGDiffusionIntegrator(kcoeff, td),
                                        bdr_is_dirichlet)

    # Divergence/weak gradient
    B = mixed_system.GetParFluxDivForm()
    if dg:
        B.AddDomainIntegrator(mfem.VectorDivergenceIntegrator())
    else:
        B.AddDomainIntegrator(mfem.VectorFEDivergenceIntegrator())

    if dg or brt:
        if upwinded:
            B.AddInteriorFaceIntegrator(mfem.TransposeIntegrator(
                mfem.DGNormalTraceIntegrator(ccoeff, -1.)))
            B.AddBdrFaceIntegrator(mfem.TransposeIntegrator(
                mfem.DGNormalTraceIntegrator(ccoeff, -1.)), bdr_is_neumann)
            if hybridization and trace_ess_bc:
                B.AddBdrFaceIntegrator(mfem.TransposeIntegrator(
                    mfem.DGNormalTraceIntegrator(ccoeff, -1.)), bdr_is_dirichlet)
        else:
            B.AddInteriorFaceIntegrator(mfem.TransposeIntegrator(
                mfem.DGNormalTraceIntegrator(-1.)))
            B.AddBdrFaceIntegrator(mfem.TransposeIntegrator(
                mfem.DGNormalTraceIntegrator(-2.)), bdr_is_neumann)
            if hybridization and trace_ess_bc:
                B.AddBdrFaceIntegrator(mfem.TransposeIntegrator(
                    mfem.DGNormalTraceIntegrator(-2.)), bdr_is_dirichlet)

    # Convection
    if bconv:
        Mt = mixed_system.GetParPotentialMassForm()
        Mt.AddDomainIntegrator(mfem.ConservativeConvectionIntegrator(ccoeff))
        if upwinded:
            Mt.AddInteriorFaceIntegrator(
                mfem.HDGConvectionUpwindedIntegrator(ccoeff))
            if hybridization and trace_ess_bc:
                Mt.AddBdrFaceIntegrator(
                    mfem.HDGConvectionUpwindedIntegrator(ccoeff), bdr_is_neumann)
            else:
                Mt.AddBdrFaceIntegrator(
                    mfem.HDGConvectionUpwindedIntegrator(ccoeff))
        else:
            Mt.AddInteriorFaceIntegrator(
                mfem.HDGConvectionCenteredIntegrator(ccoeff))
            if hybridization:
                # centered scheme does not work with Dirichlet when hybridized,
                # giving an diverging system, we use the full BC flux here
                Mt.AddBdrFaceIntegrator(
                    mfem.HDGConvectionCenteredIntegrator(ccoeff), bdr_is_neumann)
            else:
                # we use averaged interior + BC flux for Dirichlet for
                # stability reasons and full BC flux for Neumann
                Mt.AddBdrFaceIntegrator(
                    mfem.HDGConvectionCenteredIntegrator(ccoeff), bdr_is_dirichlet)
                Mt.AddBdrFaceIntegrator(
                    mfem.HDGConvectionCenteredIntegrator(ccoeff), bdr_is_free)

    # Inertial term
    # Note the mass integrator is added in MixedSystemOperator, but we must
    # construct the corresponding bilinear form here
    if btime:
        mixed_system.GetParPotentialMassForm()

    # Set hybridization / reduction / assembly level
    ess_flux_tdofs_list = mfem.intArray()
    if not dg and not brt:
        V_space.GetEssentialTrueDofs(bdr_is_neumann, ess_flux_tdofs_list)

    trace_space = None

    if hybridization:
        stime = clock()
        if args.trace_H1:
            trace_coll = mfem.H1_Trace_FECollection(max(order, 1), dim)
        else:
            trace_coll = mfem.DG_Interface_FECollection(order, dim)
        trace_space = mfem.ParFiniteElementSpace(pmesh, trace_coll)
        mixed_system.EnableHybridization(trace_space,
                                         mfem.NormalTraceJumpIntegrator(),
                                         ess_flux_tdofs_list)
        # Set essential BC
        if trace_ess_bc:
            mixed_system.GetHybridization().SetEssentialBC(bdr_is_dirichlet)
        rprint("Hybridization init took " + str(clock() - stime) + "s.")
    elif reduction:
        stime = clock()
        if dg or brt:
            mixed_system.EnableFluxReduction()
        elif not bconv and btime:
            mixed_system.EnablePotentialReduction(ess_flux_tdofs_list)
        else:
            rprint("No possible reduction!", file=sys.stderr)
            return 1
        rprint("Reduction init took " + str(clock() - stime) + "s.")

    if args.partial_assembly:
        mixed_system.SetAssemblyLevel(mfem.AssemblyLevel_PARTIAL)

    # 9. Define the block structure of the problem.
    block_offsets = mfem.hdg.MixedSystemOperator.ConstructOffsets(mixed_system)

    if root:
        print("***********************************************************")
        print("dim(V) = " + str(block_offsets[1] - block_offsets[0]))
        print("dim(W) = " + str(block_offsets[2] - block_offsets[1]))
        if hybridization:
            print("dim(M) = " + str(block_offsets[3] - block_offsets[2]))
            print("dim(V+W+M) = " + str(block_offsets[block_offsets.Size()-1]))
        else:
            print("dim(V+W) = " + str(block_offsets[block_offsets.Size()-1]))
        print("***********************************************************")

    # 10. Allocate memory (x, rhs) for the analytical solution and the right
    #     hand side. Define the grid functions q_h, t_h for the finite element
    #     solution and linear forms fform and gform for the right hand side.
    #     With hybridization, linear form hform for the constraint is
    #     constructed as well together with the trace grid function tr_h.
    x = mfem.BlockVector(block_offsets)
    rhs = mfem.BlockVector(block_offsets)
    x.Assign(0.)
    q_h = mfem.ParGridFunction()
    t_h = mfem.ParGridFunction()
    tr_h = mfem.ParGridFunction()
    q_h.MakeRef(V_space, x.GetBlock(0), 0)
    t_h.MakeRef(W_space, x.GetBlock(1), 0)
    if hybridization:
        tr_h.MakeRef(trace_space, x.GetBlock(2), 0)
    qt_h, q_hs, t_hs, tr_hs = (mfem.ParGridFunction() for _ in range(4))

    if btime:
        t_h.ProjectCoefficient(tcoeff)  # Initial condition

    if not dg and not brt:
        q_h.ProjectBdrCoefficientNormal(qcoeff, bdr_is_neumann)  # Essential Neumann BC

    if hybridization and trace_ess_bc:
        tr_h.ProjectBdrCoefficient(tcoeff, bdr_is_dirichlet)  # Essential Dirichlet BC

    # Flux r.h.s.
    gform = mfem.ParLinearForm()
    gform.Update(V_space, rhs.GetBlock(0), 0)

    if not hybridization or not trace_ess_bc:
        # Dirichlet BC
        if dg:
            gform.AddBdrFaceIntegrator(
                mfem.VectorBoundaryFluxLFIntegrator(gcoeff), bdr_is_dirichlet)
        elif brt:
            gform.AddBdrFaceIntegrator(
                mfem.VectorFEBoundaryFluxLFIntegrator(gcoeff), bdr_is_dirichlet)
        else:
            gform.AddBoundaryIntegrator(
                mfem.VectorFEBoundaryFluxLFIntegrator(gcoeff), bdr_is_dirichlet)

    # Potential r.h.s.
    fform = mfem.ParLinearForm()
    fform.Update(W_space, rhs.GetBlock(1), 0)
    fform.AddDomainIntegrator(mfem.DomainLFIntegrator(fcoeff))

    if not hybridization:
        # Neumann BC (non-hybridized)
        if dg or brt:
            if upwinded:
                fform.AddBdrFaceIntegrator(mfem.BoundaryFlowIntegrator(
                    qcoeff, nccoeff, +1., -0.5), bdr_is_neumann)
            else:
                fform.AddBdrFaceIntegrator(mfem.BoundaryFlowIntegrator(
                    one, qcoeff, +2., 0.), bdr_is_neumann)
        if bconv:
            if upwinded:
                fform.AddBdrFaceIntegrator(mfem.BoundaryFlowIntegrator(
                    tcoeff, ccoeff, +1.), bdr_is_neumann)
            else:
                fform.AddBdrFaceIntegrator(mfem.BoundaryFlowIntegrator(
                    tcoeff, ccoeff, +2., 0.), bdr_is_neumann)

    # Dirichlet BC (convective)
    if bconv:
        if upwinded:
            fform.AddBdrFaceIntegrator(mfem.BoundaryFlowIntegrator(
                tcoeff, ccoeff, +1.), bdr_is_dirichlet)
        elif hybridization:
            # full BC flux, see above
            fform.AddBdrFaceIntegrator(mfem.BoundaryFlowIntegrator(
                tcoeff, ccoeff, +2., 0.), bdr_is_dirichlet)
        else:
            # half BC flux, see above
            fform.AddBdrFaceIntegrator(mfem.BoundaryFlowIntegrator(
                tcoeff, ccoeff, +1., 0.), bdr_is_dirichlet)

    # Constraint r.h.s.
    hform = None
    if hybridization:
        # Neumann BC for the hybridized system
        hform = mfem.ParLinearForm()
        hform.Update(trace_space, rhs.GetBlock(2), 0)
        # note that Neumann BC must be applied only for the heat flux
        # and not the total flux for stability reasons
        hform.AddBoundaryIntegrator(mfem.BoundaryNormalLFIntegrator(qcoeff, 2),
                                    bdr_is_neumann)

    # 11. Construct the spatial operator
    op = mfem.hdg.MixedSystemOperator(ess_flux_tdofs_list, mixed_system, rhs,
                                      [gform, fform, hform],
                                      [gcoeff, fcoeff, qtcoeff],
                                      False, btime)

    # 12. Construct the time ODE solver
    if args.ode_solver == 1:
        ode_solver = mfem.BackwardEulerSolver()
    elif args.ode_solver == 2:
        ode_solver = mfem.SDIRK23Solver(2)
    elif args.ode_solver == 3:
        ode_solver = mfem.SDIRK23Solver()
    elif args.ode_solver == 4:
        ode_solver = mfem.SDIRK34Solver()
    else:
        rprint("Unknown solver!", file=sys.stderr)
        return 1

    ode_solver.Init(op)

    # 13. The main time loop
    if not btime:
        nt = 1

    dt = tf / nt  # Time step

    i_Kovasznay = 0  # Injection iteration - Kovasznay flow
    dt_Kovasznay = 2.  # Injection period - Kovasznay flow

    order_quad = max(2, 2*order+1)
    irs = [mfem.IntRules.Get(i, order_quad)
           for i in range(mfem.Geometry.NumGeom)]

    q_a, qt_a, t_a, c_gf = (mfem.ParGridFunction() for _ in range(4))
    vis = GLVisManager(mfem, MPI.COMM_WORLD, verbose=root) if args.visualization else None
    visit_dc = paraview_dc = None

    for ti in range(nt):
        # Set the current time
        t = tf * ti / nt

        # Perform injection - Kovasznay flow
        if (problem == KovasznayFlow and
                t >= ((i_Kovasznay+1) * dt_Kovasznay) * (1. - 100*epsilon)):
            i_Kovasznay += 1
            t_Kovasznay = mfem.ParGridFunction(W_space)
            t_Kovasznay.ProjectCoefficient(tcoeff)
            t_h += t_Kovasznay

        # 14. Perform time step
        t, _ = ode_solver.Step(x, t, dt)  # ignore time step changes

        # 15. Compute the L2 error norms.
        err_q = q_h.ComputeL2Error(qcoeff, irs)
        norm_q = mfem.ComputeGlobalLpNorm(2., qcoeff, pmesh, irs)
        err_t = t_h.ComputeL2Error(tcoeff, irs)
        norm_t = mfem.ComputeGlobalLpNorm(2., tcoeff, pmesh, irs)

        if not root:
            pass
        elif btime:
            print("iter:\t%d\ttime:\t%g\tq_err:\t%g\tt_err:\t%g"
                  % (ti, t, rel_err(err_q, norm_q), rel_err(err_t, norm_t)))
        else:
            print("|| q_h - q_ex || / || q_ex || = %g" % (rel_err(err_q, norm_q)))
            print("|| t_h - t_ex || / || t_ex || = %g" % (rel_err(err_t, norm_t)))

        # (Reconstruct super-convergent quantities)
        if args.reconstruct:
            mixed_system.Reconstruct(x, x.GetBlock(2), qt_h, q_hs, t_hs, tr_hs)
            err_qt = qt_h.ComputeL2Error(qtcoeff, irs)
            norm_qt = mfem.ComputeGlobalLpNorm(2., qtcoeff, pmesh, irs)
            rprint("|| qt_h - qt_ex || / || qt_ex || = %g" % (rel_err(err_qt, norm_qt)))
            err_qs = q_hs.ComputeL2Error(qcoeff, irs)
            rprint("|| q_hs - q_ex || / || q_ex || = %g" % (rel_err(err_qs, norm_q)))
            err_ts = t_hs.ComputeL2Error(tcoeff, irs)
            rprint("|| t_hs - t_ex || / || t_ex || = %g" % (rel_err(err_ts, norm_t)))

        # 16. Project the fluxes
        if V_space_dg:
            coeff = mfem.VectorGridFunctionCoefficient(q_h)
            q_vh = mfem.ParGridFunction(V_space_dg)
            q_vh.ProjectCoefficient(coeff)
        else:
            q_vh = mfem.ParGridFunction()
            q_vh.MakeRef(V_space, q_h, 0)

        q_vhs = mfem.ParGridFunction()
        if args.reconstruct:
            if V_space_dgs:
                coeff = mfem.VectorGridFunctionCoefficient(q_hs)
                q_vhs = mfem.ParGridFunction(V_space_dgs)
                q_vhs.ProjectCoefficient(coeff)
            else:
                q_vhs.MakeRef(q_hs.ParFESpace(), q_hs, 0)

        # 17. Project the analytic solution
        V_vis = V_space_dg if V_space_dg else V_space
        q_a.SetSpace(V_vis)
        q_a.ProjectCoefficient(qcoeff)

        qt_a.SetSpace(V_vis)
        qt_a.ProjectCoefficient(qtcoeff)

        t_a.SetSpace(W_space)
        t_a.ProjectCoefficient(tcoeff)

        if bconv:
            c_gf.SetSpace(V_vis)
            c_gf.ProjectCoefficient(ccoeff)

        # 18. Save the mesh and the solution. This output can be viewed later
        #     using GLVis: "glvis -np <np> -m pconvdiff -g sol_q" or "glvis -np
        #     <np> -m pconvdiff -g sol_t".
        if args.mfem:
            suffix = "." + smyid + (("_" + str(ti)) if btime else "")
            pmesh.Print("pconvdiff" + suffix + ".mesh", 8)
            q_vh.Save("sol_q" + suffix + ".gf", 8)
            t_h.Save("sol_t" + suffix + ".gf", 8)
            if args.reconstruct:
                q_vhs.Save("sol_qs" + suffix + ".gf", 8)
                t_hs.Save("sol_ts" + suffix + ".gf", 8)

        # 19. Save data in the VisIt format
        if args.visit:
            if visit_dc is None:
                visit_dc = mfem.VisItDataCollection("PConvdiff", pmesh)
            # re-register as the grid functions are recreated every step
            visit_dc.RegisterField("heat flux", q_vh)
            visit_dc.RegisterField("temperature", t_h)
            if args.reconstruct:
                visit_dc.RegisterField("recon. heat flux", q_vhs)
                visit_dc.RegisterField("recon. temperature", t_hs)
            if args.analytic:
                visit_dc.RegisterField("heat flux analytic", q_a)
                visit_dc.RegisterField("temperature analytic", t_a)
            visit_dc.SetFormat(mfem.DataCollection.PARALLEL_FORMAT
                               if args.parallel_format else
                               mfem.DataCollection.SERIAL_FORMAT)
            visit_dc.SetCycle(ti)
            visit_dc.SetTime(t)
            visit_dc.Save()

        # 20. Save data in the ParaView format
        if args.paraview:
            if paraview_dc is None:
                paraview_dc = mfem.ParaViewDataCollection("PConvdiff", pmesh)
                paraview_dc.SetPrefixPath("ParaView")
                paraview_dc.SetLevelsOfDetail(order)
                paraview_dc.SetDataFormat(mfem.VTKFormat_BINARY)
                paraview_dc.SetHighOrderOutput(True)
            paraview_dc.RegisterField("heat flux", q_vh)
            paraview_dc.RegisterField("temperature", t_h)
            if args.reconstruct:
                paraview_dc.RegisterField("recon. heat flux", q_vhs)
                paraview_dc.RegisterField("recon. temperature", t_hs)
            if args.analytic:
                paraview_dc.RegisterField("heat flux analytic", q_a)
                paraview_dc.RegisterField("temperature analytic", t_a)
            paraview_dc.SetCycle(ti)
            paraview_dc.SetTime(t)
            paraview_dc.Save()

        # 21. Send the solution by socket to a GLVis server.
        if vis:
            vis(q_vh, "Heat flux", ti)
            vis(t_h, "Temperature", ti)
            if args.reconstruct:
                vis(qt_h, "Total flux", ti)
                vis(q_vhs, "Recon. heat flux", ti)
                vis(t_hs, "Recon. temperature", ti)
            if args.analytic:
                vis(q_a, "Heat flux analytic", ti)
                if bconv:
                    vis(qt_a, "Total heat flux analytic", ti)
                vis(t_a, "Temperature analytic", ti)
                if bconv:
                    vis(c_gf, "Velocity", ti)

        # keep the data collections' fields alive until the next step
        run.fields = (q_vh, q_vhs)

    return 0


if __name__ == "__main__":
    from mfem.common.arg_parser import ArgParser

    parser = ArgParser(description='Convection-diffusion miniapp (HDG) - Parallel version')
    parser.add_argument('-m', '--mesh', default='', type=str,
                        help='Mesh file to use.')
    parser.add_argument('-nx', '--ncells-x', default=0, type=int,
                        help='Number of cells in x.')
    parser.add_argument('-ny', '--ncells-y', default=0, type=int,
                        help='Number of cells in y.')
    parser.add_argument('-sx', '--size-x', default=1., type=float,
                        help='Size along x axis.')
    parser.add_argument('-sy', '--size-y', default=1., type=float,
                        help='Size along y axis.')
    parser.add_argument('-rs', '--serial-ref-levels', default=-1, type=int,
                        help='Number of serial refinement levels (automatic to 10000 elements by default)')
    parser.add_argument('-rp', '--parallel-ref-levels', default=0, type=int,
                        help='Number of parallel refinement levels (default 0)')
    parser.add_argument('-o', '--order', default=1, type=int,
                        help='Finite element order (polynomial degree).')
    parser.add_argument('-dg', '--discontinuous', action='store_true',
                        help='Enable DG elements for fluxes.')
    parser.add_argument('-brt', '--broken-RT', action='store_true',
                        help='Enable broken RT elements for fluxes.')
    parser.add_argument('-up', '--upwinded', action='store_true',
                        help='Enable upwinded (instead of centered) stabilization.')
    parser.add_argument('-p', '--problem', default=SteadyDiffusion, type=int,
                        help='Problem to solve: 1=steady diff, 2=steady adv-diff, '
                        '3=steady adv, 4=nonsteady adv-diff, 5=Kovasznay flow')
    parser.add_argument('-tf', '--time-final', default=1., type=float,
                        help='Final time.')
    parser.add_argument('-nt', '--ntimesteps', default=0, type=int,
                        help='Number of time steps.')
    parser.add_argument('-ode', '--ode-solver', default=1, type=int,
                        help='ODE time solver (1=Bacward Euler, 2=RK23L, 3=RK23A, 4=RK34).')
    parser.add_argument('-k', '--kappa', default=1., type=float,
                        help='Heat conductivity')
    parser.add_argument('-c', '--velocity', default=1., type=float,
                        help='Convection velocity')
    parser.add_argument('-td', '--stab_diff', default=0.5, type=float,
                        help='Diffusion stabilization factor (1/2=default)')
    parser.add_argument('-bcn', '--bc-neumann', action='store_true',
                        help='Enable Neumann outflow boundary condition.')
    parser.add_argument('-rd', '--reduction', action='store_true',
                        help='Enable reduction.')
    parser.add_argument('-hb', '--hybridization', action='store_true',
                        help='Enable hybridization.')
    parser.add_argument('-trh1', '--trace-H1', action='store_true',
                        help='Use H1 (instead of DG) trace space.')
    parser.add_argument('-trbc', '--trace-ess-bc', action='store_true',
                        help='Use essential (instead of weak) trace BC.')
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
    parser.add_argument('-pf', '--parallel-format', action='store_true',
                        help='Use parallel format for VisIt output.')
    parser.add_argument('-vis', '--visualization', action='store_true',
                        help='Enable GLVis visualization.')
    parser.add_argument('-anal', '--analytic', action='store_true',
                        help='Enable analytic solution.')

    args = parser.parse_args()
    if root:
        parser.print_options(args)
    sys.exit(run(args))

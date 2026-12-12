'''
   Anisotropic diffusion miniapp (HDG) - Parallel version

   Sample runs:  mpirun -np 4 python panisodiff.py -nx 20 -p 1 -o 2 -hb -dg
                 mpirun -np 4 python panisodiff.py -nx 20 -p 1 -o 2 -rd -brt -a 1e2 -bcn
                 mpirun -np 4 python panisodiff.py -nx 20 -p 1 -o 2 -rd -dg
                 mpirun -np 4 python panisodiff.py -nx 20 -p 1 -o 2 -hb -dg -trh1 -a 1e2 -bcn
                 mpirun -np 4 python panisodiff.py -nx 20 -p 1 -o 0 -hb -brt -rec -trbc
                 mpirun -np 4 python panisodiff.py -nx 20 -p 1 -o 2
                 mpirun -np 4 python panisodiff.py -nx 40 -p 2 -a 1 -ks 1e-4 -o 2 -hb -dg
                 mpirun -np 4 python panisodiff.py -m ../../data/square-disc.mesh -p 2 -a 1 -k 1e-2 -ks 2e-3 -o 2 -hb -dg
                 mpirun -np 4 python panisodiff.py -nx 20 -p 5 -ks 1e+1 -o 2 -hb -brt -amr 5
                 mpirun -np 4 python panisodiff.py -nx 20 -p 9 -ks 1e-4 -o 2 -hb -dg -amr 5

   Description:  This miniapp solves an asymptotic heat diffusion problem with
                 anisotropic conductivity in the mixed formulation corresponding
                 to the system

                                 k^-1 q + grad T =  g
                                  div q + a T    = -f

                 with essential (RT) / natural (DG) Neumann boundary condition
                 q.n = 0, where n is the outward pointing normal, or Dirichlet
                 b.c. T = <given temperature>. The tensor k represents the heat
                 conductivity, where its symmetric and antisymmetric parts can
                 be adjusted. The scalar a is the heat capacity, which can be
                 zero, changing the problem to steady-state, indefinite,
                 saddle-point. The initial condition is f = 0 and g = -a *
                 <initial temperature> for the definite problem and g =
                 - <initial temperature> for the indefinite one. These problems
                 are offered:
                 1) sine diffusion - Sine profile diffusion with the asymptotic
                                     (a -> infinity) reference solution with
                                     the first order correction
                 2) diffusion ring - arc segment IC diffused along circle
                 3) diff. ring (Gauss) - Gaussian blobs IC diffused along circle
                 4) diff. ring (sine) - sine profile in radial and angular
                                        direction is diffused along circle,
                                        analytic solution for asymptotic
                                        diffusion with zero radial diffusion
                 5) boundary layer - exponentially decaying boundary layer
                                     problem
                 6) steady peak - a peak profile with a constant conductivity
                                  and a manufactured steady-state solution
                 7) steady varying angle - a concave radial profile diffused
                                           along the circle with a manufactured
                                           steady-state solution
                 8) Sovinec problem - a sine profile with diffusion
                                      perpendicular to gradient of potential
                                      with a manufactured steady-state solution
                 9) single-null diverted tokamak - Two-wire model of tokamak
                                                   with a single X-point
                 10) double-null diverted tokamak - Two-wire model of tokamak
                                                    with two X-points
                 We discretize with (broken) Raviart-Thomas finite elements
                 (heat flux q) and piecewise discontinuous polynomials
                 (temperature T). Alternatively, the piecewise discontinuous
                 polynomials are used for both quantities with stabilization,
                 yielding the Local Discontinuous Galerkin method. Optionally,
                 the mixed system is algebraically reduced or hybridized with
                 DG interface elements or H1 trace elements.

                 The miniapp demonstrates the use of the MixedSystemForm class
                 and the wrapping system operator MixedSystemOperator in an AMR
                 loop with the HDG error estimator.

   See c++ version in the MFEM library (miniapps/hdg) for more detail
'''
import sys
import time

import numpy as np
from numpy import sin, cos, exp, sqrt, hypot, arctan2, floor, log, pi
from numba import njit
from mpi4py import MPI
import mfem.par as mfem

from hdg_common import rel_err, GLVisManager

# time.clock deprecated and removed in PY3.8
try:
    clock = time.process_time
except AttributeError:
    clock = time.clock

# Problems
SineDiffusion = 1
DiffusionRing = 2
DiffusionRingGauss = 3
DiffusionRingSine = 4
BoundaryLayer = 5
SteadyPeak = 6
SteadyVaryingAngle = 7
Sovinec = 8
SingleNull = 9
DoubleNull = 10

num_procs = MPI.COMM_WORLD.size
myid = MPI.COMM_WORLD.rank
smyid = '{:0>6d}'.format(myid)
root = (myid == 0)


def rprint(*args, **kwargs):
    '''print on the root rank only'''
    if root:
        print(*args, **kwargs)


class ProblemParams:
    def __init__(self, prob, x0, y0, sx, sy, k, ks, ka, t_0, a):
        self.prob = prob
        self.x0, self.y0, self.sx, self.sy = x0, y0, sx, sy
        self.k, self.ks, self.ka = k, ks, ka
        self.t_0 = t_0
        self.a = a


def GetKFun(p):
    k, ks, ka = p.k, p.ks, p.ka
    x0, y0, sx, sy = p.x0, p.y0, p.sx, p.sy

    @njit
    def field_aligned(b, ndim):
        kappa = np.eye(ndim) * (ks * k)
        if ks != 1.:
            kappa += (1. - ks) * k * np.outer(b, b)
        return kappa

    if p.prob in (SineDiffusion, BoundaryLayer, SteadyPeak):
        # Axial conductivity
        def kFun(x):
            ndim = len(x)
            kappa = np.eye(ndim) * k
            kappa[0, 0] *= ks
            kappa[0, 1] = +ka * k
            kappa[1, 0] = -ka * k
            if ndim > 2:
                kappa[0, 2] = +ka * k
                kappa[2, 0] = -ka * k
            return kappa
    elif p.prob in (DiffusionRing, DiffusionRingGauss, DiffusionRingSine,
                    SteadyVaryingAngle):
        # Radial vs. tangential conductivity
        def kFun(x):
            ndim = len(x)
            b = np.zeros(ndim)
            dx0 = x[0] - (x0 + 0.5*sx)
            dx1 = x[1] - (y0 + 0.5*sy)
            r = hypot(dx0, dx1)
            b[0] = (-dx1 / r) if r > 0. else 1.
            b[1] = (+dx0 / r) if r > 0. else 0.
            return field_aligned(b, ndim)
    elif p.prob == Sovinec:
        # C. R. Sovinec et al., Nonlinear magnetohydrodynamics simulation
        # using high-order finite elements. Journal of Computational Physics,
        # 195, pp. 355-386 (2004).
        def kFun(x):
            ndim = len(x)
            b = np.zeros(ndim)
            dx0 = x[0] - (x0 + 0.5*sx)
            dx1 = x[1] - (y0 + 0.5*sy)
            psi_x = pi * sin(pi * dx0) * cos(pi * dx1)
            psi_y = pi * cos(pi * dx0) * sin(pi * dx1)
            psi_norm = hypot(psi_x, psi_y)
            if psi_norm > 0.:
                b[0] = -psi_y / psi_norm
                b[1] = +psi_x / psi_norm
            return field_aligned(b, ndim)
    elif p.prob == SingleNull:
        # C. Vogl, I. Joseph and M. Holec, Mesh refinement for anisotropic
        # diffusion in magnetized plasmas, Computers and Mathematics with
        # Applications, 145, pp. 159-174 (2023).
        def kFun(x):
            ndim = len(x)
            b = np.zeros(ndim)
            x1, y1 = 0.5, -0.25
            x2, y2 = 0.5, 0.75
            dx1 = x[0] - x1
            dy1 = x[1] - y1
            dx2 = x[0] - x2
            dy2 = x[1] - y2
            rr1 = dx1*dx1 + dy1*dy1
            rr2 = dx2*dx2 + dy2*dy2
            Bt = 1.
            # Bp = curl log(sqrt(rr1) * sqrt(rr2) * z)
            Bp_x = (+((dy1 / rr1) if rr1 > 0. else 0.)
                    + ((dy2 / rr2) if rr2 > 0. else 0.))
            Bp_y = (-((dx1 / rr1) if rr1 > 0. else 0.)
                    - ((dx2 / rr2) if rr2 > 0. else 0.))
            B = sqrt(Bp_x*Bp_x + Bp_y*Bp_y + Bt*Bt)
            b[0] = +Bp_x / B
            b[1] = +Bp_y / B
            return field_aligned(b, ndim)
    elif p.prob == DoubleNull:
        # C. Vogl, I. Joseph and M. Holec, Mesh refinement for anisotropic
        # diffusion in magnetized plasmas, Computers and Mathematics with
        # Applications, 145, pp. 159-174 (2023).
        def kFun(x):
            ndim = len(x)
            b = np.zeros(ndim)
            xc, yc = 0.5, 0.5
            dx = x[0] - xc
            dy = x[1] - yc
            Bt = 1.
            # Bp = curl ((1/2*(x-xc)**2 + 1/2*(1/4*sin(2pi*(y-yc)))**2) * z)
            Bp_x = +1./16.*pi * sin(4.*pi * dy)
            Bp_y = -dx
            B = sqrt(Bp_x*Bp_x + Bp_y*Bp_y + Bt*Bt)
            b[0] = +Bp_x / B
            b[1] = +Bp_y / B
            return field_aligned(b, ndim)
    return kFun


def GetTFun(p):
    k, ks, t_0, a = p.k, p.ks, p.t_0, p.a
    x0, y0, sx, sy = p.x0, p.y0, p.sx, p.sy
    kFun = njit(GetKFun(p))

    if p.prob == SineDiffusion:
        # Sine profile diffusion with asymptotic (a -> infinity)
        # solution and the first order correction
        def tFun(x, t):
            ndim = len(x)
            t0 = t_0 * sin(pi*x[0]) * sin(pi*x[1])
            if ndim > 2:
                t0 *= sin(pi*x[2])

            if a <= 0.:
                return t0

            ddT = np.zeros(2 if ndim <= 2 else 4)
            ddT[0] = -t_0 * pi*pi * sin(pi*x[0]) * sin(pi*x[1])  # xx,yy
            ddT[1] = +t_0 * pi*pi * cos(pi*x[0]) * cos(pi*x[1])  # xy
            if ndim > 2:
                ddT[0] *= sin(pi*x[2])  # xx,yy,zz
                ddT[1] *= sin(pi*x[2])  # xy
                # xz
                ddT[2] = +t_0 * pi*pi * cos(pi*x[0]) * sin(pi*x[1]) * cos(pi*x[2])
                # yz
                ddT[3] = +t_0 * pi*pi * sin(pi*x[0]) * cos(pi*x[1]) * cos(pi*x[2])

            kappa = kFun(x)

            div = (-(kappa[0, 0] + kappa[1, 1]) * ddT[0]
                   - (kappa[0, 1] + kappa[1, 0]) * ddT[1])
            if ndim > 2:
                div += (-kappa[2, 2] * ddT[0] - (kappa[0, 2] + kappa[2, 0]) * ddT[2]
                        - (kappa[1, 2] + kappa[2, 1]) * ddT[3])
            return t0 - div / a * t
    elif p.prob == DiffusionRing:
        # Arc segment IC for diffusion along circle
        def tFun(x, t):
            r0 = 0.25
            r1 = 0.35
            dr01 = 0.025
            theta0 = 11./12. * pi
            dtheta0 = 1./48. * pi

            dx0 = x[0] - (x0 + 0.5*sx)
            dx1 = x[1] - (y0 + 0.5*sy)

            r = hypot(dx0, dx1)
            theta = abs(arctan2(dx1, dx0))

            if r < r0 - dr01 or r > r1 + dr01 or theta < theta0 - dtheta0:
                return 0.

            dr = min(r - r0 + dr01, r1 + dr01 - r) / dr01
            dth = (theta - theta0 + dtheta0) / dtheta0
            return min(1., dr) * min(1., dth) * t_0
    elif p.prob == DiffusionRingGauss:
        # Gaussian blobs IC for diffusion along circle
        def tFun(x, t):
            r0 = 0.025
            x_c = 0.15

            dx_l = x[0] - (x0 + x_c * sx)
            dx_r = x[0] - (x0 + (1. - x_c) * sx)
            dy = x[1] - (y0 + 0.5*sy)
            r_l = hypot(dx_l, dy)
            r_r = hypot(dx_r, dy)

            return - exp(- r_l*r_l/(r0*r0)) + exp(- r_r*r_r/(r0*r0))
    elif p.prob == DiffusionRingSine:
        # Sine profile in radial and angular direction is diffused along
        # circle, where analytic solution for asymptotic diffusion with
        # zero radial diffusion is provided (ks -> 0)
        def tFun(x, t):
            r0 = 0.05
            w0 = 16.
            dx0 = x[0] - (x0 + 0.5*sx)
            dx1 = x[1] - (y0 + 0.5*sy)

            r = hypot(dx0, dx1)
            if r <= 0.:
                return 0.
            th = arctan2(dx1, dx0)

            C = w0 / r
            return 1. / (1. + t * k * C*C / a) * cos(w0*th) * sin(pi * r/r0)
    elif p.prob == BoundaryLayer:
        # C. Vogl, I. Joseph and M. Holec, Mesh refinement for anisotropic
        # diffusion in magnetized plasmas, Computers and Mathematics with
        # Applications, 145, pp. 159-174 (2023).
        def tFun(x, t):
            k_para = pi*pi * k * ks
            k_perp = k
            k_frac = sqrt(k_para/k_perp)
            denom = 1. + exp(-k_frac)
            e_down = exp(-k_frac * x[1])
            e_up = exp(- k_frac * (1. - x[1]))
            return - (e_down + e_up) / denom * sin(pi * x[0])
    elif p.prob == SteadyPeak:
        # B. van Es, B. Koern and Hugo de Blank, DISCRETIZATION METHODS
        # FOR EXTREMELY ANISOTROPIC DIFFUSION. In 7th International
        # Conference on Computational Fluid Dynamics (ICCFD 2012) (pp.
        # ICCFD7-1401)
        def tFun(x, t):
            s = 10.
            arg = sin(pi * x[0]) * sin(pi * x[1])
            return x[0]*x[1] * arg**s
    elif p.prob == SteadyVaryingAngle:
        # B. van Es, B. Koern and Hugo de Blank (ICCFD 2012)
        def tFun(x, t):
            dx0 = x[0] - (x0 + 0.5*sx)
            dx1 = x[1] - (y0 + 0.5*sy)
            r = hypot(dx0, dx1)
            return 1. - r*r*r
    elif p.prob == Sovinec:
        # C. R. Sovinec et al., Journal of Computational Physics, 195,
        # pp. 355-386 (2004).
        def tFun(x, t):
            kappa_perp = k * ks
            dx0 = x[0] - (x0 + 0.5*sx)
            dx1 = x[1] - (y0 + 0.5*sy)
            psi = cos(pi * dx0) * cos(pi * dx1)
            return psi / kappa_perp
    elif p.prob in (SingleNull, DoubleNull):
        # C. Vogl, I. Joseph and M. Holec, Computers and Mathematics with
        # Applications, 145, pp. 159-174 (2023).
        def tFun(x, t):
            xc, yc = 0.5, 0.5
            wc = 1./8.
            dx = (x[0] - xc) / wc
            dy = (x[1] - yc) / wc
            return t_0 * exp(-0.5 * (dx*dx + dy*dy))
    return tFun


def GetQFun(p):
    k, ks, t_0, a = p.k, p.ks, p.t_0, p.a
    x0, y0, sx, sy = p.x0, p.y0, p.sx, p.sy
    kFun = njit(GetKFun(p))

    if p.prob == SineDiffusion:
        # Sine profile diffusion with asymptotic (a -> infinity)
        # solution and the first order correction
        def qFun(x, t):
            vdim = len(x)
            gT = np.zeros(vdim)
            gT[0] = t_0 * pi * cos(pi*x[0]) * sin(pi*x[1])
            gT[1] = t_0 * pi * sin(pi*x[0]) * cos(pi*x[1])
            if vdim > 2:
                gT[0] *= sin(pi*x[2])
                gT[1] *= sin(pi*x[2])
                gT[2] = t_0 * pi * sin(pi*x[0]) * sin(pi*x[1]) * cos(pi*x[2])

            kappa = kFun(x)

            if vdim <= 2:
                return np.array([-kappa[0, 0] * gT[0] - kappa[0, 1] * gT[1],
                                 -kappa[1, 0] * gT[0] - kappa[1, 1] * gT[1]])
            return -kappa.dot(gT)
    elif p.prob in (DiffusionRing, DiffusionRingGauss, SingleNull, DoubleNull):
        def qFun(x, t):
            return np.zeros(len(x))
    elif p.prob == DiffusionRingSine:
        # Sine profile in radial and angular direction is diffused along
        # circle, where analytic solution for asymptotic diffusion with
        # zero radial diffusion is provided (ks -> 0)
        def qFun(x, t):
            r0 = 0.05
            w0 = 16.
            dx0 = x[0] - (x0 + 0.5*sx)
            dx1 = x[1] - (y0 + 0.5*sy)

            v = np.zeros(len(x))
            r = hypot(dx0, dx1)
            if r <= 0.:
                return v
            th = arctan2(dx1, dx0)

            C = w0 / r
            T_r = (-C / (1. + t * k * C*C / a) * sin(w0*th)
                   * sin(pi * r/r0))
            v[0] = + k * T_r * sin(th)
            v[1] = - k * T_r * cos(th)
            return v
    elif p.prob == BoundaryLayer:
        def qFun(x, t):
            kappa = kFun(x)
            k_para = pi*pi * kappa[0, 0]
            k_perp = kappa[1, 1]
            k_frac = sqrt(k_para/k_perp)

            denom = 1. + exp(-k_frac)
            e_down = exp(-k_frac * x[1])
            e_up = exp(- k_frac * (1. - x[1]))
            T_x = - (e_down + e_up) / denom * pi * cos(pi * x[0])
            T_y = k_frac * (e_down - e_up) / denom * sin(pi * x[0])
            v = np.zeros(len(x))
            v[0] = -kappa[0, 0] * T_x
            v[1] = -kappa[1, 1] * T_y
            return v
    elif p.prob == SteadyPeak:
        def qFun(x, t):
            kappa = kFun(x)
            s = 10.
            arg = sin(pi * x[0]) * sin(pi * x[1])
            arg_x = pi * cos(pi * x[0]) * sin(pi * x[1])
            arg_y = pi * cos(pi * x[1]) * sin(pi * x[0])
            T_x = x[1] * arg**(s-1) * (arg + x[0] * s * arg_x)
            T_y = x[0] * arg**(s-1) * (arg + x[1] * s * arg_y)
            v = np.zeros(len(x))
            v[0] = -kappa[0, 0] * T_x
            v[1] = -kappa[1, 1] * T_y
            return v
    elif p.prob == SteadyVaryingAngle:
        def qFun(x, t):
            kappa_r = k * ks
            dx0 = x[0] - (x0 + 0.5*sx)
            dx1 = x[1] - (y0 + 0.5*sy)
            r = hypot(dx0, dx1)
            T_r = - 3. * r
            v = np.zeros(len(x))
            v[0] = -kappa_r * T_r * dx0
            v[1] = -kappa_r * T_r * dx1
            return v
    elif p.prob == Sovinec:
        def qFun(x, t):
            dx0 = x[0] - (x0 + 0.5*sx)
            dx1 = x[1] - (y0 + 0.5*sy)
            v = np.zeros(len(x))
            v[0] = pi * sin(pi * dx0) * cos(pi * dx1)
            v[1] = pi * cos(pi * dx0) * sin(pi * dx1)
            return v
    return qFun


def GetFFun(p):
    k, ks, a = p.k, p.ks, p.a
    x0, y0, sx, sy = p.x0, p.y0, p.sx, p.sy
    TFun = njit(GetTFun(p))
    kFun = njit(GetKFun(p))

    if p.prob in (SineDiffusion, DiffusionRing, DiffusionRingGauss,
                  DiffusionRingSine, SingleNull, DoubleNull):
        def fFun(x, t):
            T = TFun(x, 0)
            return -(a if a > 0. else 1.) * T
    elif p.prob == BoundaryLayer:
        def fFun(x, t):
            return 0.
    elif p.prob == SteadyPeak:
        def fFun(x, t):
            kappa = kFun(x)
            s = 10.
            arg = sin(pi * x[0]) * sin(pi * x[1])
            arg_x = pi * cos(pi * x[0]) * sin(pi * x[1])
            arg_y = pi * cos(pi * x[1]) * sin(pi * x[0])
            T_xx = x[1] * arg**(s-2) * (2.*s * arg_x * arg + x[0] * s *
                                        ((s-1) * arg_x*arg_x - pi*pi * arg*arg))
            T_yy = x[0] * arg**(s-2) * (2.*s * arg_y * arg + x[1] * s *
                                        ((s-1) * arg_y*arg_y - pi*pi * arg*arg))
            return kappa[0, 0] * T_xx + kappa[1, 1] * T_yy
    elif p.prob == SteadyVaryingAngle:
        def fFun(x, t):
            kappa_r = ks * k
            dx0 = x[0] - (x0 + 0.5*sx)
            dx1 = x[1] - (y0 + 0.5*sy)
            r = hypot(dx0, dx1)
            T_rr = - 9. * r
            return kappa_r * T_rr
    elif p.prob == Sovinec:
        def fFun(x, t):
            dx0 = x[0] - (x0 + 0.5*sx)
            dx1 = x[1] - (y0 + 0.5*sy)
            psi = cos(pi * dx0) * cos(pi * dx1)
            return -2.*pi*pi * psi
    return fFun


def run(args):
    # 2. Set the problem options
    problem = args.problem
    order = args.order
    dg, brt = args.discontinuous, args.broken_RT
    hybridization, reduction = args.hybridization, args.reduction
    trace_ess_bc = args.trace_ess_bc
    td = args.stab_diff
    amr_nrefs = args.amr_ref_levels
    reconstruct = args.reconstruct

    if trace_ess_bc and not dg and not brt:
        rprint("Essential trace BC does not work with continuous elements",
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
    x0, y0, sx, sy = 0., 0., args.size_x, args.size_y

    if args.mesh:
        mesh = mfem.Mesh(args.mesh, 1, 1)
        x_min, x_max = mesh.GetBoundingBox()
        x0 = x_min[0]
        y0 = x_min[1]
        sx = x_max[0] - x_min[0]
        sy = x_max[1] - x_min[1]
    else:
        mesh = mfem.Mesh.MakeCartesian2D(nx, ny, mfem.Element.QUADRILATERAL,
                                         False, sx, sy)
    dim = mesh.Dimension()

    # 5. Mark boundary conditions based on the selected problem
    bdr_attrs = (mesh.bdr_attributes.Max() if mesh.bdr_attributes.Size() > 0
                 else 1)
    bdr_is_dirichlet = mfem.intArray(bdr_attrs)
    bdr_is_neumann = mfem.intArray(bdr_attrs)
    bdr_is_dirichlet.Assign(0)
    bdr_is_neumann.Assign(0)

    if problem in (SineDiffusion, DiffusionRing, DiffusionRingGauss,
                   DiffusionRingSine, SteadyPeak, Sovinec, SingleNull,
                   DoubleNull):
        # Free BC (zero Dirichlet)
        if args.bc_neumann:
            bdr_is_neumann[1] = -1  # Outflow
            bdr_is_neumann[2] = -1  # Outflow
    elif problem == BoundaryLayer:
        bdr_is_dirichlet[0] = -1
        bdr_is_dirichlet[2] = -1
    elif problem == SteadyVaryingAngle:
        bdr_is_dirichlet.Assign(-1)
    else:
        rprint("Unknown problem", file=sys.stderr)
        return 1

    # 6. Refine the mesh to increase the resolution.
    if args.mesh:
        ref_levels = (args.serial_ref_levels if args.serial_ref_levels >= 0 else
                      int(floor(log(10000./mesh.GetNE())/log(2.)/dim)))
        for l in range(ref_levels):
            mesh.UniformRefinement()

    # 7. Define a parallel mesh by a partitioning of the serial mesh. Refine
    #    this mesh further in parallel to increase the resolution. Once the
    #    parallel mesh is defined, the serial mesh can be deleted.
    if amr_nrefs > 0:
        mesh.EnsureNCMesh(args.nonconforming_simplices)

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
        if reconstruct:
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

    # 8. Define the coefficients, analytical solution, and rhs of the PDE.
    pars = ProblemParams(problem, x0, y0, sx, sy, args.kappa, args.kappa_sym,
                         args.kappa_anti, 1., args.heat_capacity)

    acoeff = mfem.ConstantCoefficient(pars.a)  # Heat capacity

    kcoeff = mfem.jit.matrix(shape=(dim, dim))(GetKFun(pars))  # Tensor conductivity
    ikcoeff = mfem.InverseMatrixCoefficient(kcoeff)  # Inverse tensor conductivity

    tcoeff = mfem.jit.scalar(td=True)(GetTFun(pars))  # Analytic temperature
    gcoeff = mfem.ProductCoefficient(-1., tcoeff)  # Boundary heat flux r.h.s.

    fcoeff = mfem.jit.scalar(td=True)(GetFFun(pars))  # Temperature r.h.s.

    qcoeff = mfem.jit.vector(shape=(dim,), td=True)(GetQFun(pars))  # Analytic heat flux
    one = mfem.ConstantCoefficient(1.)

    # 9. Assemble the finite element matrices for the mixed system operator
    #
    #                     | Mq -B^T |
    #                     | B  Mt   |
    #
    #     where:
    #     RTDG:
    #     Mq = (k^-1 q, v)                    q, v in V
    #     B = (div q, w)                      q in V, w in W
    #     Mt = (a T, w)                       T, w in W
    #     LBRT:
    #     Mq = (k^-1 q, v)                    q, v in V
    #     B = (div q, w) + <[q.n], {w}>       q in V, w in W
    #     Mt = (a T, w)                       T, w in W
    #     LDG:
    #     Mq = (k^-1 q, v)                    q, v in V
    #     B = (div q, w) + <[q.n], {w}>       q in V, w in W
    #     Mt = (a T, w) + <td k h^-1[T], [w]> T, w in W

    # Diffusion
    Mq = mixed_system.GetParFluxMassForm()
    if dg:
        Mq.AddDomainIntegrator(mfem.VectorMassIntegrator(ikcoeff))
    else:
        Mq.AddDomainIntegrator(mfem.VectorFEMassIntegrator(ikcoeff))

    # Diffusion stabilization
    if dg and td > 0.:
        Mt = mixed_system.GetParPotentialMassForm()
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
        B.AddInteriorFaceIntegrator(mfem.TransposeIntegrator(
            mfem.DGNormalTraceIntegrator(-1.)))
        B.AddBdrFaceIntegrator(mfem.TransposeIntegrator(
            mfem.DGNormalTraceIntegrator(-2.)), bdr_is_neumann)
        if hybridization and trace_ess_bc:
            B.AddBdrFaceIntegrator(mfem.TransposeIntegrator(
                mfem.DGNormalTraceIntegrator(-2.)), bdr_is_dirichlet)

    # Inertial term
    if pars.a > 0.:
        Mt = mixed_system.GetParPotentialMassForm()
        Mt.AddDomainIntegrator(mfem.MassIntegrator(acoeff))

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
        elif pars.a > 0.:
            mixed_system.EnablePotentialReduction(ess_flux_tdofs_list)
        else:
            rprint("No possible reduction!", file=sys.stderr)
            return 1
        rprint("Reduction init took " + str(clock() - stime) + "s.")

    if args.partial_assembly:
        mixed_system.SetAssemblyLevel(mfem.AssemblyLevel_PARTIAL)

    # 10. Define the block structure of the problem.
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

    # 11. Allocate memory (x, rhs) for the analytical solution and the right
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

    # Project essential b.c.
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
        fform.AddBdrFaceIntegrator(mfem.BoundaryFlowIntegrator(
            one, qcoeff, +2., 0.), bdr_is_neumann)

    # Constraint r.h.s.
    hform = None
    if hybridization:
        # Neumann BC for the hybridized system
        hform = mfem.ParLinearForm()
        hform.Update(trace_space, rhs.GetBlock(2), 0)
        hform.AddBoundaryIntegrator(mfem.BoundaryNormalLFIntegrator(qcoeff, 2),
                                    bdr_is_neumann)

    # 12. Construct the spatial operator
    op = mfem.hdg.MixedSystemOperator(ess_flux_tdofs_list, mixed_system, rhs,
                                      [gform, fform, hform],
                                      [gcoeff, fcoeff, qcoeff])
    op.SetTolerance(1e-8)

    # 13. Set up an error estimator. Here we use the HDG estimator which
    #     evaluates the difference between the face values of the potential and
    #     the trace variable in an energy norm with respect to a given operator,
    #     which is represented by the provided integrator implementing
    #     ComputeHDGFaceEnergy() method.
    amr_bfi = amr_err = amr_ref = None
    if amr_nrefs > 0 and hybridization:
        amr_bfi = mfem.HDGDiffusionIntegrator(kcoeff, td)
        amr_err = mfem.HDGErrorEstimator(amr_bfi, tr_h, t_h)
        amr_err.SetAnisotropic()
    else:
        amr_nrefs = 0

    # 14. A refiner selects and refines elements based on a refinement
    #     strategy. The strategy here is to refine elements with errors larger
    #     than a fraction of the maximum element error. Other strategies are
    #     possible. The refiner will call the given error estimator.
    if amr_nrefs > 0:
        amr_ref = mfem.ThresholdRefiner(amr_err)
        amr_ref.SetTotalErrorFraction(0.7)

    order_quad = max(2, 2*order+1)
    irs = [mfem.IntRules.Get(i, order_quad)
           for i in range(mfem.Geometry.NumGeom)]

    q_a, t_a = mfem.ParGridFunction(), mfem.ParGridFunction()
    vis = GLVisManager(mfem, MPI.COMM_WORLD, verbose=root) if args.visualization else None
    visit_dc = paraview_dc = None

    # 15. The main AMR loop. In each iteration we solve the problem on the
    #     current mesh, visualize the solution, and refine the mesh.
    for amr_it in range(amr_nrefs + 1):

        # 16. Solve the steady/asymptotic problem
        dx = mfem.Vector(x.Size())
        dx.Assign(0.)
        op.SetTime(1.)
        op.ImplicitSolve(1., x, dx)
        x += dx

        # 17. Compute the L2 error norms.
        err_q = q_h.ComputeL2Error(qcoeff, irs)
        norm_q = mfem.ComputeGlobalLpNorm(2., qcoeff, pmesh, irs)
        err_t = t_h.ComputeL2Error(tcoeff, irs)
        norm_t = mfem.ComputeGlobalLpNorm(2., tcoeff, pmesh, irs)

        if not root:
            pass
        elif amr_nrefs > 0:
            print("iter:\t%d\tq_err:\t%g\tt_err:\t%g"
                  % (amr_it, rel_err(err_q, norm_q), rel_err(err_t, norm_t)))
        else:
            print("|| q_h - q_ex || / || q_ex || = %g" % rel_err(err_q, norm_q))
            print("|| t_h - t_ex || / || t_ex || = %g" % rel_err(err_t, norm_t))

        # (Reconstruct super-convergent quantities)
        if reconstruct:
            mixed_system.Reconstruct(x, x.GetBlock(2), qt_h, q_hs, t_hs, tr_hs)
            err_qt = qt_h.ComputeL2Error(qcoeff, irs)
            norm_qt = mfem.ComputeGlobalLpNorm(2., qcoeff, pmesh, irs)
            rprint("|| qt_h - qt_ex || / || qt_ex || = %g" % rel_err(err_qt, norm_qt))
            err_qs = q_hs.ComputeL2Error(qcoeff, irs)
            rprint("|| q_hs - q_ex || / || q_ex || = %g" % rel_err(err_qs, norm_q))
            err_ts = t_hs.ComputeL2Error(tcoeff, irs)
            rprint("|| t_hs - t_ex || / || t_ex || = %g" % rel_err(err_ts, norm_t))

        # 18. Project the fluxes
        if V_space_dg:
            coeff = mfem.VectorGridFunctionCoefficient(q_h)
            q_vh = mfem.ParGridFunction(V_space_dg)
            q_vh.ProjectCoefficient(coeff)
        else:
            q_vh = mfem.ParGridFunction()
            q_vh.MakeRef(V_space, q_h, 0)

        q_vhs = mfem.ParGridFunction()
        if reconstruct:
            if V_space_dgs:
                coeff = mfem.VectorGridFunctionCoefficient(q_hs)
                q_vhs = mfem.ParGridFunction(V_space_dgs)
                q_vhs.ProjectCoefficient(coeff)
            else:
                q_vhs.MakeRef(q_hs.ParFESpace(), q_hs, 0)

        # 19. Project the analytic solution
        q_a.SetSpace(V_space_dg if V_space_dg else V_space)
        q_a.ProjectCoefficient(qcoeff)

        t_a.SetSpace(W_space)
        t_a.ProjectCoefficient(tcoeff)

        # 20. Save the mesh and the solution. This output can be viewed later
        #     using GLVis: "glvis -np <np> -m panisodiff -g sol_q" or "glvis -np
        #     <np> -m panisodiff -g sol_t".
        if args.mfem:
            suffix = "." + smyid + (("_" + str(amr_it)) if amr_nrefs > 0 else "")
            pmesh.Print("panisodiff" + suffix + ".mesh", 8)
            q_vh.Save("sol_q" + suffix + ".gf", 8)
            t_h.Save("sol_t" + suffix + ".gf", 8)
            if reconstruct:
                q_vhs.Save("sol_qs" + suffix + ".gf", 8)
                t_hs.Save("sol_ts" + suffix + ".gf", 8)

        # 21. Save data in the VisIt format
        if args.visit:
            if visit_dc is None:
                visit_dc = mfem.VisItDataCollection("PAnisodiff", pmesh)
            # re-register as the grid functions are recreated every iteration
            visit_dc.RegisterField("heat flux", q_vh)
            visit_dc.RegisterField("temperature", t_h)
            if reconstruct:
                visit_dc.RegisterField("recon. heat flux", q_vhs)
                visit_dc.RegisterField("recon. temperature", t_hs)
            if args.analytic:
                visit_dc.RegisterField("heat flux analytic", q_a)
                visit_dc.RegisterField("temperature analytic", t_a)
            visit_dc.SetFormat(mfem.DataCollection.PARALLEL_FORMAT
                               if args.parallel_format else
                               mfem.DataCollection.SERIAL_FORMAT)
            visit_dc.SetCycle(amr_it)
            visit_dc.Save()

        # 22. Save data in the ParaView format
        if args.paraview:
            if paraview_dc is None:
                paraview_dc = mfem.ParaViewDataCollection("PAnisodiff", pmesh)
                paraview_dc.SetPrefixPath("ParaView")
                paraview_dc.SetLevelsOfDetail(order)
                paraview_dc.SetDataFormat(mfem.VTKFormat_BINARY)
                paraview_dc.SetHighOrderOutput(True)
            paraview_dc.RegisterField("heat flux", q_vh)
            paraview_dc.RegisterField("temperature", t_h)
            if reconstruct:
                paraview_dc.RegisterField("recon. heat flux", q_vhs)
                paraview_dc.RegisterField("recon. temperature", t_hs)
            if args.analytic:
                paraview_dc.RegisterField("heat flux analytic", q_a)
                paraview_dc.RegisterField("temperature analytic", t_a)
            paraview_dc.SetCycle(amr_it)
            paraview_dc.Save()

        # 23. Send the solution by socket to a GLVis server.
        if vis:
            vis(q_vh, "Heat flux", amr_it)
            vis(t_h, "Temperature", amr_it)
            if reconstruct:
                vis(qt_h, "Total flux", amr_it)
                vis(q_vhs, "Recon. heat flux", amr_it)
                vis(t_hs, "Recon. temperature", amr_it)
            if args.analytic:
                vis(q_a, "Heat flux analytic", amr_it)
                vis(t_a, "Temperature analytic", amr_it)

        # keep the data collections' fields alive until the next iteration
        run.fields = (q_vh, q_vhs)

        # 24. Refine the mesh
        if amr_it < amr_nrefs:
            amr_ref.Apply(pmesh)
            if amr_ref.Stop():
                break

            def update_spaces():
                V_space.Update()
                if V_space_dg:
                    V_space_dg.Update()
                if V_space_dgs:
                    V_space_dgs.Update()
                W_space.Update()
                if hybridization:
                    trace_space.Update()
                if reconstruct:
                    qt_h.FESpace().Update()
                    t_hs.FESpace().Update()
                    q_hs.FESpace().Update()
                    tr_hs.FESpace().Update()

            # Update FE spaces
            update_spaces()

            # Load balance the mesh, and update the spaces. Currently
            # available only for nonconforming meshes.
            if pmesh.Nonconforming() and args.rebalance:
                pmesh.Rebalance()
                update_spaces()

            # Update grid functions and linear forms
            block_offsets = mfem.hdg.MixedSystemOperator.ConstructOffsets(
                mixed_system)
            x.Update(block_offsets)
            rhs.Update(block_offsets)

            x.Assign(0.)
            q_h.MakeRef(V_space, x.GetBlock(0), 0)
            t_h.MakeRef(W_space, x.GetBlock(1), 0)
            if reconstruct:
                qt_h.SetSpace(qt_h.FESpace())
                t_hs.SetSpace(t_hs.FESpace())
                q_hs.SetSpace(q_hs.FESpace())
                tr_hs.SetSpace(tr_hs.FESpace())

            gform.Update(V_space, rhs.GetBlock(0), 0)
            fform.Update(W_space, rhs.GetBlock(1), 0)

            if hybridization:
                tr_h.MakeRef(trace_space, x.GetBlock(2), 0)
                hform.Update(trace_space, rhs.GetBlock(2), 0)

            # Project essential b.c.
            if not dg and not brt:
                V_space.GetEssentialTrueDofs(bdr_is_neumann, ess_flux_tdofs_list)
                q_h.ProjectBdrCoefficientNormal(qcoeff, bdr_is_neumann)  # essential Neumann BC

            if hybridization and trace_ess_bc:
                tr_h.ProjectBdrCoefficient(tcoeff, bdr_is_dirichlet)  # essential Dirichlet BC

            # Update the mixed system form, where hybridization must be
            # reinitialized to reintegrate the constraint and eliminate the
            # essential b.c.
            mixed_system.Update()
            if hybridization:
                mixed_system.EnableHybridization(trace_space,
                                                 mfem.NormalTraceJumpIntegrator(),
                                                 ess_flux_tdofs_list)
                # Set essential b.c.
                if trace_ess_bc:
                    mixed_system.GetHybridization().SetEssentialBC(bdr_is_dirichlet)

            # Update the mixed system operator
            op.Update()

    return 0


if __name__ == "__main__":
    from mfem.common.arg_parser import ArgParser

    parser = ArgParser(description='Anisotropic diffusion miniapp (HDG) - Parallel version')
    parser.add_argument('-m', '--mesh', default='', type=str,
                        help='Mesh file to use.')
    parser.add_argument('-rs', '--serial-ref-levels', default=-1, type=int,
                        help='Number of serial refinement levels (automatic to 10000 elements by default)')
    parser.add_argument('-rp', '--parallel-ref-levels', default=0, type=int,
                        help='Number of parallel refinement levels (default 0)')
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
    parser.add_argument('-p', '--problem', default=SineDiffusion, type=int,
                        help='Problem to solve: 1=sine diffusion, 2=diffusion ring, '
                        '3=diffusion ring - Gauss source, 4=diffusion ring - sine source, '
                        '5=boundary layer, 6=steady peak, 7=steady varying angle, '
                        '8=Sovinec, 9=Single null, 10=Double null')
    parser.add_argument('-k', '--kappa', default=1., type=float,
                        help='Heat conductivity')
    parser.add_argument('-ks', '--kappa_sym', default=1., type=float,
                        help='Symmetric anisotropy of the heat conductivity tensor')
    parser.add_argument('-ka', '--kappa_anti', default=0., type=float,
                        help='Antisymmetric anisotropy of the heat conductivity tensor')
    parser.add_argument('-a', '--heat_capacity', default=0., type=float,
                        help='Heat capacity coefficient (0=indefinite problem)')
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
    parser.add_argument('-amr', '--amr-ref-levels', default=0, type=int,
                        help='AMR refinement levels')
    parser.add_argument('-cs', '--conforming-simplices', dest='nonconforming_simplices',
                        action='store_false',
                        help='For simplicial meshes, disable nonconforming refinement.')
    parser.add_argument('-no-reb', '--no-rebalance', dest='rebalance',
                        action='store_false',
                        help='Do not load balance the nonconforming mesh.')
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

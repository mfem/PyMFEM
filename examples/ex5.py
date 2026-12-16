'''
   MFEM example 5

   Sample runs:  python ex5.py -m square-disc.mesh
                 python ex5.py -m square-disc.mesh -hb
                 python ex5.py -m star.mesh
                 python ex5.py -m star.mesh -pa
                 python ex5.py -m star.mesh -hb
                 python ex5.py -m beam-tet.mesh
                 python ex5.py -m beam-hex.mesh
                 python ex5.py -m beam-hex.mesh -pa
                 python ex5.py -m beam-hex.mesh -hb
                 python ex5.py -m escher.mesh
                 python ex5.py -m fichera.mesh
                 python ex5.py -m fichera.mesh -hb

   Description:  This example code solves a simple 2D/3D mixed Darcy problem
                 corresponding to the saddle point system

                                 k*u + grad p = f
                                 - div u      = g

                 with natural boundary condition -p = <given pressure>.
                 Here, we use a given exact solution (u,p) and compute the
                 corresponding r.h.s. (f,g).  We discretize with Raviart-Thomas
                 finite elements (velocity u) and piecewise discontinuous
                 polynomials (pressure p).

                 The example demonstrates the use of the MixedSystemForm class,
                 as well as hybridization of mixed systems and the collective
                 saving of several grid functions in VisIt (visit.llnl.gov) and
                 ParaView (paraview.org) formats.

   See c++ version in the MFEM library for more detail
'''
import mfem.ser as mfem
from mfem.ser import intArray
from os.path import expanduser, join, dirname
import numpy as np
from numpy import sin, cos, exp

# time.clock deprecated and removed in PY3.8
import time
try:
    clock = time.process_time
except AttributeError:
    clock = time.clock


def run(order=1,
        meshfile='',
        hybridization=False,
        visualization=False,
        device='cpu',
        pa=False):

    if pa and hybridization:
        print("Partial assembly is not supported for hybridization.")
        return

    # Analytical solution and forcing terms / boundary conditions
    def pFunc_exact(x):
        xi = float(x[0])
        yi = float(x[1])
        zi = 0.0
        if len(x) == 3:
            zi = x[2]
        return exp(xi)*sin(yi)*cos(zi)

    class uFunc_ex(mfem.VectorPyCoefficient):
        def EvalValue(self, x):
            xi = float(x[0])
            yi = float(x[1])
            zi = 0.0
            if len(x) == 3:
                zi = x[2]
            ret = [- exp(xi)*sin(yi)*cos(zi),
                   - exp(xi)*cos(yi)*cos(zi)]
            if len(x) == 3:
                ret.append(exp(xi)*sin(yi)*sin(zi))
            return ret

    class pFunc_ex(mfem.PyCoefficient):
        def EvalValue(self, x):
            return pFunc_exact(x)

    class fFunc(mfem.VectorPyCoefficient):
        def EvalValue(self, x):
            return [0.]*len(x)

    class gFunc(mfem.PyCoefficient):
        def EvalValue(self, x):
            if len(x) == 3:
                return -pFunc_exact(x)
            return 0.

    class f_natural(mfem.PyCoefficient):
        def EvalValue(self, x):
            return -pFunc_exact(x)

    # 2. Enable hardware devices such as GPUs, and programming models such as
    #    CUDA, OCCA, RAJA and OpenMP based on command line options.
    device = mfem.Device(device)
    device.Print()

    # 3. Read the mesh from the given mesh file.
    mesh = mfem.Mesh(meshfile, 1, 1)
    dim = mesh.Dimension()

    # 4. Refine the mesh to increase the resolution. We choose 'ref_levels' to
    #    be the largest number that gives a final mesh with no more than
    #    10,000 elements.
    ref_levels = int(np.floor(np.log(10000./mesh.GetNE())/np.log(2.)/dim))
    for x in range(ref_levels):
        mesh.UniformRefinement()

    # 5. Define a finite element space on the mesh. Here we use the
    #    Raviart-Thomas finite elements of the specified order.
    R_coll = mfem.RT_FECollection(order, dim)
    W_coll = mfem.L2_FECollection(order, dim)

    R_space = mfem.FiniteElementSpace(mesh, R_coll)
    W_space = mfem.FiniteElementSpace(mesh, W_coll)

    # 6. Define the block structure of the problem through MixedSystemForm.
    mixed_system = mfem.MixedSystemForm(R_space, W_space, False)
    block_offsets = mixed_system.GetOffsets()
    block_trueOffsets = mixed_system.GetTrueOffsets()

    print("***********************************************************")
    print("dim(R) = " + str(block_offsets[1] - block_offsets[0]))
    print("dim(W) = " + str(block_offsets[2] - block_offsets[1]))
    print("dim(R+W) = " + str(block_offsets[2]))
    print("***********************************************************")

    # 7. Define the coefficients, analytical solution, and rhs of the PDE.
    k = 1.0
    kcoeff = mfem.ConstantCoefficient(k)   # acoustic resistance

    fcoeff = fFunc(dim)         # velocity rhs
    fnatcoeff = f_natural()     # boundary velocity rhs
    gcoeff = gFunc()            # pressure rhs

    ucoeff = uFunc_ex(dim)      # velocity
    pcoeff = pFunc_ex()         # pressure

    # 8. Allocate memory (x) for the solution and define the linear forms
    #    fform and gform for the right hand side.
    x = mfem.BlockVector(block_offsets)

    fform = mixed_system.GetFluxRHS()
    fform.AddDomainIntegrator(mfem.VectorFEDomainLFIntegrator(fcoeff))
    fform.AddBoundaryIntegrator(
        mfem.VectorFEBoundaryFluxLFIntegrator(fnatcoeff))

    gform = mixed_system.GetPotentialRHS()
    gform.AddDomainIntegrator(mfem.DomainLFIntegrator(gcoeff))

    # 9. Assemble the finite element matrices for the Darcy operator
    #
    #                            D = [ M  B^T ]
    #                                [ B   0  ]
    #     where:
    #
    #     M = \int_\Omega k u_h \cdot v_h d\Omega   u_h, v_h \in R_h
    #     B   = -\int_\Omega \div u_h q_h d\Omega   u_h \in R_h, q_h \in W_h
    mVarf = mixed_system.GetFluxMassForm()
    bVarf = mixed_system.GetFluxDivForm()

    mVarf.AddDomainIntegrator(mfem.VectorFEMassIntegrator(kcoeff))

    cdiv = mfem.ConstantCoefficient(-1.)
    bVarf.AddDomainIntegrator(mfem.VectorFEDivergenceIntegrator(cdiv))

    # Set hybridization / assembly level
    ess_flux_tdofs_list = intArray()

    stime = clock()

    if hybridization:
        trace_coll = mfem.DG_Interface_FECollection(order, dim)
        trace_space = mfem.FiniteElementSpace(mesh, trace_coll)
        mixed_system.EnableHybridization(trace_space,
                                         mfem.NormalTraceJumpIntegrator(),
                                         ess_flux_tdofs_list)

    if pa:
        mixed_system.SetAssemblyLevel(mfem.AssemblyLevel_PARTIAL)

    mixed_system.Assemble()

    A = mfem.OperatorPtr()
    X = mfem.Vector()
    B = mfem.Vector()
    x.Assign(0.0)
    mixed_system.FormLinearSystem(ess_flux_tdofs_list, x, A, X, B)

    print("Assembly took " + str(clock() - stime) + "s.")

    maxIter = 1000
    rtol = 1e-6
    atol = 1e-10

    if hybridization:
        # 10. Construct the preconditioner
        prec = mfem.GSSmoother()

        # 11. Solve the linear system with GMRES.
        #     Check the norm of the unpreconditioned residual.
        stime = clock()
        solver = mfem.GMRESSolver()
        solver.SetAbsTol(atol)
        solver.SetRelTol(rtol)
        solver.SetMaxIter(maxIter)
        solver.SetPreconditioner(prec)
        solver.SetOperator(A.Ptr())
        solver.SetPrintLevel(1)

        solver.Mult(B, X)
        mixed_system.RecoverFEMSolution(X, x)

        solve_time = clock() - stime
        name = "GMRES"
    else:
        # 10. Construct the operators for preconditioner
        #
        #                 P = [ diag(M)         0         ]
        #                     [  0       B diag(M)^-1 B^T ]
        #
        #     Here we use Symmetric Gauss-Seidel to approximate the inverse of
        #     the pressure Schur Complement
        Md = mfem.Vector(mVarf.Height())

        if pa:
            mVarf.AssembleDiagonal(Md)
            Md_host = mfem.Vector(Md.HostRead(), mVarf.Height())
            invMd = mfem.Vector(mVarf.Height())
            for i in range(invMd.Size()):
                invMd[i] = 1.0/Md_host[i]

            BMBt_diag = mfem.Vector(bVarf.Height())
            bVarf.AssembleDiagonal_ADAt(invMd, BMBt_diag)

            ess_tdof_list = intArray()  # empty

            invM = mfem.OperatorJacobiSmoother(Md, ess_tdof_list)
            invS = mfem.OperatorJacobiSmoother(BMBt_diag, ess_tdof_list)
        else:
            M = mVarf.SpMat()
            M.GetDiag(Md)
            Md.HostReadWrite()

            Bm = bVarf.SpMat()
            MinvBt = mfem.Transpose(Bm)

            for i in range(Md.Size()):
                MinvBt.ScaleRow(i, 1./Md[i])

            S = mfem.Mult(Bm, MinvBt)

            invM = mfem.DSmoother(M)
            invS = mfem.GSSmoother(S)

        invM.iterative_mode = False
        invS.iterative_mode = False

        darcyPrec = mfem.BlockDiagonalPreconditioner(block_trueOffsets)
        darcyPrec.SetDiagonalBlock(0, invM)
        darcyPrec.SetDiagonalBlock(1, invS)

        # 11. Solve the linear system with MINRES.
        #     Check the norm of the unpreconditioned residual.
        stime = clock()
        solver = mfem.MINRESSolver()
        solver.SetAbsTol(atol)
        solver.SetRelTol(rtol)
        solver.SetMaxIter(maxIter)
        solver.SetOperator(A.Ptr())
        solver.SetPreconditioner(darcyPrec)
        solver.SetPrintLevel(1)

        solver.Mult(B, X)
        mixed_system.RecoverFEMSolution(X, x)

        if device.IsEnabled():
            x.HostRead()

        solve_time = clock() - stime
        name = "MINRES"

    if solver.GetConverged():
        print(name + " converged in " + str(solver.GetNumIterations()) +
              " iterations with a residual norm of " +
              "{:g}".format(solver.GetFinalNorm()) + ".")
    else:
        print(name + " did not converge in " + str(solver.GetNumIterations()) +
              " iterations. Residual norm is " +
              "{:g}".format(solver.GetFinalNorm()) + ".")
    print(name + " solver took " + str(solve_time) + "s.")

    # 12. Create the grid functions u and p. Compute the L2 error norms.
    u = mfem.GridFunction()
    p = mfem.GridFunction()
    u.MakeRef(R_space, x.GetBlock(0), 0)
    p.MakeRef(W_space, x.GetBlock(1), 0)

    order_quad = max(2, 2*order+1)
    irs = [mfem.IntRules.Get(i, order_quad)
           for i in range(mfem.Geometry.NumGeom)]

    err_u = u.ComputeL2Error(ucoeff, irs)
    norm_u = mfem.ComputeLpNorm(2., ucoeff, mesh, irs)
    err_p = p.ComputeL2Error(pcoeff, irs)
    norm_p = mfem.ComputeLpNorm(2., pcoeff, mesh, irs)

    print("|| u_h - u_ex || / || u_ex || = " + "{:g}".format(err_u / norm_u))
    print("|| p_h - p_ex || / || p_ex || = " + "{:g}".format(err_p / norm_p))

    # 13. Save the mesh and the solution. This output can be viewed later using
    #     GLVis: "glvis -m ex5.mesh -g sol_u.gf" or "glvis -m ex5.mesh -g
    #     sol_p.gf".
    mesh.Print("ex5.mesh", 8)
    u.Save("sol_u.gf", 8)
    p.Save("sol_p.gf", 8)

    # 14. Save data in the VisIt format
    visit_dc = mfem.VisItDataCollection("Example5", mesh)
    visit_dc.RegisterField("velocity", u)
    visit_dc.RegisterField("pressure", p)
    visit_dc.Save()

    # 15. Save data in the ParaView format
    paraview_dc = mfem.ParaViewDataCollection("Example5", mesh)
    paraview_dc.SetPrefixPath("ParaView")
    paraview_dc.SetLevelsOfDetail(order)
    paraview_dc.SetCycle(0)
    paraview_dc.SetDataFormat(mfem.VTKFormat_BINARY)
    paraview_dc.SetHighOrderOutput(True)
    paraview_dc.SetTime(0.0)
    paraview_dc.RegisterField("velocity", u)
    paraview_dc.RegisterField("pressure", p)
    paraview_dc.Save()

    # 16. Send the solution by socket to a GLVis server.
    if visualization:
        Wx, Wy = 0, 0       # window position
        Ww, Wh = 350, 350   # window size
        offx = Ww+10        # window offsets x

        sout_u = mfem.socketstream("localhost", 19916)
        sout_u.precision(8)
        sout_u << "solution\n" << mesh << u << "window_title 'Velocity'\n"
        sout_u << "window_geometry " << Wx << " " << Wy << " " << Ww << " "
        sout_u << Wh << "\n"
        sout_u.flush()
        Wx += offx
        sout_p = mfem.socketstream("localhost", 19916)
        sout_p.precision(8)
        sout_p << "solution\n" << mesh << p << "window_title 'Pressure'\n"
        sout_p << "window_geometry " << Wx << " " << Wy << " " << Ww << " "
        sout_p << Wh << "\n"
        sout_p.flush()


if __name__ == "__main__":
    from mfem.common.arg_parser import ArgParser

    parser = ArgParser(description='Ex5 (Darcy Problem)')
    parser.add_argument('-m', '--mesh',
                        default='star.mesh',
                        action='store', type=str,
                        help='Mesh file to use.')
    parser.add_argument('-o', '--order',
                        action='store', default=1, type=int,
                        help="Finite element order (polynomial degree).")
    parser.add_argument("-hb", "--hybridization",
                        action='store_true',
                        help="Enable hybridization.")
    parser.add_argument("-pa", "--partial-assembly",
                        action='store_true',
                        help="Enable Partial Assembly.")
    parser.add_argument("-d", "--device",
                        default="cpu", type=str,
                        help="Device configuration string, see Device::Configure().")
    parser.add_argument('-vis', '--visualization',
                        action='store_true',
                        help='Enable GLVis visualization')

    args = parser.parse_args()
    parser.print_options(args)

    meshfile = expanduser(
        join(dirname(__file__), '..', 'data', args.mesh))

    run(order=args.order,
        meshfile=meshfile,
        hybridization=args.hybridization,
        visualization=args.visualization,
        device=args.device,
        pa=args.partial_assembly)

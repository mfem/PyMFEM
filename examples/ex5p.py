'''
   MFEM example 5p

   Sample runs:  mpirun -np 4 python ex5p.py -m square-disc.mesh
                 mpirun -np 4 python ex5p.py -m square-disc.mesh -hb
                 mpirun -np 4 python ex5p.py -m star.mesh
                 mpirun -np 4 python ex5p.py -m star.mesh -r 2 -pa
                 mpirun -np 4 python ex5p.py -m star.mesh -hb
                 mpirun -np 4 python ex5p.py -m beam-tet.mesh
                 mpirun -np 4 python ex5p.py -m beam-hex.mesh
                 mpirun -np 4 python ex5p.py -m beam-hex.mesh -pa
                 mpirun -np 4 python ex5p.py -m beam-hex.mesh -hb
                 mpirun -np 4 python ex5p.py -m escher.mesh
                 mpirun -np 4 python ex5p.py -m fichera.mesh
                 mpirun -np 4 python ex5p.py -m fichera.mesh -hb

   Description:  This example code solves a simple 2D/3D mixed Darcy problem
                 corresponding to the saddle point system

                                 k*u + grad p = f
                                 - div u      = g

                 with natural boundary condition -p = <given pressure>.
                 Here, we use a given exact solution (u,p) and compute the
                 corresponding r.h.s. (f,g).  We discretize with Raviart-Thomas
                 finite elements (velocity u) and piecewise discontinuous
                 polynomials (pressure p).

                 The example demonstrates the use of the ParMixedSystemForm
                 class, as well as hybridization of mixed systems and the
                 collective saving of several grid functions in VisIt
                 (visit.llnl.gov) and ParaView (paraview.org) formats.

   See c++ version in the MFEM library for more detail
'''
import mfem.par as mfem
from mfem.par import intArray
from os.path import expanduser, join, dirname
import numpy as np
from numpy import sin, cos, exp

from mpi4py import MPI
num_procs = MPI.COMM_WORLD.size
myid = MPI.COMM_WORLD.rank
smyid = '{:0>6d}'.format(myid)
verbose = (myid == 0)

# time.clock deprecated and removed in PY3.8
import time
try:
    clock = time.process_time
except AttributeError:
    clock = time.clock


def run(order=1,
        refine=-1,
        meshfile='',
        hybridization=False,
        visualization=False,
        par_format=False,
        device='cpu',
        pa=False):

    if pa and hybridization:
        if verbose:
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

    # 3. Enable hardware devices such as GPUs, and programming models such as
    #    CUDA, OCCA, RAJA and OpenMP based on command line options.
    device = mfem.Device(device)
    if myid == 0:
        device.Print()

    # 4. Read the (serial) mesh from the given mesh file on all processors.
    mesh = mfem.Mesh(meshfile, 1, 1)
    dim = mesh.Dimension()

    # 5. Refine the serial mesh on all processors to increase the resolution.
    #    We choose 'ref_levels' to be the largest number that gives a final
    #    mesh with no more than 10,000 elements, unless the user specifies it
    #    as input.
    ref_levels = refine
    if ref_levels == -1:
        ref_levels = int(np.floor(np.log(10000./mesh.GetNE())/np.log(2.)/dim))
    for x in range(ref_levels):
        mesh.UniformRefinement()

    # 6. Define a parallel mesh by a partitioning of the serial mesh. Refine
    #    this mesh further in parallel to increase the resolution.
    pmesh = mfem.ParMesh(MPI.COMM_WORLD, mesh)
    del mesh
    par_ref_levels = 2
    for l in range(par_ref_levels):
        pmesh.UniformRefinement()

    # 7. Define a parallel finite element space on the parallel mesh. Here we
    #    use the Raviart-Thomas finite elements of the specified order.
    R_coll = mfem.RT_FECollection(order, dim)
    W_coll = mfem.L2_FECollection(order, dim)

    R_space = mfem.ParFiniteElementSpace(pmesh, R_coll)
    W_space = mfem.ParFiniteElementSpace(pmesh, W_coll)

    dimR = R_space.GlobalTrueVSize()
    dimW = W_space.GlobalTrueVSize()

    if verbose:
        print("***********************************************************")
        print("dim(R) = " + str(dimR))
        print("dim(W) = " + str(dimW))
        print("dim(R+W) = " + str(dimR+dimW))
        print("***********************************************************")

    # 8. Define the block structure of the problem. block_offsets is used for
    #    Vector based on dof (like ParGridFunction or ParLinearForm),
    #    block_trueOffsets is used for Vector based on true dof
    #    (HypreParVector for the rhs and solution of the linear system). The
    #    offsets computed here are local to the processor.
    mixed_system = mfem.ParMixedSystemForm(R_space, W_space, False)
    block_offsets = mixed_system.GetOffsets()
    block_trueOffsets = mixed_system.GetTrueOffsets()

    # 9. Define the coefficients, analytical solution, and rhs of the PDE.
    k = 1.0
    kcoeff = mfem.ConstantCoefficient(k)   # acoustic resistance

    fcoeff = fFunc(dim)         # velocity rhs
    fnatcoeff = f_natural()     # boundary velocity rhs
    gcoeff = gFunc()            # pressure rhs

    ucoeff = uFunc_ex(dim)      # velocity
    pcoeff = pFunc_ex()         # pressure

    # 10. Define the parallel grid function and parallel linear forms,
    #     solution vector and rhs.
    x = mfem.BlockVector(block_offsets)

    fform = mixed_system.GetParFluxRHS()
    fform.AddDomainIntegrator(mfem.VectorFEDomainLFIntegrator(fcoeff))
    fform.AddBoundaryIntegrator(
        mfem.VectorFEBoundaryFluxLFIntegrator(fnatcoeff))

    gform = mixed_system.GetParPotentialRHS()
    gform.AddDomainIntegrator(mfem.DomainLFIntegrator(gcoeff))

    # 11. Assemble the finite element matrices for the Darcy operator
    #
    #                            D = [ M  B^T ]
    #                                [ B   0  ]
    #     where:
    #
    #     M = \int_\Omega k u_h \cdot v_h d\Omega   u_h, v_h \in R_h
    #     B   = -\int_\Omega \div u_h q_h d\Omega   u_h \in R_h, q_h \in W_h
    mVarf = mixed_system.GetParFluxMassForm()
    bVarf = mixed_system.GetParFluxDivForm()

    mVarf.AddDomainIntegrator(mfem.VectorFEMassIntegrator(kcoeff))

    cdiv = mfem.ConstantCoefficient(-1.)
    bVarf.AddDomainIntegrator(mfem.VectorFEDivergenceIntegrator(cdiv))

    # Set hybridization / assembly level
    ess_flux_tdofs_list = intArray()

    stime = clock()

    if hybridization:
        trace_coll = mfem.DG_Interface_FECollection(order, dim)
        trace_space = mfem.ParFiniteElementSpace(pmesh, trace_coll)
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

    if verbose:
        print("Assembly took " + str(clock() - stime) + "s.")

    maxIter = 1000 if pa else 500
    rtol = 1e-6
    atol = 1e-10

    if hybridization:
        # 12. Construct the preconditioner
        prec = mfem.HypreBoomerAMG()

        # 13. Solve the linear system with GMRES.
        #     Check the norm of the unpreconditioned residual.
        stime = clock()
        solver = mfem.GMRESSolver(MPI.COMM_WORLD)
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
        # 12. Construct the operators for preconditioner
        #
        #                 P = [ diag(M)         0         ]
        #                     [  0       B diag(M)^-1 B^T ]
        #
        #     Here we use HypreBoomerAMG to approximate the inverse of the
        #     pressure Schur Complement
        if pa:
            Md = mfem.Vector(R_space.GetTrueVSize())
            mVarf.AssembleDiagonal(Md)
            Md_host = mfem.Vector(Md.HostRead(), Md.Size())
            invMd = mfem.Vector(Md.Size())
            for i in range(Md.Size()):
                invMd[i] = 1.0/Md_host[i]

            BMBt_diag = mfem.Vector(W_space.GetTrueVSize())
            bVarf.AssembleDiagonal_ADAt(invMd, BMBt_diag)

            ess_tdof_list = intArray()  # empty

            invM = mfem.OperatorJacobiSmoother(Md, ess_tdof_list)
            invS = mfem.OperatorJacobiSmoother(BMBt_diag, ess_tdof_list)
        else:
            # the internal matrices are owned by the forms
            M = mVarf.ParallelAssembleInternalMatrix()
            Md = mfem.Vector()
            M.GetDiag(Md)

            Bm = bVarf.ParallelAssembleInternalMatrix()
            MinvBt = Bm.Transpose()
            MinvBt.InvScaleRows(Md)
            S = mfem.ParMult(Bm, MinvBt)

            invM = mfem.HypreDiagScale(M)
            invS = mfem.HypreBoomerAMG(S)

        invM.iterative_mode = False
        invS.iterative_mode = False

        darcyPrec = mfem.BlockDiagonalPreconditioner(block_trueOffsets)
        darcyPrec.SetDiagonalBlock(0, invM)
        darcyPrec.SetDiagonalBlock(1, invS)

        # 13. Solve the linear system with MINRES.
        #     Check the norm of the unpreconditioned residual.
        stime = clock()
        solver = mfem.MINRESSolver(MPI.COMM_WORLD)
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

    if verbose:
        if solver.GetConverged():
            print(name + " converged in " + str(solver.GetNumIterations()) +
                  " iterations with a residual norm of " +
                  "{:g}".format(solver.GetFinalNorm()) + ".")
        else:
            print(name + " did not converge in " +
                  str(solver.GetNumIterations()) +
                  " iterations. Residual norm is " +
                  "{:g}".format(solver.GetFinalNorm()) + ".")
        print(name + " solver took " + str(solve_time) + "s.")

    # 14. Extract the parallel grid function corresponding to the finite
    #     element approximation X. This is the local solution on each
    #     processor. Compute L2 error norms.
    u = mfem.ParGridFunction()
    p = mfem.ParGridFunction()
    u.MakeRef(R_space, x.GetBlock(0), 0)
    p.MakeRef(W_space, x.GetBlock(1), 0)

    order_quad = max(2, 2*order+1)
    irs = [mfem.IntRules.Get(i, order_quad)
           for i in range(mfem.Geometry.NumGeom)]

    err_u = u.ComputeL2Error(ucoeff, irs)
    norm_u = mfem.ComputeGlobalLpNorm(2., ucoeff, pmesh, irs)
    err_p = p.ComputeL2Error(pcoeff, irs)
    norm_p = mfem.ComputeGlobalLpNorm(2., pcoeff, pmesh, irs)

    if verbose:
        print("|| u_h - u_ex || / || u_ex || = " +
              "{:g}".format(err_u / norm_u))
        print("|| p_h - p_ex || / || p_ex || = " +
              "{:g}".format(err_p / norm_p))

    # 15. Save the refined mesh and the solution in parallel. This output can
    #     be viewed later using GLVis: "glvis -np <np> -m mesh -g sol_*".
    pmesh.Print('mesh.' + smyid, 8)
    u.Save('sol_u.' + smyid, 8)
    p.Save('sol_p.' + smyid, 8)

    # 16. Save data in the VisIt format
    visit_dc = mfem.VisItDataCollection("Example5-Parallel", pmesh)
    visit_dc.RegisterField("velocity", u)
    visit_dc.RegisterField("pressure", p)
    visit_dc.SetFormat(mfem.DataCollection.PARALLEL_FORMAT if par_format else
                       mfem.DataCollection.SERIAL_FORMAT)
    visit_dc.Save()

    # 17. Save data in the ParaView format
    paraview_dc = mfem.ParaViewDataCollection("Example5P", pmesh)
    paraview_dc.SetPrefixPath("ParaView")
    paraview_dc.SetLevelsOfDetail(order)
    paraview_dc.SetDataFormat(mfem.VTKFormat_BINARY)
    paraview_dc.SetHighOrderOutput(True)
    paraview_dc.SetCycle(0)
    paraview_dc.SetTime(0.0)
    paraview_dc.RegisterField("velocity", u)
    paraview_dc.RegisterField("pressure", p)
    paraview_dc.Save()

    # 19. Send the solution by socket to a GLVis server.
    if visualization:
        Wx, Wy = 0, 0       # window position
        Ww, Wh = 350, 350   # window size
        offx = Ww+10        # window offsets x

        u_sock = mfem.socketstream("localhost", 19916)
        u_sock << "parallel " << num_procs << " " << myid << "\n"
        u_sock.precision(8)
        u_sock << "solution\n" << pmesh << u << "window_title 'Velocity'\n"
        u_sock << "window_geometry " << Wx << " " << Wy << " " << Ww << " "
        u_sock << Wh << "\n"
        u_sock.flush()
        Wx += offx
        # Make sure all ranks have sent their 'u' solution before initiating
        # another set of GLVis connections (one from each rank):
        MPI.COMM_WORLD.Barrier()
        p_sock = mfem.socketstream("localhost", 19916)
        p_sock << "parallel " << num_procs << " " << myid << "\n"
        p_sock.precision(8)
        p_sock << "solution\n" << pmesh << p << "window_title 'Pressure'\n"
        p_sock << "window_geometry " << Wx << " " << Wy << " " << Ww << " "
        p_sock << Wh << "\n"
        p_sock.flush()


if __name__ == "__main__":
    from mfem.common.arg_parser import ArgParser

    parser = ArgParser(description='Ex5p (Darcy Problem)')
    parser.add_argument('-m', '--mesh',
                        default='star.mesh',
                        action='store', type=str,
                        help='Mesh file to use.')
    parser.add_argument('-r', '--refine',
                        action='store', type=int, default=-1,
                        help='Number of times to refine the mesh uniformly.')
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
    parser.add_argument('-pf', '--parallel-format',
                        action='store_true',
                        help="Use parallel format for VisIt output.")

    args = parser.parse_args()
    if myid == 0:
        parser.print_options(args)

    meshfile = expanduser(
        join(dirname(__file__), '..', 'data', args.mesh))

    run(order=args.order,
        refine=args.refine,
        meshfile=meshfile,
        hybridization=args.hybridization,
        visualization=args.visualization,
        par_format=args.parallel_format,
        device=args.device,
        pa=args.partial_assembly)

'''
   Shared helpers for the HDG miniapps (anisodiff, convdiff, mfem-logo and
   their parallel versions).

   Python counterparts of the C++ utilities duplicated in each miniapp of
   MFEM's miniapps/hdg: relative error evaluation and GLVis visualization of
   grid functions.
'''


def rel_err(err, norm):
    '''err / norm with the IEEE semantics of C++ (inf/nan for a zero norm)'''
    if norm != 0.:
        return err / norm
    return float('inf') if err != 0. else float('nan')



class GLVisManager:
    '''
    GLVis socket manager reproducing VisualizeField() of the C++ miniapps:
    one socket per field name, window tiling, and the initial key commands.
    '''
    vishost = "localhost"
    visport = 19916
    Ww, Wh = 400, 350     # window size
    offx = Ww + 10        # window offsets x
    offy = Ww + 100       # window offsets y
    Wnx = 5               # number of windows in row

    def __init__(self, mfem, comm=None, verbose=True):
        self.mfem = mfem
        self.comm = comm
        self.verbose = verbose
        self.socks = {}
        self.visidx = 0
        self.disabled = False

    def __call__(self, gf, name, it=0):
        if self.disabled:
            return False
        sout = self.socks.get(name)
        if sout is None:
            sout = self.mfem.socketstream(self.vishost, self.visport)
            if not sout.good():
                if self.verbose:
                    print("Unable to connect to GLVis server at " +
                          self.vishost + ':' + str(self.visport))
                    print("GLVis visualization disabled.")
                self.disabled = True
                return False
            self.socks[name] = sout

        if self.comm is not None:
            self.comm.Barrier()
            sout << "parallel " << self.comm.size << " " << self.comm.rank << "\n"

        sout.precision(8)
        sout << "solution\n" << gf.FESpace().GetMesh() << gf
        if it == 0:
            sout << "window_title '" << name << "'\n"
            Wx = (self.visidx % self.Wnx) * self.offx
            Wy = (self.visidx // self.Wnx) * self.offy
            self.visidx += 1
            sout << "window_geometry " << Wx << " " << Wy << " "
            sout << self.Ww << " " << self.Wh << "\n"
            if gf.VectorDim() > 1:
                sout << "keys Rljvvvvvmmc\n"
            else:
                sout << "keys Rljmmc\n"
        sout.flush()
        return True
